"""Alliance of Genome Resources human-mouse stringent orthology parser."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from pathlib import Path

from g2p.contract import SPECIES_TAXON
from g2p.kg._io import fmt_bool, fmt_pipe, open_text_stream
from g2p.kg.parsers.ncbi import GeneUniverse

_HUMAN_TAXON = SPECIES_TAXON["human"]
_MOUSE_TAXON = SPECIES_TAXON["mouse"]


@dataclass(frozen=True)
class GeneOrthologyStats:
    """Per-gene orthology summary stored in ``gene_features.tsv``."""

    has_ortholog: bool
    orthology_type: str
    n_orthologs: int
    n_in_paralogs: int


@dataclass(frozen=True)
class OrthologyResult:
    """Parsed ``orthologs.tsv`` rows and per-species gene orthology summaries."""

    rows: list[tuple[str, str, str, str, str, str, str, str]]
    stats: dict[str, dict[str, GeneOrthologyStats]]


def _pair_orthology_type(deg_human: int, deg_mouse: int) -> str:
    if deg_human == 1 and deg_mouse == 1:
        return "1:1"
    if deg_human > 1 and deg_mouse == 1:
        return "1:many"
    if deg_human == 1 and deg_mouse > 1:
        return "many:1"
    return "many:many"


def parse_alliance_orthologs(
    alliance_path: Path,
    human: GeneUniverse,
    mouse: GeneUniverse,
) -> OrthologyResult:
    """Parse Alliance stringent human-mouse orthology into ``NCBIGene`` pairs."""
    # (human_gene_id, mouse_gene_id) -> (algo_match, out_of_algos, best_h2m, best_m2h, algos_pipe)
    best_pairs: dict[tuple[str, str], tuple[int, int, bool, bool, str]] = {}

    with open_text_stream(alliance_path) as fh:
        header_cols: list[str] | None = None
        for raw_line in fh:
            if raw_line.startswith("#"):
                continue
            header_cols = raw_line.rstrip("\r\n").split("\t")
            break
        if header_cols is None:
            raise ValueError(f"Missing header in Alliance orthology file: {alliance_path}")

        idx = {name: i for i, name in enumerate(header_cols)}
        i_g1_id = idx["Gene1ID"]
        i_g1_sym = idx["Gene1Symbol"]
        i_g1_tax = idx["Gene1SpeciesTaxonID"]
        i_g2_id = idx["Gene2ID"]
        i_g2_sym = idx["Gene2Symbol"]
        i_g2_tax = idx["Gene2SpeciesTaxonID"]
        i_algos = idx["Algorithms"]
        i_match = idx["AlgorithmsMatch"]
        i_out = idx["OutOfAlgorithms"]
        i_best = idx["IsBestScore"]
        i_rev = idx["IsBestRevScore"]

        for raw_line in fh:
            if not raw_line or raw_line.startswith("#"):
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) <= i_rev:
                continue
            t1, t2 = parts[i_g1_tax], parts[i_g2_tax]
            if t1 == _HUMAN_TAXON and t2 == _MOUSE_TAXON:
                h_raw, h_sym = parts[i_g1_id], parts[i_g1_sym]
                m_raw, m_sym = parts[i_g2_id], parts[i_g2_sym]
                best_h2m = parts[i_best] == "Yes"
                best_m2h = parts[i_rev] == "Yes"
            elif t1 == _MOUSE_TAXON and t2 == _HUMAN_TAXON:
                h_raw, h_sym = parts[i_g2_id], parts[i_g2_sym]
                m_raw, m_sym = parts[i_g1_id], parts[i_g1_sym]
                best_h2m = parts[i_rev] == "Yes"
                best_m2h = parts[i_best] == "Yes"
            else:
                continue

            h_gene = human.resolve_hgnc(h_raw, symbol_hint=h_sym)
            m_gene = mouse.resolve_mgi(m_raw, symbol_hint=m_sym)
            if h_gene is None or m_gene is None:
                continue

            algo_match = int(parts[i_match])
            out_of = int(parts[i_out])
            algos_pipe = fmt_pipe(a.strip() for a in parts[i_algos].split("|"))
            if algo_match < 1 or out_of < 1 or not algos_pipe:
                continue

            cand = (algo_match, out_of, best_h2m, best_m2h, algos_pipe)
            pkey = (h_gene, m_gene)
            prev = best_pairs.get(pkey)
            if prev is None or (cand[0], cand[2], cand[3], cand[4]) > (
                prev[0],
                prev[2],
                prev[3],
                prev[4],
            ):
                best_pairs[pkey] = cand

    human_partners: dict[str, set[str]] = defaultdict(set)
    mouse_partners: dict[str, set[str]] = defaultdict(set)
    for h_gene, m_gene in best_pairs:
        human_partners[h_gene].add(m_gene)
        mouse_partners[m_gene].add(h_gene)

    # Connected components for same-species in-paralog counts
    human_in_paralogs: dict[str, int] = {}
    mouse_in_paralogs: dict[str, int] = {}
    visited_h: set[str] = set()
    visited_m: set[str] = set()

    for start_h in human_partners:
        if start_h in visited_h:
            continue
        comp_h: set[str] = {start_h}
        comp_m: set[str] = set()
        queue: deque[tuple[str, str]] = deque([("h", start_h)])
        visited_h.add(start_h)
        while queue:
            side, gid = queue.popleft()
            if side == "h":
                for m_nb in human_partners[gid]:
                    if m_nb not in visited_m:
                        visited_m.add(m_nb)
                        comp_m.add(m_nb)
                        queue.append(("m", m_nb))
            else:
                for h_nb in mouse_partners[gid]:
                    if h_nb not in visited_h:
                        visited_h.add(h_nb)
                        comp_h.add(h_nb)
                        queue.append(("h", h_nb))
        for hg in comp_h:
            human_in_paralogs[hg] = len(comp_h) - 1
        for mg in comp_m:
            mouse_in_paralogs[mg] = len(comp_m) - 1

    rows: list[tuple[str, str, str, str, str, str, str, str]] = []
    types_by_human: dict[str, set[str]] = defaultdict(set)
    types_by_mouse: dict[str, set[str]] = defaultdict(set)

    for (h_gene, m_gene), (algo_match, out_of, b_h2m, b_m2h, algos_pipe) in sorted(
        best_pairs.items()
    ):
        otype = _pair_orthology_type(len(human_partners[h_gene]), len(mouse_partners[m_gene]))
        types_by_human[h_gene].add(otype)
        types_by_mouse[m_gene].add(otype)
        rows.append(
            (
                h_gene,
                m_gene,
                otype,
                str(algo_match),
                str(out_of),
                fmt_bool(b_h2m),
                fmt_bool(b_m2h),
                algos_pipe,
            )
        )

    human_stats: dict[str, GeneOrthologyStats] = {}
    for h_gene in human.symbols:
        partners = human_partners.get(h_gene)
        if not partners:
            human_stats[h_gene] = GeneOrthologyStats(False, "none", 0, 0)
        else:
            ptypes = types_by_human[h_gene]
            otype = next(iter(ptypes)) if len(ptypes) == 1 else "many:many"
            human_stats[h_gene] = GeneOrthologyStats(
                True, otype, len(partners), human_in_paralogs[h_gene]
            )

    mouse_stats: dict[str, GeneOrthologyStats] = {}
    for m_gene in mouse.symbols:
        partners = mouse_partners.get(m_gene)
        if not partners:
            mouse_stats[m_gene] = GeneOrthologyStats(False, "none", 0, 0)
        else:
            ptypes = types_by_mouse[m_gene]
            otype = next(iter(ptypes)) if len(ptypes) == 1 else "many:many"
            mouse_stats[m_gene] = GeneOrthologyStats(
                True, otype, len(partners), mouse_in_paralogs[m_gene]
            )

    return OrthologyResult(rows=rows, stats={"human": human_stats, "mouse": mouse_stats})
