"""Strict schema constants, CURIE validators, and Pydantic row models for snapshot v1."""

from __future__ import annotations

import math
import re
from typing import Literal, Self

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

SCHEMA_VERSION = "1.0.0"

SPECIES: tuple[str, ...] = ("human", "mouse")
SPECIES_TAXON: dict[str, str] = {
    "human": "NCBITaxon:9606",
    "mouse": "NCBITaxon:10090",
}

NODE_TYPES_V1: tuple[str, ...] = ("gene", "go_term", "pathway", "tissue")

EDGE_LAYERS_V1: tuple[str, ...] = (
    "gene_interacts_with_gene",
    "gene_has_go_term",
    "gene_in_pathway",
    "gene_expressed_in_tissue",
)

EDGE_ENDPOINT_TYPES: dict[str, tuple[str, str]] = {
    "gene_interacts_with_gene": ("gene", "gene"),
    "gene_has_go_term": ("gene", "go_term"),
    "gene_in_pathway": ("gene", "pathway"),
    "gene_expressed_in_tissue": ("gene", "tissue"),
}

CLASSES_COLUMNS: tuple[str, ...] = (
    "class_id",
    "class_name",
    "hp_root_ids",
    "is_viability_class",
)

ORTHOLOGS_COLUMNS: tuple[str, ...] = (
    "human_gene_id",
    "mouse_gene_id",
    "orthology_type",
    "algorithms_match",
    "out_of_algorithms",
    "is_best_human_to_mouse",
    "is_best_mouse_to_human",
    "algorithms",
)

GENE_IDENTITY_COLUMNS: tuple[str, ...] = ("id", "name", "xrefs")

BIOLOGICAL_FEATURE_COLUMNS: tuple[str, ...] = (
    "cds_length",
    "num_coding_exons",
    "has_ortholog",
    "orthology_type",
    "n_orthologs",
    "n_in_paralogs",
    "gnomad_pli",
    "gnomad_loeuf",
    "gnomad_lof_oe",
    "gnomad_mis_oe",
    "gnomad_mis_z",
    "gnomad_syn_z",
    "impc_viability",
)

BIAS_CONTROL_FEATURE_COLUMNS: tuple[str, ...] = (
    "n_pubmed",
    "impc_status",
    "impc_n_procedures_successful",
    "impc_n_top_mp_assayed",
)

GENE_NODE_COLUMNS: tuple[str, ...] = (
    GENE_IDENTITY_COLUMNS + BIOLOGICAL_FEATURE_COLUMNS + BIAS_CONTROL_FEATURE_COLUMNS
)

NODE_COLUMNS: dict[str, tuple[str, ...]] = {
    "gene": GENE_NODE_COLUMNS,
    "go_term": ("id", "name", "aspect"),
    "pathway": ("id", "name"),
    "tissue": ("id", "name"),
}

LABELS_COLUMNS: tuple[str, ...] = (
    "gene_id",
    "class_id",
    "status",
    "source",
    "source_terms",
    "min_distance",
)

EDGE_COLUMNS: dict[str, tuple[str, ...]] = {
    "gene_interacts_with_gene": (
        "source_id",
        "target_id",
        "n_low_throughput",
        "n_high_throughput",
        "n_publications",
    ),
    "gene_has_go_term": (
        "source_id",
        "target_id",
        "evidence_codes",
        "n_publications",
    ),
    "gene_in_pathway": (
        "source_id",
        "target_id",
        "evidence_codes",
    ),
    "gene_expressed_in_tissue": (
        "source_id",
        "target_id",
        "best_call_quality",
        "max_expression_score",
        "min_fdr",
    ),
}

FORBIDDEN_MISSING_SENTINELS: frozenset[str] = frozenset({"NA", "N/A", "null", "None", "-"})

FORBIDDEN_GO_EVIDENCE_CODES: frozenset[str] = frozenset({"IEA", "ND", "IMP", "IGI", "HMP", "HGI"})
ALLOWED_GO_EVIDENCE_CODES: frozenset[str] = frozenset(
    {
        "EXP",
        "IDA",
        "IPI",
        "IEP",
        "HTP",
        "HDA",
        "HEP",
        "ISS",
        "ISO",
        "ISA",
        "ISM",
        "IGC",
        "IBA",
        "IBD",
        "IKR",
        "IRD",
        "RCA",
        "TAS",
        "NAS",
        "IC",
    }
)

ALLOWED_XREF_PREFIXES: frozenset[str] = frozenset({"Ensembl", "HGNC", "MGI", "MIM", "UniProtKB"})

NCBIGENE_RE = re.compile(r"^NCBIGene:\d+$")
GO_RE = re.compile(r"^GO:\d{7}$")
MP_RE = re.compile(r"^MP:\d{7}$")
HP_RE = re.compile(r"^HP:\d{7}$")
UBERON_RE = re.compile(r"^UBERON:\d{7}$")
REACTOME_HUMAN_RE = re.compile(r"^Reactome:R-HSA-\d+$")
REACTOME_MOUSE_RE = re.compile(r"^Reactome:R-MMU-\d+$")
UNIPROT_RE = re.compile(r"^UniProtKB:[A-Z0-9-]+$")
ENSEMBL_RE = re.compile(r"^Ensembl:ENS[A-Z]*G\d+$")
HGNC_RE = re.compile(r"^HGNC:\d+$")
MGI_RE = re.compile(r"^MGI:\d+$")
MIM_RE = re.compile(r"^MIM:\d+$")
CURIE_RE = re.compile(r"^([A-Za-z][A-Za-z0-9_]*):([^\s|]+)$")
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")

SpeciesLiteral = Literal["human", "mouse"]
NodeTypeLiteral = Literal["gene", "go_term", "pathway", "tissue"]
OrthologyTypeLiteral = Literal["1:1", "1:many", "many:1", "many:many"]
GeneOrthologyTypeLiteral = Literal["1:1", "1:many", "many:1", "many:many", "none"]
GoAspectLiteral = Literal["BP", "MF", "CC"]
BgeeQualityLiteral = Literal["gold quality", "silver quality"]
ViabilityLiteral = Literal["viable", "subviable", "lethal"]
ImpcStatusLiteral = Literal["phenotyped", "not_phenotyped"]
LabelStatusLiteral = Literal["positive", "tested_negative"]
LabelSourceLiteral = Literal["HPO", "IMPC", "MGI"]


def _reject_sentinel_or_whitespace(value: str, field_name: str) -> str:
    if value != value.strip():
        raise ValueError(f"{field_name} has leading or trailing whitespace: {value!r}")
    if value in FORBIDDEN_MISSING_SENTINELS:
        raise ValueError(f"{field_name} uses forbidden missing sentinel {value!r}; use '' instead")
    return value


def parse_required_str(value: str, field_name: str) -> str:
    """Validate a non-empty scalar string without missing sentinels."""
    value = _reject_sentinel_or_whitespace(value, field_name)
    if not value:
        raise ValueError(f"{field_name} must not be empty")
    return value


def parse_bool_cell(value: str, field_name: str) -> bool:
    """Parse strict lowercase ``'true'`` / ``'false'`` TSV boolean cell."""
    value = _reject_sentinel_or_whitespace(value, field_name)
    if value == "true":
        return True
    if value == "false":
        return False
    raise ValueError(f"{field_name} must be 'true' or 'false', got {value!r}")


def parse_int_cell(value: str, field_name: str) -> int:
    """Parse a strict base-10 integer TSV cell."""
    value = _reject_sentinel_or_whitespace(value, field_name)
    if not re.fullmatch(r"-?\d+", value):
        raise ValueError(f"{field_name} must be an integer, got {value!r}")
    return int(value)


def parse_optional_int_cell(value: str, field_name: str) -> int | None:
    """Parse an optional integer TSV cell (empty string -> ``None``)."""
    value = _reject_sentinel_or_whitespace(value, field_name)
    if value == "":
        return None
    return parse_int_cell(value, field_name)


def parse_float_cell(value: str, field_name: str) -> float:
    """Parse a finite float TSV cell."""
    value = _reject_sentinel_or_whitespace(value, field_name)
    if value == "":
        raise ValueError(f"{field_name} must be a finite float, got ''")
    try:
        parsed = float(value)
    except ValueError as exc:
        raise ValueError(f"{field_name} must be a float, got {value!r}") from exc
    if not math.isfinite(parsed):
        raise ValueError(f"{field_name} must be finite, got {value!r}")
    return parsed


def parse_optional_float_cell(value: str, field_name: str) -> float | None:
    """Parse an optional finite float TSV cell (empty string -> ``None``)."""
    value = _reject_sentinel_or_whitespace(value, field_name)
    if value == "":
        return None
    return parse_float_cell(value, field_name)


def parse_pipe_list(
    value: str,
    field_name: str,
    *,
    allow_empty: bool = False,
) -> tuple[str, ...]:
    """Parse a pipe-delimited cell, enforcing deduplicated lexicographic order."""
    value = _reject_sentinel_or_whitespace(value, field_name)
    if value == "":
        if allow_empty:
            return ()
        raise ValueError(f"{field_name} must be a non-empty pipe-separated list")
    parts = value.split("|")
    for item in parts:
        if not item or item != item.strip():
            raise ValueError(f"{field_name} contains blank or padded item in {value!r}")
        if item in FORBIDDEN_MISSING_SENTINELS:
            raise ValueError(f"{field_name} contains forbidden sentinel {item!r}")
    if len(set(parts)) != len(parts):
        raise ValueError(f"{field_name} contains duplicate values in {value!r}")
    sorted_parts = tuple(sorted(parts))
    if tuple(parts) != sorted_parts:
        raise ValueError(f"{field_name} values must be sorted lexicographically: {value!r}")
    return sorted_parts


def validate_curie(value: str, field_name: str) -> str:
    """Validate basic CURIE format and reject doubled prefixes like ``HGNC:HGNC:5``."""
    value = parse_required_str(value, field_name)
    match = CURIE_RE.fullmatch(value)
    if not match:
        raise ValueError(f"{field_name} must be a valid CURIE, got {value!r}")
    prefix, local_id = match.groups()
    if local_id.startswith(f"{prefix}:"):
        raise ValueError(f"{field_name} has duplicated prefix in CURIE: {value!r}")
    return value


def validate_xref_curie(value: str) -> str:
    """Validate normalized node xref CURIEs allowed in v1."""
    value = validate_curie(value, "xref")
    prefix = value.split(":", 1)[0]
    if prefix not in ALLOWED_XREF_PREFIXES:
        raise ValueError(f"Unsupported xref prefix {prefix!r} in {value!r}")
    if prefix == "UniProtKB" and not UNIPROT_RE.fullmatch(value):
        raise ValueError(f"Invalid UniProtKB xref format: {value!r}")
    if prefix == "Ensembl" and not ENSEMBL_RE.fullmatch(value):
        raise ValueError(f"Invalid Ensembl xref format: {value!r}")
    if prefix == "HGNC" and not HGNC_RE.fullmatch(value):
        raise ValueError(f"Invalid HGNC xref format: {value!r}")
    if prefix == "MGI" and not MGI_RE.fullmatch(value):
        raise ValueError(f"Invalid MGI xref format: {value!r}")
    if prefix == "MIM" and not MIM_RE.fullmatch(value):
        raise ValueError(f"Invalid MIM xref format: {value!r}")
    return value


class _ContractModel(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class FileChecksum(_ContractModel):
    """Per-file integrity entry recorded in ``manifest.json``."""

    sha256: str
    rows: int = Field(ge=0)

    @field_validator("sha256")
    @classmethod
    def _check_sha256(cls, val: str) -> str:
        if not SHA256_RE.fullmatch(val):
            raise ValueError(f"sha256 must be 64 lowercase hex chars, got {val!r}")
        return val


class SourceInfo(_ContractModel):
    """Source version entry recorded in ``manifest.json``."""

    id: str = Field(min_length=1)
    version: str = Field(min_length=1)


class Manifest(_ContractModel):
    """Root ``manifest.json`` schema for snapshot v1."""

    schema_version: Literal["1.0.0"]
    snapshot_id: str = Field(min_length=1)
    created_at: str = Field(min_length=1)
    git_commit: str = Field(min_length=1)
    species: tuple[SpeciesLiteral, SpeciesLiteral]
    taxon_ids: dict[SpeciesLiteral, str]
    sources: list[SourceInfo] = Field(min_length=1)
    files: dict[str, FileChecksum]

    @model_validator(mode="after")
    def _check_species_and_taxa(self) -> Self:
        if self.species != SPECIES:
            raise ValueError(f"manifest.species must be {list(SPECIES)}, got {list(self.species)}")
        if self.taxon_ids != SPECIES_TAXON:
            raise ValueError(f"manifest.taxon_ids must be {SPECIES_TAXON}, got {self.taxon_ids}")
        return self


class PhenotypeClassRow(_ContractModel):
    """Row schema for ``cross_species/classes.tsv``."""

    class_id: str
    class_name: str
    hp_root_ids: tuple[str, ...]
    is_viability_class: bool

    @field_validator("class_id")
    @classmethod
    def _check_class_id(cls, val: str) -> str:
        if not MP_RE.fullmatch(val):
            raise ValueError(f"class_id must match MP:\\d{{7}}, got {val!r}")
        return val

    @field_validator("hp_root_ids")
    @classmethod
    def _check_hp_roots(cls, val: tuple[str, ...]) -> tuple[str, ...]:
        if not val:
            raise ValueError("hp_root_ids must not be empty")
        for item in val:
            if not HP_RE.fullmatch(item):
                raise ValueError(f"hp_root_ids entry must match HP:\\d{{7}}, got {item!r}")
        return val

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            class_id=parse_required_str(row["class_id"], "class_id"),
            class_name=parse_required_str(row["class_name"], "class_name"),
            hp_root_ids=parse_pipe_list(row["hp_root_ids"], "hp_root_ids", allow_empty=False),
            is_viability_class=parse_bool_cell(row["is_viability_class"], "is_viability_class"),
        )


class OrthologRow(_ContractModel):
    """Row schema for ``cross_species/orthologs.tsv``."""

    human_gene_id: str
    mouse_gene_id: str
    orthology_type: OrthologyTypeLiteral
    algorithms_match: int = Field(ge=1)
    out_of_algorithms: int = Field(ge=1)
    is_best_human_to_mouse: bool
    is_best_mouse_to_human: bool
    algorithms: tuple[str, ...]

    @field_validator("human_gene_id", "mouse_gene_id")
    @classmethod
    def _check_gene_id(cls, val: str) -> str:
        if not NCBIGENE_RE.fullmatch(val):
            raise ValueError(f"gene_id must match NCBIGene:\\d+, got {val!r}")
        return val

    @model_validator(mode="after")
    def _check_algorithms_counts(self) -> Self:
        if self.algorithms_match > self.out_of_algorithms:
            raise ValueError(
                f"algorithms_match ({self.algorithms_match}) exceeds "
                f"out_of_algorithms ({self.out_of_algorithms})"
            )
        if not self.algorithms:
            raise ValueError("algorithms must not be empty")
        return self

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            human_gene_id=parse_required_str(row["human_gene_id"], "human_gene_id"),
            mouse_gene_id=parse_required_str(row["mouse_gene_id"], "mouse_gene_id"),
            orthology_type=parse_required_str(row["orthology_type"], "orthology_type"),  # type: ignore[arg-type]
            algorithms_match=parse_int_cell(row["algorithms_match"], "algorithms_match"),
            out_of_algorithms=parse_int_cell(row["out_of_algorithms"], "out_of_algorithms"),
            is_best_human_to_mouse=parse_bool_cell(
                row["is_best_human_to_mouse"], "is_best_human_to_mouse"
            ),
            is_best_mouse_to_human=parse_bool_cell(
                row["is_best_mouse_to_human"], "is_best_mouse_to_human"
            ),
            algorithms=parse_pipe_list(row["algorithms"], "algorithms", allow_empty=False),
        )


class GeneNodeRow(_ContractModel):
    """Row schema for ``<species>/nodes/gene.tsv``."""

    id: str
    name: str
    xrefs: tuple[str, ...]
    cds_length: int | None = Field(default=None, ge=1)
    num_coding_exons: int | None = Field(default=None, ge=1)
    has_ortholog: bool
    orthology_type: GeneOrthologyTypeLiteral
    n_orthologs: int = Field(ge=0)
    n_in_paralogs: int = Field(ge=0)
    gnomad_pli: float | None = Field(default=None, ge=0.0, le=1.0)
    gnomad_loeuf: float | None = Field(default=None, ge=0.0)
    gnomad_lof_oe: float | None = Field(default=None, ge=0.0)
    gnomad_mis_oe: float | None = Field(default=None, ge=0.0)
    gnomad_mis_z: float | None = None
    gnomad_syn_z: float | None = None
    impc_viability: ViabilityLiteral | None = None
    n_pubmed: int = Field(ge=0)
    impc_status: ImpcStatusLiteral | None = None
    impc_n_procedures_successful: int | None = Field(default=None, ge=0)
    impc_n_top_mp_assayed: int | None = Field(default=None, ge=0)

    @field_validator("id")
    @classmethod
    def _check_id(cls, val: str) -> str:
        if not NCBIGENE_RE.fullmatch(val):
            raise ValueError(f"gene node id must match NCBIGene:\\d+, got {val!r}")
        return val

    @field_validator("xrefs")
    @classmethod
    def _check_xrefs(cls, val: tuple[str, ...]) -> tuple[str, ...]:
        for xref in val:
            validate_xref_curie(xref)
        return val

    @model_validator(mode="after")
    def _check_orthology_consistency(self) -> Self:
        if self.has_ortholog:
            if self.orthology_type == "none":
                raise ValueError("has_ortholog=true cannot have orthology_type='none'")
            if self.n_orthologs < 1:
                raise ValueError("has_ortholog=true requires n_orthologs >= 1")
        else:
            if self.orthology_type != "none":
                raise ValueError("has_ortholog=false requires orthology_type='none'")
            if self.n_orthologs != 0 or self.n_in_paralogs != 0:
                raise ValueError(
                    "has_ortholog=false requires n_orthologs == 0 and n_in_paralogs == 0"
                )
        return self

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        impc_viability_raw = _reject_sentinel_or_whitespace(row["impc_viability"], "impc_viability")
        impc_status_raw = _reject_sentinel_or_whitespace(row["impc_status"], "impc_status")
        return cls(
            id=validate_curie(row["id"], "id"),
            name=parse_required_str(row["name"], "name"),
            xrefs=parse_pipe_list(row["xrefs"], "xrefs", allow_empty=True),
            cds_length=parse_optional_int_cell(row["cds_length"], "cds_length"),
            num_coding_exons=parse_optional_int_cell(row["num_coding_exons"], "num_coding_exons"),
            has_ortholog=parse_bool_cell(row["has_ortholog"], "has_ortholog"),
            orthology_type=parse_required_str(row["orthology_type"], "orthology_type"),  # type: ignore[arg-type]
            n_orthologs=parse_int_cell(row["n_orthologs"], "n_orthologs"),
            n_in_paralogs=parse_int_cell(row["n_in_paralogs"], "n_in_paralogs"),
            gnomad_pli=parse_optional_float_cell(row["gnomad_pli"], "gnomad_pli"),
            gnomad_loeuf=parse_optional_float_cell(row["gnomad_loeuf"], "gnomad_loeuf"),
            gnomad_lof_oe=parse_optional_float_cell(row["gnomad_lof_oe"], "gnomad_lof_oe"),
            gnomad_mis_oe=parse_optional_float_cell(row["gnomad_mis_oe"], "gnomad_mis_oe"),
            gnomad_mis_z=parse_optional_float_cell(row["gnomad_mis_z"], "gnomad_mis_z"),
            gnomad_syn_z=parse_optional_float_cell(row["gnomad_syn_z"], "gnomad_syn_z"),
            impc_viability=impc_viability_raw or None,  # type: ignore[arg-type]
            n_pubmed=parse_int_cell(row["n_pubmed"], "n_pubmed"),
            impc_status=impc_status_raw or None,  # type: ignore[arg-type]
            impc_n_procedures_successful=parse_optional_int_cell(
                row["impc_n_procedures_successful"], "impc_n_procedures_successful"
            ),
            impc_n_top_mp_assayed=parse_optional_int_cell(
                row["impc_n_top_mp_assayed"], "impc_n_top_mp_assayed"
            ),
        )


class GoTermNodeRow(_ContractModel):
    """Row schema for ``<species>/nodes/go_term.tsv``."""

    id: str
    name: str
    aspect: GoAspectLiteral

    @field_validator("id")
    @classmethod
    def _check_id(cls, val: str) -> str:
        if not GO_RE.fullmatch(val):
            raise ValueError(f"go_term node id must match GO:\\d{{7}}, got {val!r}")
        return val

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            id=validate_curie(row["id"], "id"),
            name=parse_required_str(row["name"], "name"),
            aspect=parse_required_str(row["aspect"], "aspect"),  # type: ignore[arg-type]
        )


class PathwayNodeRow(_ContractModel):
    """Row schema for ``<species>/nodes/pathway.tsv``."""

    id: str
    name: str

    @field_validator("id")
    @classmethod
    def _check_id(cls, val: str) -> str:
        if not (REACTOME_HUMAN_RE.fullmatch(val) or REACTOME_MOUSE_RE.fullmatch(val)):
            raise ValueError(f"pathway node id must match Reactome:R-(HSA|MMU)-\\d+, got {val!r}")
        return val

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            id=validate_curie(row["id"], "id"),
            name=parse_required_str(row["name"], "name"),
        )


class TissueNodeRow(_ContractModel):
    """Row schema for ``<species>/nodes/tissue.tsv``."""

    id: str
    name: str

    @field_validator("id")
    @classmethod
    def _check_id(cls, val: str) -> str:
        if not UBERON_RE.fullmatch(val):
            raise ValueError(f"tissue node id must match UBERON:\\d{{7}}, got {val!r}")
        return val

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            id=validate_curie(row["id"], "id"),
            name=parse_required_str(row["name"], "name"),
        )


class LabelRow(_ContractModel):
    """Row schema for ``<species>/labels.tsv``."""

    gene_id: str
    class_id: str
    status: LabelStatusLiteral
    source: LabelSourceLiteral
    source_terms: tuple[str, ...]
    min_distance: int | None = Field(default=None, ge=0)

    @field_validator("gene_id")
    @classmethod
    def _check_gene_id(cls, val: str) -> str:
        if not NCBIGENE_RE.fullmatch(val):
            raise ValueError(f"gene_id must match NCBIGene:\\d+, got {val!r}")
        return val

    @field_validator("class_id")
    @classmethod
    def _check_class_id(cls, val: str) -> str:
        if not MP_RE.fullmatch(val):
            raise ValueError(f"class_id must match MP:\\d{{7}}, got {val!r}")
        return val

    @model_validator(mode="after")
    def _check_status_terms_consistency(self) -> Self:
        if self.status == "positive":
            if not self.source_terms:
                raise ValueError("positive label requires non-empty source_terms")
            if self.min_distance is None:
                raise ValueError("positive label requires non-empty min_distance")
            expected_re = HP_RE if self.source == "HPO" else MP_RE
            for term in self.source_terms:
                if not expected_re.fullmatch(term):
                    raise ValueError(
                        f"source {self.source} term {term!r} does not match {expected_re.pattern}"
                    )
        else:
            if self.source_terms:
                raise ValueError("tested_negative label must have empty source_terms")
            if self.min_distance is not None:
                raise ValueError("tested_negative label must have empty min_distance")
        return self

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            gene_id=parse_required_str(row["gene_id"], "gene_id"),
            class_id=parse_required_str(row["class_id"], "class_id"),
            status=parse_required_str(row["status"], "status"),  # type: ignore[arg-type]
            source=parse_required_str(row["source"], "source"),  # type: ignore[arg-type]
            source_terms=parse_pipe_list(row["source_terms"], "source_terms", allow_empty=True),
            min_distance=parse_optional_int_cell(row["min_distance"], "min_distance"),
        )


class GeneInteractsRow(_ContractModel):
    """Row schema for ``<species>/edges/gene_interacts_with_gene.tsv``."""

    source_id: str
    target_id: str
    n_low_throughput: int = Field(ge=0)
    n_high_throughput: int = Field(ge=0)
    n_publications: int = Field(ge=1)

    @field_validator("source_id", "target_id")
    @classmethod
    def _check_gene_id(cls, val: str) -> str:
        if not NCBIGENE_RE.fullmatch(val):
            raise ValueError(f"id must match NCBIGene:\\d+, got {val!r}")
        return val

    @model_validator(mode="after")
    def _check_undirected_canonical(self) -> Self:
        if self.source_id == self.target_id:
            raise ValueError(f"Self-loop interaction not allowed: {self.source_id}")
        if self.source_id > self.target_id:
            raise ValueError(
                f"Undirected edge must satisfy source_id < target_id: "
                f"{self.source_id} > {self.target_id}"
            )
        if self.n_low_throughput + self.n_high_throughput < 1:
            raise ValueError("n_low_throughput + n_high_throughput must be >= 1")
        return self

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            source_id=parse_required_str(row["source_id"], "source_id"),
            target_id=parse_required_str(row["target_id"], "target_id"),
            n_low_throughput=parse_int_cell(row["n_low_throughput"], "n_low_throughput"),
            n_high_throughput=parse_int_cell(row["n_high_throughput"], "n_high_throughput"),
            n_publications=parse_int_cell(row["n_publications"], "n_publications"),
        )


class GeneHasGoRow(_ContractModel):
    """Row schema for ``<species>/edges/gene_has_go_term.tsv``."""

    source_id: str
    target_id: str
    evidence_codes: tuple[str, ...]
    n_publications: int = Field(ge=0)

    @field_validator("source_id")
    @classmethod
    def _check_source(cls, val: str) -> str:
        if not NCBIGENE_RE.fullmatch(val):
            raise ValueError(f"source_id must match NCBIGene:\\d+, got {val!r}")
        return val

    @field_validator("target_id")
    @classmethod
    def _check_target(cls, val: str) -> str:
        if not GO_RE.fullmatch(val):
            raise ValueError(f"target_id must match GO:\\d{{7}}, got {val!r}")
        return val

    @field_validator("evidence_codes")
    @classmethod
    def _check_evidence_codes(cls, val: tuple[str, ...]) -> tuple[str, ...]:
        if not val:
            raise ValueError("evidence_codes must not be empty")
        for code in val:
            if code in FORBIDDEN_GO_EVIDENCE_CODES:
                raise ValueError(f"Forbidden GO evidence code {code!r} (anti-leakage rule)")
            if code not in ALLOWED_GO_EVIDENCE_CODES:
                raise ValueError(f"Unknown GO evidence code {code!r}")
        return val

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            source_id=parse_required_str(row["source_id"], "source_id"),
            target_id=parse_required_str(row["target_id"], "target_id"),
            evidence_codes=parse_pipe_list(
                row["evidence_codes"], "evidence_codes", allow_empty=False
            ),
            n_publications=parse_int_cell(row["n_publications"], "n_publications"),
        )


class GeneInPathwayRow(_ContractModel):
    """Row schema for ``<species>/edges/gene_in_pathway.tsv``."""

    source_id: str
    target_id: str
    evidence_codes: tuple[str, ...]

    @field_validator("source_id")
    @classmethod
    def _check_source(cls, val: str) -> str:
        if not NCBIGENE_RE.fullmatch(val):
            raise ValueError(f"source_id must match NCBIGene:\\d+, got {val!r}")
        return val

    @field_validator("target_id")
    @classmethod
    def _check_target(cls, val: str) -> str:
        if not (REACTOME_HUMAN_RE.fullmatch(val) or REACTOME_MOUSE_RE.fullmatch(val)):
            raise ValueError(f"target_id must match Reactome:R-(HSA|MMU)-\\d+, got {val!r}")
        return val

    @field_validator("evidence_codes")
    @classmethod
    def _check_evidence_codes(cls, val: tuple[str, ...]) -> tuple[str, ...]:
        if not val:
            raise ValueError("evidence_codes must not be empty")
        return val

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            source_id=parse_required_str(row["source_id"], "source_id"),
            target_id=parse_required_str(row["target_id"], "target_id"),
            evidence_codes=parse_pipe_list(
                row["evidence_codes"], "evidence_codes", allow_empty=False
            ),
        )


class GeneExpressedRow(_ContractModel):
    """Row schema for ``<species>/edges/gene_expressed_in_tissue.tsv``."""

    source_id: str
    target_id: str
    best_call_quality: BgeeQualityLiteral
    max_expression_score: float = Field(ge=0.0, le=100.0)
    min_fdr: float = Field(ge=0.0, le=1.0)

    @field_validator("source_id")
    @classmethod
    def _check_source(cls, val: str) -> str:
        if not NCBIGENE_RE.fullmatch(val):
            raise ValueError(f"source_id must match NCBIGene:\\d+, got {val!r}")
        return val

    @field_validator("target_id")
    @classmethod
    def _check_target(cls, val: str) -> str:
        if not UBERON_RE.fullmatch(val):
            raise ValueError(f"target_id must match UBERON:\\d{{7}}, got {val!r}")
        return val

    @classmethod
    def from_tsv_row(cls, row: dict[str, str]) -> Self:
        """Parse and validate a raw TSV row dictionary."""
        return cls(
            source_id=parse_required_str(row["source_id"], "source_id"),
            target_id=parse_required_str(row["target_id"], "target_id"),
            best_call_quality=parse_required_str(row["best_call_quality"], "best_call_quality"),  # type: ignore[arg-type]
            max_expression_score=parse_float_cell(
                row["max_expression_score"], "max_expression_score"
            ),
            min_fdr=parse_float_cell(row["min_fdr"], "min_fdr"),
        )


NODE_ROW_MODELS: dict[str, type[_ContractModel]] = {
    "gene": GeneNodeRow,
    "go_term": GoTermNodeRow,
    "pathway": PathwayNodeRow,
    "tissue": TissueNodeRow,
}

EDGE_ROW_MODELS: dict[str, type[_ContractModel]] = {
    "gene_interacts_with_gene": GeneInteractsRow,
    "gene_has_go_term": GeneHasGoRow,
    "gene_in_pathway": GeneInPathwayRow,
    "gene_expressed_in_tissue": GeneExpressedRow,
}
