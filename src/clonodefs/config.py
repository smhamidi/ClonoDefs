"""Public configuration and TOML loading."""

from __future__ import annotations

import tomllib
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import get_type_hints


@dataclass(frozen=True)
class InputConfig:
    path: str = ""
    source: str = "auto"
    count_column: str = ""
    minimum_exact_nt_count: int = 4
    reject_ambiguous_alignment: bool = True
    require_j_alignment: bool = True
    require_productive: bool = False
    require_unambiguous_cdr3: bool = False
    ambiguous_call_policy: str = "first"
    partition_column: str = ""


@dataclass(frozen=True)
class CloneConfig:
    cdr3_similarity_threshold: float = 0.7
    similarity_metric: str = "starter"
    v_j_level: str = "gene"
    algorithm: str = "bdive"
    chunk_size: int = 250
    length_tolerance: int = 0
    ighj6_length_tolerance: int = 1
    refine: bool = True
    refinement_passes: int = 5


@dataclass(frozen=True)
class L1Config:
    nucleotide_source: str = "auto"
    coverage: str = "exclude_incomplete"


@dataclass(frozen=True)
class L2Config:
    d_allele: str = "required"
    ambiguous_alleles: str = "exclude"
    check_anchors: bool = True
    v_anchor: str = "C"
    j_anchors: str = "WF"
    require_in_frame: bool = True
    representative: str = "highest_v_identity"


@dataclass(frozen=True)
class L3Config:
    v_j_level: str = "family"


@dataclass(frozen=True)
class L4Config:
    similarity_threshold: float = 0.8
    similarity_metric: str = "levenshtein"


@dataclass(frozen=True)
class L5Config:
    similarity_threshold: float = 0.8


@dataclass(frozen=True)
class ClonotypeConfig:
    definition: str = "L3"
    # These two options also accept TOML files from the previous release.
    similarity_threshold: float | None = None
    similarity_metric: str | None = None
    l1: L1Config = field(default_factory=L1Config)
    l2: L2Config = field(default_factory=L2Config)
    l3: L3Config = field(default_factory=L3Config)
    l4: L4Config = field(default_factory=L4Config)
    l5: L5Config = field(default_factory=L5Config)

    @property
    def threshold(self) -> float:
        if self.similarity_threshold is not None:
            return self.similarity_threshold
        return (
            self.l5.similarity_threshold
            if self.definition == "L5"
            else self.l4.similarity_threshold
        )

    @property
    def metric(self) -> str:
        if self.definition == "L5":
            return "hamming"
        return self.similarity_metric or self.l4.similarity_metric


@dataclass(frozen=True)
class RootConfig:
    method: str = "starter"


@dataclass(frozen=True)
class TreeConfig:
    enabled: bool = True
    top_clones: int = 5
    max_clonotypes_per_clone: int = 30
    alignment: str = "muscle"
    distance_metric: str = "hamming"
    muscle_executable: str = "muscle"
    muscle_version: int = 5
    muscle_timeout_seconds: int = 120
    require_complete_vdj: bool = True
    # Supported for configurations written before the [root] section existed.
    root_method: str = ""


@dataclass(frozen=True)
class Config:
    input: InputConfig = field(default_factory=InputConfig)
    clone: CloneConfig = field(default_factory=CloneConfig)
    clonotype: ClonotypeConfig = field(default_factory=ClonotypeConfig)
    tree: TreeConfig = field(default_factory=TreeConfig)
    root: RootConfig = field(default_factory=RootConfig)

    @property
    def root_method(self) -> str:
        return self.tree.root_method or self.root.method

    def validate(self) -> None:
        if not self.input.path:
            raise ValueError("input.path is required")
        choices("input.source", self.input.source, "auto", "airr", "imgt")
        if self.input.minimum_exact_nt_count < 1:
            raise ValueError("input.minimum_exact_nt_count must be at least 1")
        choices(
            "input.ambiguous_call_policy",
            self.input.ambiguous_call_policy,
            "first",
            "reject_cross_gene",
        )
        threshold(
            "clone.cdr3_similarity_threshold", self.clone.cdr3_similarity_threshold
        )
        choices(
            "clone.similarity_metric",
            self.clone.similarity_metric,
            "starter",
            "levenshtein",
            "hamming",
            "alignment",
        )
        choices("clone.v_j_level", self.clone.v_j_level, "family", "gene", "allele")
        choices("clone.algorithm", self.clone.algorithm, "bdive", "all_pairs")
        if self.clone.chunk_size < 1:
            raise ValueError("clone.chunk_size must be positive")
        if (
            min(
                self.clone.length_tolerance,
                self.clone.ighj6_length_tolerance,
                self.clone.refinement_passes,
            )
            < 0
        ):
            raise ValueError(
                "clone length tolerances and refinement_passes must be nonnegative"
            )

        presets = self.clonotype
        choices(
            "clonotype.definition", presets.definition, "L1", "L2", "L3", "L4", "L5"
        )
        if presets.similarity_threshold is not None:
            threshold("clonotype.similarity_threshold", presets.similarity_threshold)
        if presets.similarity_metric is not None:
            choices(
                "clonotype.similarity_metric",
                presets.similarity_metric,
                "levenshtein",
                "hamming",
                "alignment",
            )
        choices(
            "clonotype.l1.nucleotide_source",
            presets.l1.nucleotide_source,
            "auto",
            "coordinates",
            "alignment",
        )
        choices(
            "clonotype.l1.coverage",
            presets.l1.coverage,
            "exclude_incomplete",
            "require_confirmed",
        )
        choices(
            "clonotype.l2.d_allele", presets.l2.d_allele, "required", "when_applicable"
        )
        choices(
            "clonotype.l2.ambiguous_alleles",
            presets.l2.ambiguous_alleles,
            "exclude",
            "first",
        )
        choices(
            "clonotype.l2.representative",
            presets.l2.representative,
            "highest_v_identity",
            "abundance",
        )
        amino_acids = set("ACDEFGHIKLMNPQRSTVWY")
        if len(presets.l2.v_anchor) != 1 or presets.l2.v_anchor not in amino_acids:
            raise ValueError("clonotype.l2.v_anchor must be one uppercase amino acid")
        if not presets.l2.j_anchors or set(presets.l2.j_anchors) - amino_acids:
            raise ValueError(
                "clonotype.l2.j_anchors must contain uppercase amino acids"
            )
        choices(
            "clonotype.l3.v_j_level",
            presets.l3.v_j_level,
            "family",
            "gene",
            "allele",
            "cdr3_only",
        )
        threshold("clonotype.l4.similarity_threshold", presets.l4.similarity_threshold)
        choices(
            "clonotype.l4.similarity_metric",
            presets.l4.similarity_metric,
            "levenshtein",
            "hamming",
            "alignment",
        )
        threshold("clonotype.l5.similarity_threshold", presets.l5.similarity_threshold)

        tree = self.tree
        if tree.top_clones < 0 or tree.max_clonotypes_per_clone < 1:
            raise ValueError(
                "tree limits must be nonnegative, with at least one clonotype"
            )
        choices("tree.alignment", tree.alignment, "muscle", "pairwise")
        choices("tree.distance_metric", tree.distance_metric, "levenshtein", "hamming")
        if tree.muscle_version not in {3, 5} or not tree.muscle_executable:
            raise ValueError(
                "tree requires a MUSCLE executable name and muscle_version of 3 or 5"
            )
        if tree.muscle_timeout_seconds < 1:
            raise ValueError("tree.muscle_timeout_seconds must be positive")
        choices(
            "root.method",
            self.root_method,
            "starter",
            "most_abundant_clonotype",
            "highest_v_identity",
        )

    def as_dict(self) -> dict:
        return asdict(self)


def choices(option: str, value: str, *allowed: str) -> None:
    if value not in allowed:
        raise ValueError(f"{option} must be one of {', '.join(allowed)}")


def threshold(option: str, value: float) -> None:
    if not 0 < value <= 1:
        raise ValueError(f"{option} must be in (0, 1]")


def _load_section(cls, values: object, section: str):
    if not isinstance(values, dict):
        raise TypeError(f"{section} must be a TOML table")
    types = get_type_hints(cls)
    unknown = values.keys() - types.keys()
    if unknown:
        raise ValueError(f"Unknown {section} option: {', '.join(sorted(unknown))}")
    parsed = {}
    for key, value in values.items():
        kind = types[key]
        name = f"{section}.{key}" if section != "configuration" else key
        if isinstance(kind, type) and hasattr(kind, "__dataclass_fields__"):
            parsed[key] = _load_section(kind, value, name)
            continue
        if kind in (float, float | None):
            valid = type(value) in (int, float)
        elif kind == str | None:
            valid = type(value) is str
        else:
            valid = type(value) is kind
        if not valid:
            raise ValueError(f"{name} has an incorrect TOML type")
        parsed[key] = value
    return cls(**parsed)


def load_config(path: str | Path) -> Config:
    with Path(path).open("rb") as handle:
        try:
            config = _load_section(Config, tomllib.load(handle), "configuration")
        except TypeError as error:
            raise ValueError(str(error)) from error
    config.validate()
    return config
