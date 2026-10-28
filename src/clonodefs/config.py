"""Validated, public analysis configuration."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
import tomllib


@dataclass(frozen=True)
class InputConfig:
    path: str = ""
    count_column: str = ""  # empty means one observation per AIRR row
    minimum_exact_nt_count: int = 1
    require_productive: bool = False
    ambiguous_call_policy: str = "reject_cross_gene"


@dataclass(frozen=True)
class CloneConfig:
    cdr3_similarity_threshold: float = 0.7
    similarity_metric: str = "levenshtein"
    v_j_level: str = "family"


@dataclass(frozen=True)
class ClonotypeConfig:
    definition: str = "L3"
    similarity_threshold: float = 0.8
    similarity_metric: str = "levenshtein"  # L4 only; L5 uses positional identity


@dataclass(frozen=True)
class TreeConfig:
    enabled: bool = True
    top_clones: int = 5
    max_clonotypes_per_clone: int = 30
    root_method: str = "most_abundant_clonotype"


@dataclass(frozen=True)
class Config:
    input: InputConfig = field(default_factory=InputConfig)
    clone: CloneConfig = field(default_factory=CloneConfig)
    clonotype: ClonotypeConfig = field(default_factory=ClonotypeConfig)
    tree: TreeConfig = field(default_factory=TreeConfig)

    def validate(self) -> None:
        if not self.input.path:
            raise ValueError("input.path is required")
        if self.input.minimum_exact_nt_count < 1:
            raise ValueError("input.minimum_exact_nt_count must be at least 1")
        if self.input.ambiguous_call_policy not in {"reject_cross_gene", "first"}:
            raise ValueError(
                "input.ambiguous_call_policy must be reject_cross_gene or first"
            )
        if not 0 < self.clone.cdr3_similarity_threshold <= 1:
            raise ValueError("clone.cdr3_similarity_threshold must be in (0, 1]")
        if self.clone.similarity_metric not in {"levenshtein", "hamming"}:
            raise ValueError("clone.similarity_metric must be levenshtein or hamming")
        if self.clone.v_j_level not in {"family", "gene"}:
            raise ValueError("clone.v_j_level must be family or gene")
        if self.clonotype.definition not in {"L1", "L2", "L3", "L4", "L5"}:
            raise ValueError("clonotype.definition must be L1, L2, L3, L4, or L5")
        if not 0 < self.clonotype.similarity_threshold <= 1:
            raise ValueError("clonotype.similarity_threshold must be in (0, 1]")
        if self.clonotype.similarity_metric not in {"levenshtein", "hamming"}:
            raise ValueError(
                "clonotype.similarity_metric must be levenshtein or hamming"
            )
        if self.tree.top_clones < 0 or self.tree.max_clonotypes_per_clone < 1:
            raise ValueError(
                "tree limits must be nonnegative, with at least one clonotype"
            )
        if self.tree.root_method not in {
            "most_abundant_clonotype",
            "highest_v_identity",
        }:
            raise ValueError("tree.root_method is invalid")

    def as_dict(self) -> dict:
        return asdict(self)


def load_config(path: str | Path) -> Config:
    source = Path(path)
    with source.open("rb") as handle:
        data = tomllib.load(handle)
    if set(data) - {"input", "clone", "clonotype", "tree"}:
        raise ValueError(
            f"Unknown configuration section: {sorted(set(data) - {'input', 'clone', 'clonotype', 'tree'})}"
        )
    sections = {}
    for name, cls in (
        ("input", InputConfig),
        ("clone", CloneConfig),
        ("clonotype", ClonotypeConfig),
        ("tree", TreeConfig),
    ):
        values = data.get(name, {})
        if not isinstance(values, dict):
            raise ValueError(f"{name} must be a TOML table")
        allowed = set(cls.__dataclass_fields__)
        unknown = set(values) - allowed
        if unknown:
            raise ValueError(f"Unknown {name} option: {sorted(unknown)}")
        for key, value in values.items():
            expected = cls.__dataclass_fields__[key].type
            # Annotations are postponed; compare their textual form.
            kind = str(expected)
            wanted = (
                bool
                if kind == "bool"
                else int if kind == "int" else float if kind == "float" else str
            )
            if wanted is float:
                good = type(value) in (int, float)
            else:
                good = type(value) is wanted
            if not good:
                raise ValueError(f"{name}.{key} must be {kind}")
        sections[name] = cls(**values)
    config = Config(**sections)
    config.validate()
    return config
