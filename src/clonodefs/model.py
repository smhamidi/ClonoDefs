"""Small immutable records passed between analysis stages."""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class Sequence:
    id: str
    count: int
    v_allele: str
    d_allele: str
    j_allele: str
    v_gene: str
    j_gene: str
    v_family: str
    j_family: str
    cdr3_aa: str
    junction_aa: str
    vj_in_frame: bool | None
    productive: bool | None
    vdj_nt: str
    tree_nt: str
    v_identity: float | None
    v_call_candidates: tuple[str, ...] = ()
    d_call_candidates: tuple[str, ...] = ()
    j_call_candidates: tuple[str, ...] = ()

    @property
    def locus(self) -> str:
        return self.v_gene[:3]


@dataclass(frozen=True, slots=True)
class Exclusion:
    sequence_id: str
    reason: str
