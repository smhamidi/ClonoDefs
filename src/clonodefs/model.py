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
    additional_d_calls: tuple[tuple[str, ...], ...] = ()
    complete_vdj: bool | None = None
    vdj_source: str = ""
    coordinate_nt: str = ""
    aligned_nt: str = ""
    tree_nt_source: str = ""
    j_nt: str = ""
    germline_nt: str = ""
    germline_source: str = ""
    j_identity: float | None = None
    d_identity: float | None = None
    partition: str = ""
    input_row: int = 0

    @property
    def locus(self) -> str:
        return self.v_gene[:3]


@dataclass(frozen=True, slots=True)
class Exclusion:
    sequence_id: str
    reason: str
    stage: str = "clonotypes"
    input_row: int = 0
