"""Rooted sequence-distance trees with pairwise nucleotide edit distances.

The trees summarize observed representatives. They do not infer ancestors.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable
from dataclasses import dataclass

from Levenshtein import hamming

from .model import Sequence
from .similarity import edit_distance


@dataclass(frozen=True)
class Edge:
    parent: str
    child: str
    distance: int


def distance(a: str, b: str) -> int:
    """Unit-cost nucleotide Levenshtein distance, including indels."""
    return edit_distance(a, b)


def pairwise_align(reference: str, query: str) -> tuple[str, str]:
    """One optimal unit-cost edit alignment with deterministic tie breaks.

    This produces an alignment for a *single tree edge*. Separate edge
    alignments are not merged into a multiple sequence alignment.
    """
    n, m = len(reference), len(query)
    previous = list(range(m + 1))
    traceback = bytearray((n + 1) * (m + 1))
    for i in range(1, n + 1):
        current = [i] + [0] * m
        for j in range(1, m + 1):
            diagonal = previous[j - 1] + (reference[i - 1] != query[j - 1])
            up = previous[j] + 1
            left = current[j - 1] + 1
            best = min(diagonal, up, left)
            current[j] = best
            traceback[i * (m + 1) + j] = (
                0 if diagonal == best else 1 if up == best else 2
            )
        previous = current
    aligned_reference: list[str] = []
    aligned_query: list[str] = []
    i, j = n, m
    while i or j:
        direction = 2 if not i else 1 if not j else traceback[i * (m + 1) + j]
        if direction == 0:
            aligned_reference.append(reference[i - 1])
            aligned_query.append(query[j - 1])
            i -= 1
            j -= 1
        elif direction == 1:
            aligned_reference.append(reference[i - 1])
            aligned_query.append("-")
            i -= 1
        else:
            aligned_reference.append("-")
            aligned_query.append(query[j - 1])
            j -= 1
    return "".join(reversed(aligned_reference)), "".join(reversed(aligned_query))


def spanning_tree(
    sequences: dict[str, str],
    root_id: str,
    abundance: dict[str, int],
    score: Callable[[str, str], int] = distance,
) -> list[Edge]:
    """Prim MST for the selected distance, rooted at root_id.

    Abundance breaks ties in tree edge selection only. It does not affect
    clone or clonotype membership. IDs provide the final stable tie break.
    """
    if root_id not in sequences:
        raise ValueError("Tree root is absent from sequences")
    if any(not sequence for sequence in sequences.values()):
        raise ValueError("Tree nucleotide sequences must be nonempty")
    unseen = set(sequences) - {root_id}
    best: dict[str, tuple[int, int, str]] = {}
    for child in unseen:
        best[child] = (
            score(sequences[root_id], sequences[child]),
            -abundance[root_id] - abundance[child],
            root_id,
        )
    edges: list[Edge] = []
    while unseen:
        child = min(unseen, key=lambda candidate: (*best[candidate], candidate))
        length, _, parent = best[child]
        edges.append(Edge(parent, child, length))
        unseen.remove(child)
        for other in unseen:
            candidate = (
                score(sequences[child], sequences[other]),
                -abundance[child] - abundance[other],
                child,
            )
            best[other] = min(best[other], candidate)
    return edges


def hamming_distance(a: str, b: str) -> int:
    return hamming(a, b, pad=False)


def newick(edges: list[Edge], root: str) -> str:
    children: dict[str, list[tuple[str, int]]] = {}
    for edge in edges:
        children.setdefault(edge.parent, []).append((edge.child, edge.distance))

    def quote(label: str) -> str:
        return "'" + label.replace("'", "''") + "'"

    parts = []
    pending: list[str | tuple[str, int | None]] = [(root, None)]
    while pending:
        item = pending.pop()
        if isinstance(item, str):
            parts.append(item)
            continue
        node, distance_to_parent = item
        label = quote(node)
        if distance_to_parent is not None:
            label += f":{distance_to_parent}"
        offspring = sorted(children.get(node, []))
        if not offspring:
            parts.append(label)
            continue
        parts.append("(")
        pending.append(")" + label)
        for index in range(len(offspring) - 1, -1, -1):
            pending.append(offspring[index])
            if index:
                pending.append(",")
    return "".join(parts) + ";\n"


def choose_representatives(
    sequences: list[Sequence],
    clonotype_by_id: dict[str, str],
    *,
    require_tree_nt: bool = False,
    prefer_v_identity: bool = False,
    require_complete_vdj: bool = False,
) -> dict[str, Sequence]:
    """Pick the modal CDR3 or, for trees, modal usable nucleotide variant.

    The general representative exists even if no tree nucleotide sequence is
    available. Tree representatives are selected separately from usable rows.
    """
    grouped: dict[str, list[Sequence]] = defaultdict(list)
    for seq in sequences:
        if (
            seq.id in clonotype_by_id
            and (not require_tree_nt or seq.tree_nt)
            and (not require_complete_vdj or seq.complete_vdj is True)
        ):
            grouped[clonotype_by_id[seq.id]].append(seq)
    reps: dict[str, Sequence] = {}
    for clonotype, members in grouped.items():
        if prefer_v_identity:
            reps[clonotype] = min(
                members,
                key=lambda seq: (
                    -(seq.v_identity if seq.v_identity is not None else -1),
                    -len(seq.vdj_nt),
                    -seq.count,
                    seq.id,
                ),
            )
            continue
        exact_counts: dict[str, int] = defaultdict(int)
        for seq in members:
            key = seq.tree_nt if require_tree_nt else seq.cdr3_aa
            exact_counts[key] += seq.count
        best_variant = min(exact_counts, key=lambda key: (-exact_counts[key], key))
        reps[clonotype] = min(
            (
                seq
                for seq in members
                if (seq.tree_nt if require_tree_nt else seq.cdr3_aa) == best_variant
            ),
            key=lambda seq: (-seq.count, seq.id),
        )
    return reps
