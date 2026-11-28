"""CDR3 similarity with explicit normalization and length behavior."""

from Levenshtein import distance as edit_distance
from Levenshtein import editops, hamming


def similarity(a: str, b: str, metric: str) -> float:
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    if metric == "length_aware":
        if len(a) == len(b):
            return similarity(a, b, "hamming")
        short, long = (a, b) if len(a) < len(b) else (b, a)
        length = len(short)
        candidates = (
            similarity(short, long[:length], "hamming"),
            similarity(short, long[-length:], "hamming"),
            1 - 2 * edit_distance(short, long) / (length + len(long)),
        )
        return max(round(score * 100) for score in candidates) / 100
    if metric == "hamming":
        if len(a) != len(b):
            return 0.0
        return (len(a) - hamming(a, b, pad=False)) / len(a)
    if metric == "levenshtein":
        length = max(len(a), len(b))
        return (length - edit_distance(a, b)) / length
    if metric == "alignment":
        first, second = sorted((a, b))
        edits = editops(first, second)
        columns = len(first) + sum(operation == "insert" for operation, _, _ in edits)
        return (columns - len(edits)) / columns
    raise ValueError(f"Unknown similarity metric: {metric}")


def all_pairs_partition(
    strings: set[str], threshold: float, metric: str
) -> list[list[str]]:
    """Lexical first-fit partition where every pair in a group passes.

    Similarity is not transitive, so a pairwise definition does not determine a
    unique partition. This explicit convention is invariant to read abundance
    and input row order. It is not agglomerative complete-link clustering.
    """
    groups: list[list[str]] = []
    for sequence in sorted(strings):
        placed = False
        for group in groups:
            if all(
                similarity(sequence, member, metric) >= threshold for member in group
            ):
                group.append(sequence)
                placed = True
                break
        if not placed:
            groups.append([sequence])
    return groups
