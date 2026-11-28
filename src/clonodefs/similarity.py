"""CDR3 similarity with explicit normalization and length behavior."""

from functools import lru_cache


@lru_cache(maxsize=200_000)
def edit_distance(a: str, b: str) -> int:
    """Unit-cost Levenshtein distance using a bit-vector recurrence.

    Python's arbitrary-width integers handle long nucleotide sequences while
    avoiding a Python-level cell loop for every pair in a distance tree.
    """
    if not a:
        return len(b)
    if not b:
        return len(a)
    if len(a) > len(b):
        a, b = b, a
    masks: dict[str, int] = {}
    for i, char in enumerate(a):
        masks[char] = masks.get(char, 0) | (1 << i)
    width = (1 << len(a)) - 1
    high_bit = 1 << (len(a) - 1)
    positive = width
    negative = 0
    score = len(a)
    for char in b:
        equal = masks.get(char, 0)
        any_change = equal | negative
        horizontal = (((equal & positive) + positive) ^ positive) | equal
        positive_horizontal = negative | ~(horizontal | positive)
        negative_horizontal = positive & horizontal
        if positive_horizontal & high_bit:
            score += 1
        elif negative_horizontal & high_bit:
            score -= 1
        positive_horizontal = (positive_horizontal << 1) | 1
        negative_horizontal <<= 1
        positive = (negative_horizontal | ~(any_change | positive_horizontal)) & width
        negative = (positive_horizontal & any_change) & width
    return score


def similarity(a: str, b: str, metric: str) -> float:
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    if metric == "starter":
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
        return sum(x == y for x, y in zip(a, b)) / len(a)
    if metric == "levenshtein":
        length = max(len(a), len(b))
        return (length - edit_distance(a, b)) / length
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
