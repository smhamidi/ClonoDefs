"""B-DIVE consensus preclustering and nearest-cluster refinement."""

from __future__ import annotations

from collections import Counter, defaultdict
from functools import lru_cache

from Levenshtein import distance as levenshtein_distance
from Levenshtein import median

from .config import CloneConfig
from .model import Sequence
from .similarity import similarity

AMINO_ACID_ORDER = {aa: i for i, aa in enumerate("ACDEFGHIKLMNPQRSTVWY*.X")}


class ConsensusCluster:
    def __init__(self, seed: str):
        self.strings = [seed]
        self.counts = [Counter(char) for char in seed]
        self.consensus = seed

    def add(self, cdr3: str) -> None:
        self.strings.append(cdr3)
        for counts, char in zip(self.counts, cdr3):
            counts[char] += 1
        self.consensus = "".join(
            min(
                counts,
                key=lambda char: (-counts[char], AMINO_ACID_ORDER.get(char, 99), char),
            )
            for counts in self.counts
        )


def _chunk_clusters(strings: list[str], config: CloneConfig) -> list[ConsensusCluster]:
    groups: list[ConsensusCluster] = []
    for sequence in strings:
        best_index = None
        best_score = config.cdr3_similarity_threshold
        for index, cluster in enumerate(groups):
            score = similarity(sequence, cluster.consensus, config.similarity_metric)
            if score >= best_score:
                best_score = score
                best_index = index
        if best_index is None:
            groups.append(ConsensusCluster(sequence))
        else:
            cluster = groups.pop(best_index)
            cluster.add(sequence)
            groups.append(cluster)
    return groups


def _precluster(block: list[Sequence], config: CloneConfig) -> list[list[Sequence]]:
    by_cdr3: dict[str, list[Sequence]] = defaultdict(list)
    by_length: dict[int, list[str]] = defaultdict(list)
    for seq in block:
        if seq.cdr3_aa not in by_cdr3:
            by_length[len(seq.cdr3_aa)].append(seq.cdr3_aa)
        by_cdr3[seq.cdr3_aa].append(seq)

    length_tolerance = (
        config.ighj6_length_tolerance
        if all(seq.j_gene == "IGHJ6" for seq in block)
        else config.length_tolerance
    )
    groups: list[list[str]] = []
    for strings in by_length.values():
        for start in range(0, len(strings), config.chunk_size):
            unmerged = []
            for cluster in _chunk_clusters(
                strings[start : start + config.chunk_size], config
            ):
                seed = cluster.strings[0]
                best_index = None
                best_score = config.cdr3_similarity_threshold
                for index, group in enumerate(groups):
                    other = group[0]
                    if abs(len(seed) - len(other)) <= length_tolerance:
                        score = similarity(seed, other, config.similarity_metric)
                        if score >= best_score:
                            best_index = index
                            best_score = score
                if best_index is None:
                    unmerged.append(cluster.strings)
                else:
                    groups[best_index].extend(cluster.strings)
            groups.extend(unmerged)
    return [[seq for cdr3 in group for seq in by_cdr3[cdr3]] for group in groups]


def _refine(
    groups: list[list[Sequence]], config: CloneConfig
) -> tuple[list[list[Sequence]], set[str]]:
    """Move annotated variants toward a closer group in their V/J block."""
    if len(groups) < 2 or not config.refine or not config.refinement_passes:
        return groups, set()

    # B-DIVE assesses one representative per V allele, CDR3 and J nucleotide call.
    variants: list[dict[tuple[str, str, str], list[Sequence]]] = []
    for group in groups:
        by_variant: dict[tuple[str, str, str], list[Sequence]] = defaultdict(list)
        for seq in group:
            by_variant[(seq.v_allele, seq.cdr3_aa, seq.j_nt)].append(seq)
        variants.append(by_variant)
    annotated = [key for group in variants for key in group if key[2]]
    if not annotated:
        return groups, set()
    max_cdr3 = max(len(key[1]) for key in annotated)
    max_j = max(len(key[2]) for key in annotated)

    @lru_cache(maxsize=65_536)
    def j_distance(a: str, b: str) -> float:
        return 100 * (1 - similarity(a, b, "starter")) / max_j

    def distance(a: tuple[str, str, str], b: tuple[str, str, str]) -> float:
        return (
            (a[0].split("*")[0] != b[0].split("*")[0])
            + levenshtein_distance(a[1], b[1]) / max_cdr3
            + j_distance(a[2], b[2]) / 3
        )

    moved: set[str] = set()
    for _ in range(config.refinement_passes):
        if len(variants) < 2:
            break
        eligible = [[key for key in group if key[2]] for group in variants]
        centers = {
            i: median([key[1] for key in group])
            for i, group in enumerate(eligible)
            if group
        }
        if len(centers) < 2:
            break
        transfers = []
        reserved = set()
        for target, center in centers.items():
            members = eligible[target]
            if len(members) < 2:
                continue
            neighbor = min(
                (index for index in centers if index != target),
                key=lambda index: (levenshtein_distance(center, centers[index]), index),
            )
            others = eligible[neighbor]
            for sequence in members:
                candidates = [key for key in others if (neighbor, key) not in reserved]
                if not candidates:
                    break
                nearest = min(candidates, key=lambda key: distance(sequence, key))
                if len(nearest[1]) != len(sequence[1]):
                    continue
                between = distance(sequence, nearest)
                within = sum(
                    distance(sequence, key) for key in members if key != sequence
                )
                if between * (len(members) - 1) < within:
                    transfers.append((neighbor, target, nearest))
                    reserved.add((neighbor, nearest))
                    break
        if not transfers:
            break
        for origin, target, key in transfers:
            records = variants[origin].pop(key)
            variants[target].setdefault(key, []).extend(records)
            moved.update(seq.id for seq in records)
        variants = [group for group in variants if group]
    return [
        [seq for records in group.values() for seq in records] for group in variants
    ], moved


def cluster_block(
    block: list[Sequence], config: CloneConfig
) -> tuple[list[list[Sequence]], list[list[Sequence]], set[str]]:
    initial = _precluster(block, config)
    groups, moved = _refine(initial, config)
    return initial, groups, moved
