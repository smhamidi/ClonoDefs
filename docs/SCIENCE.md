# Analysis methods

ClonoDefs processes annotated immunoglobulin rearrangements. V, D, and J are the reported variable, diversity, and joining segment calls. CDR3 is the third complementarity-determining region. Clone grouping uses V and J calls and CDR3 amino acids. The selected clonotype definition then groups rearrangements within each final clone.

## Analysis stages

1. Read and screen the input. Check row format, observation counts, nucleotide quality, exact-sequence abundance, productivity if requested, and the annotations needed for clone assignment. [Input checks](INPUTS.md#input-checks)
2. Infer initial clones within groups of matching V and J calls. When a partition column is set, process each sample or donor separately.
3. Refine clones if the consensus method and refinement are enabled. Record any rows that move.
4. Apply one of the five clonotype definitions within each final clone. A row that lacks the evidence required by its preset keeps its clone assignment.
5. Select representatives, generate sequence distance trees if enabled, and write the assignment tables and report. [Output guide](OUTPUTS.md)

## Clone grouping

The default starts with the first reported V and J calls. It uses the gene level, so two alleles of `IGHV3-23` share a V gene. The family level groups calls such as `IGHV3-23` and `IGHV3-30` under `IGHV3`. The allele level uses the full call, such as `IGHV3-23*01`. The same comparison level applies to V and J. Optional sample or donor partitions also define the boundaries for clone grouping and refinement.

### Consensus method

1. Within each V/J block, group distinct CDR3 amino acid strings by length and take them in order of first appearance, in batches of up to 250 by default.
2. Within a batch, compare each CDR3 to the current consensus of each group. Join the best-scoring group at or above the threshold or start a new group. The consensus is the most frequent amino acid at each position among the distinct strings in the group. Read weights do not enter this calculation. A similarity tie favors the last matching group in processing order.
3. Compare each batch group's first CDR3 to the first CDR3 of the groups from earlier batches. Merge into the best match that meets the same threshold and the length tolerance. The default threshold is 70% with the `length_aware` score. The default tolerance allows equal lengths, or a one-residue difference when every row in the V/J block calls `IGHJ6`.

Refinement then considers distinct variants defined by a V allele, CDR3 amino acid string, and J nucleotide alignment. For each clone with at least two annotated variants, it finds the neighboring clone with the closest median CDR3 string by edit distance. A same-length CDR3 variant can move from that neighbor if its distance to a member of the receiving clone is smaller than the member's mean distance to the other annotated variants in that clone. Each receiving clone accepts at most one variant per pass. Rows without a J nucleotide alignment stay in their initial groups. The process stops when no variants move or the configured limit is reached, which defaults to five passes.

The refinement distance is the sum of a V gene mismatch penalty (0 or 1), the CDR3 edit distance divided by the longest annotated CDR3 length in the block, and `100 × (1 − J similarity)` divided by three times the longest annotated J alignment length in the block. The J comparison uses the `length_aware` score.

### All-pairs method

Within each V/J block, `all_pairs` sorts the distinct CDR3 strings alphabetically and places each in the first group where it meets the cutoff with every member. If no group qualifies, the string starts its own group. The score determines which lengths can group together. Batch size, the two length tolerances, and refinement apply to the consensus method.

### Similarity scores

A score of `1.0` means identity. A configured cutoff includes scores equal to it.

| Score | Calculation |
| --- | --- |
| `length_aware` | Uses positional identity for equal lengths. For unequal lengths, compares the shorter string against both ends of the longer one and also computes `1 − 2 × edit distance ÷ combined length`. Each of these three scores is rounded to the nearest percentage point and the largest is used. |
| `hamming` | Fraction of positions with the same residue when lengths match. The score is zero for unequal lengths. |
| `levenshtein` | `1 − edit distance ÷ longer length`. Each insertion, deletion, and substitution costs one edit. |
| `alignment` | Fraction of matching residues in a global unit-cost edit alignment. The denominator includes gap columns. |

## Clonotype definitions

Each definition is applied separately inside every final clone. For example, exact CDR3 agreement across two clones produces a clonotype in each clone.

### L1 exact V(D)J nucleotides

Group by the exact contiguous V(D)J nucleotide sequence, including the junction. The comparison sequence must contain only A, C, G, and T. In `auto` mode, an IMGT row with a reported `sequence_alignment` uses that alignment with dots and dashes removed. Other rows use `sequence` sliced from `v_sequence_start` through `j_sequence_end`, using one-based inclusive coordinates. For general AIRR input, a true `rev_comp` flag reverse complements the query before slicing. ClonoDefs treats an IMGT query as already oriented. When IMGT reports insertions, the row needs a usable alignment because the coordinates refer to a corrected sequence.

`nucleotide_source` can require coordinates or the ungapped alignment explicitly. With the default `coverage = "exclude_incomplete"`, a row can qualify when `complete_vdj` is absent. An explicitly incomplete row keeps only its clone assignment. `require_confirmed` requires `complete_vdj` to be true.

### L2 alleles and exact CDR3 amino acids

Group by the exact V, D, and J allele calls and exact `cdr3_aa`. D2 and D3 calls contribute when present. The first call for each segment must include an allele designation and belong to the same immunoglobulin chain. By default multiple distinct candidate alleles make the row ineligible. The default also requires a D call. `d_allele = "when_applicable"` allows an IGK or IGL light-chain row without a D call.

The default requires `vj_in_frame` to be true. It also checks that `junction_aa` starts with C and ends with W or F, and that the sequence between those residues agrees with `cdr3_aa`. For example, `CARDRGW` has the CDR3 `ARDRG`. The frame and anchor checks are independently configurable. [AIRR junction and CDR3 field definitions](https://docs.airr-community.org/en/stable/datarep/rearrangements.html#junction-versus-cdr3)

### L3 exact CDR3 amino acids

Group by exact `cdr3_aa` and matching V and J families by default. Set `clonotype.l3.v_j_level` to `gene`, `allele`, or `cdr3_only` to change the V/J criterion within the clone.

### L4 similar CDR3 amino acids

Group CDR3s within the same V gene at the configured threshold. The default is 80% normalized Levenshtein similarity. Use `hamming` for equal-length positional identity or `alignment` for global alignment identity. With a score that supports unequal lengths, CDR3s of different lengths can qualify. For example, `ARDRG` and `ARDRAG` within the same clone and V gene have one edit over six positions, or about 83.3% Levenshtein similarity.

### L5 positional CDR3 identity

Group by the same V gene and CDR3 length, then compare the amino acids at corresponding positions. The default threshold is 80% Hamming similarity. The CDR3s in the L4 example form separate L5 groups because their lengths differ.

Both L4 and L5 use the all-pairs rule within their respective blocks. Every pair in a clonotype meets the cutoff. When several partitions satisfy the rule, alphabetical ordering and first compatible group determine the result. Abundance ranks the finished groups.

## Representatives

For L1, L3, L4, and L5, the summary representative is a row from the most abundant exact CDR3 amino acid variant in the clonotype. The same rule applies when L2 uses `representative = "abundance"`. Variant abundance sums the configured observation counts, with alphabetical sequence order breaking ties. Within the winning variant, the record with the highest count represents it, with the analysis sequence ID breaking ties. L2 defaults to the highest V identity, then the longest usable V(D)J sequence, highest count, and lowest analysis sequence ID.

Tree representatives use the same abundance rule with usable nucleotide sequences in place of CDR3 amino acids. They can differ from the representatives in the clonotype summary.

## Sequence distance trees

By default, up to five clones are selected by total observation count. Within each selected clone, the most abundant clonotype with a usable nucleotide representative sets the sequence region for comparison. Up to 30 clonotypes with that same region enter the tree, ranked by total observations in each clonotype. A representative uses a V(D)J interval where available, or the complete set of annotated framework and CDR nucleotide regions. The default requires an explicit `complete_vdj` annotation of true. A record explicitly marked incomplete is ineligible for tree selection.

The default root is a separate inferred germline node. Among the selected representatives that have a usable germline sequence, the source row is chosen by highest V, then J, then D identity, then nucleotide variant abundance and clonotype ID. The root sequence combines annotated germline segments with the observed junction contributions (`np1` through `np4`, as applicable). An ungapped `germline_alignment` is used when that assembly is unavailable. Other root options use the observed representative with the highest V identity or the most abundant selected clonotype's representative.

The default tree uses MUSCLE to align the sequences, computes Hamming distances across alignment columns, and builds a minimum spanning tree rooted at the selected reference. The built-in pairwise mode can use Levenshtein distance on ungapped nucleotides, with a separate alignment for each tree edge. When the metric is Levenshtein and MUSCLE is also selected, MUSCLE provides a multiple alignment file and the distances still use the ungapped inputs. Pairwise Hamming requires sequences of equal length. Read branch lengths as sequence distances between the tree inputs.

The report explains why a tree was skipped when nucleotide evidence, a germline reference, or the requested alignment is unavailable. Tree selection and skips leave the clone and clonotype assignments available. [Tree settings](CONFIGURATION.md#root-and-tree)
