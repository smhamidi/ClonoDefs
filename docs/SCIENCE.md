# Scientific rules

## The B-DIVE baseline

ClonoDefs uses the behavior of the starter's executable as the default for input filtering and clone grouping. The executable excludes alignments containing N, keeps nucleotide sequences seen more than three times, and starts with identical V and J **genes**. The onboarding email describes V/J **families**. Both levels are configurable in `[clone]`. Use `input.partition_column` to keep separate donors or repertoires from sharing clone assignments and abundance counts.

The starter's first reported V and J calls are used by default. All candidates remain available in the raw exports and on clone-assigned rows in the assignment table. Cross-gene ambiguity, productivity, and a CDR3 restricted to the 20 standard amino acids are optional input filters. By default the starter's N and abundance checks and necessary annotation checks are applied. If a J nucleotide alignment column exists, a blank value stops a row at clone eligibility by default. An AIRR table without that column can still use the inputs needed for initial clones.

The default clone algorithm uses consensus-based grouping of unique CDR3 amino acid sequences in each V/J group. Equal lengths use positional identity. IGHJ6 allows a one-residue difference by default. The starter's unequal-length score takes the best of the two end-aligned positional comparisons and an edit similarity normalized by mean length. The per-record length is used for every comparison. The nearest-cluster refinement evaluates distinct V-allele, CDR3 and J nucleotide variants and can move a variant when it is closer to a member of the receiving group than that member's average distance to its current group. It remains within the configured V/J partition. The reference implementation's use of the first record's CDR3 length for other records and premature termination of the refinement loop were corrected. This can change memberships and IDs compared with the executable starter.

Set `clone.algorithm = "all_pairs"` to group all CDR3s lexically with a pairwise threshold within each V/J block. In this mode the distance metric and threshold determine allowed comparisons. The consensus length-tolerance and refinement settings apply to `bdive`.

## Clonotypes

Every definition is applied inside the final clone. A row that qualifies for clone assignment and fails a preset's evidence checks keeps its clone ID and original data.

- **L1** compares the full contiguous rearranged V(D)J nucleotides, including the junction. In auto mode it uses the ungapped IMGT `sequence_alignment` when available. IMGT may correct insertions before assigning coordinates. General AIRR coordinate mode slices the oriented query using one-based inclusive positions and reverse complements the query when indicated. Unusable coordinates, unresolved nucleotides, and records annotated as incomplete are excluded from L1. `coverage = "require_confirmed"` also requires a true `complete_vdj` annotation. [IMGT AIRR field descriptions](https://imgt.org/IMGT_vquest/vquest_airr) · [AIRR Rearrangement schema](https://docs.airr-community.org/en/stable/datarep/rearrangements.html)
- **L2** uses the attachment's unambiguous V/D/J allele rule and compares the exact CDR3 after validating the in-frame junction and its flanking C and W or F. The CDR3 between the anchors must agree with the separate annotation. D2 and D3 calls contribute when provided. The default requires a D allele. `d_allele = "when_applicable"` permits V-J light-chain records without a D call. The default representative has the highest V identity, with length, count and analysis ID breaking ties. HighV-QUEST's statistical workflow has its own ambiguous-call assignment rules. [HighV-QUEST statistical analysis](https://www.imgt.org/HighV-QUEST/doc.action)
- **L3** compares exact CDR3 AA within the final clone and the configured V/J level, which defaults to family as in the email. The starter's gene-based clone grouping already provides that family agreement in the default workflow.
- **L4** compares CDR3 AA among members with the same V gene. The default is 80% normalized Levenshtein similarity. Hamming compares equal lengths. The global alignment option uses a unit-cost edit alignment and divides the matching residues by the number of aligned columns, including gap columns.
- **L5** compares positional CDR3 AA identity among members with the same V gene and length. The default is 80%. [EuroClonality definitions](https://pmc.ncbi.nlm.nih.gov/articles/PMC10400411/)

In L4 and L5, every pair in a group passes the cutoff. Similarity can be nontransitive, so multiple partitions can satisfy that rule. The implementation sorts distinct CDR3 strings and puts each into the first compatible group. Read abundance ranks the finished groups and does not choose which similarity group a CDR3 joins.

## Representatives and trees

The general representative for L1, L3, L4 and L5 comes from the most abundant exact CDR3 variant. Tree representatives come from the most abundant usable nucleotide variant. The representative for a summary can differ from the one used in a tree.

The starter root ranks tree references by V, J, and D identity, then nucleotide variant abundance. Its sequence uses the annotated V(D)J germline segments and the observed junction contributions. A complete ungapped germline alignment is a fallback. The other root methods select an observed representative. The default tree requires confirmed full V(D)J coverage and records coverage-based exclusions separately. Representatives from different sequence regions are kept out of the same tree.

The default runs MUSCLE and builds a minimum spanning tree from Hamming distances on aligned nucleotide positions. The pairwise Levenshtein option counts nucleotide substitutions, insertions and deletions. A pairwise Hamming tree requires equal lengths. Branch lengths are distances between tree inputs. They should be interpreted as sequence distances. [ViCLoD methods](https://academic.oup.com/nargab/article/5/2/lqad064/7209335)
