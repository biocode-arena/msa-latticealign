# Design card: latticealign (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.667 | 0.667 |
| famsa | 0.428 | 0.533 |
| mafft | 0.574 | 0.833 |
| clustalo | 0.541 | 0.733 |
| kalign | 0.559 | 0.633 |

mafft explains the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.479.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| pairwise_distance | Guide similarity is the total retained pairwise match-marginal mass divided by the shorter sequence length, after any conditional posterior blend and row pruning but before consistency. | No family/method fits literally: pairwise_alignment_score requires the score or expected accuracy of a full pairwise alignment, whereas this calculation sums support over all retained matrix entries without choosing an alignment path. It also uses substitution-weight partition marginals rather than the pair-HMM expected accuracy specified by that variant, and it is not identity between rows of an existing alignment. |
| pairwise_distance | For very large sequence pairs, synthetic constant-valued relative-position entries replace inferred marginals and their normalized total supplies the guide similarity. | No family/method fits a guide similarity derived from synthetic relative-position matches; it does not use word matching, approximate sequence matching, a scored alignment or seed-distance embedding. This is an automatic default-path replacement mechanism, not just an excluded numerical cutoff. |
| sequence_weighting | Each sequence receives the reciprocal of its count of high-posterior-identity neighbors including itself, followed by normalization, and these weights enter profile scores and consistency. | No family/method fits identity-neighborhood redundancy weighting: the weights use neither guide-tree branches nor counts and frequencies of distinct residues in columns of an existing alignment. The presence of posterior-weighted identities does not make them position_based_weights. |
| residue_scoring | The large-sequence-pair fallback assigns constant support to selected relative-position residue pairs, and those entries contribute to profile-column scores. | No family/method fits synthetic positional support: these values are not inferred probabilities, substitution-frequency scores, learned similarities or consistency-derived evidence. The same fallback also appears in pairwise_distance because it separately supplies guide similarities and alignment scores, as permitted by scope rule 5. |
| alignment_algorithm | For very large profile grids, relative-position comparisons consume one or both profiles' columns and pad the opposing rows with gaps without optimizing an alignment score. | No family/method fits a direct positional merge with no optimization; it is neither full or restricted dynamic programming nor dynamic time warping or probabilistic decoding. The condition selects another algorithm on the default path, rather than merely changing storage. |
| iterative_refinement | The completed alignment is split by nonroot guide memberships, within-side all-gap columns are removed, and each nonempty two-profile realignment replaces the current alignment unconditionally. | The nearest method is bipartition_realignment with tree_edge_cut, but its literal definition requires retention if the score improves; the extraction explicitly reports unconditional replacement without comparing scores. No listed method captures this acceptance rule, and unlisted cannot repair a mismatch in the method definition. Shuffling the order does not make the groups random cuts, and singleton hierarchy nodes are not a separate refinement method. |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 219 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
