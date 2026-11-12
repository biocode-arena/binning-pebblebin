# Design card: pebblebin (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.118 | 0.100 |
| VAMB | 0.273 | 0.300 |
| SemiBin2 | 0.111 | 0.100 |
| QuickBin | 0.044 | 0.100 |
| CONCOCT | 0.444 | 0.400 |

CONCOCT explains the largest share of this tool's components alone (0.400).

## Outside the library

RUS is 0.500: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.417; counting it as unexplained gives 0.583.

The reference tools score 0.429 to 0.714 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.500, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| noise_model | `noise_model/composition_uncertainty/length_dependent_variance/fixed_constants` | textbook | Multinomial sampling variance of k-mer frequencies falls with sequence length (standard statistics). | binner.py:174-175; binner.py:38-39; binner.py:171-171 |
| noise_model | `noise_model/depth_uncertainty/sampling_error_of_mean/unlisted` | textbook | Standard error of a mean and the delta method (standard statistics). | binner.py:181-181; binner.py:190-191; binner.py:52-52; binner.py:38-39 |
| distance | `distance/noise_normalised_statistic/variance_weighted_sum/additive_chi_square` | textbook | Chi-square type distance, squared differences divided by their variances (standard statistics). | binner.py:251-252; binner.py:199-201; binner.py:217-217; binner.py:321-326; binner.py:300-300 |
| refinement | `refinement/merge/statistical_merge_test/threshold_tests` | textbook | Model selection by the Bayesian information criterion (Schwarz 1978). | binner.py:381-395; binner.py:412-416; binner.py:353-353; binner.py:398-421; binner.py:355-361 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| clustering_core | The code visits seeds in descending contig-length order, initializes a length-weighted centroid and diagonal variance from free seed neighbours, iteratively updates membership and centroid within a fixed seed-centred candidate pool while holding variance fixed, and reserves accepted members before processing the next seed. | No family/method fits literally. The centroid_clustering family is appropriate, but leader_clustering requires each item to join the best existing centre or start a new one; this procedure instead constructs each bin independently around a seed, and its within-bin updates do not reassign items among existing centres. It neither chooses density medoids nor performs Lloyd k-means with a given cluster count. Neighbour-based initialization and ellipsoidal membership updates do not implement DBSCAN density reachability, HDBSCAN, or a fitted mixture. |

Slots in which the mapping found no component: auxiliary_evidence, graph_construction, clustering_core.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v1, 154 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v1.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
