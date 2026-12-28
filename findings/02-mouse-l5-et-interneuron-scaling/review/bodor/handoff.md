# Which criticisms of Off Policy conjecture 1 survive?

**Decision for the author.** Keep the finding that contact count and individual contact size are associated differently across cell classes. Keep the layer 5 comparison as an exploratory result. Drop the claim that earlier studies excluded interneurons from size measurements. Drop the claim of two demonstrated growth rules. I overstated the priority objection in the [first review](../review.md).

I checked the [Off Policy draft](../../../../post/build_open_neuroscience_conjectures.py) at repository revision e53d804 and [Bodor et al., Nature Neuroscience 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12321573/). This memo supersedes the earlier interpretation wherever the two reviews differ.

## Verdict on each earlier criticism

| Question or concern | Verdict after checking | Consequence |
|---|---|---|
| How much of the ET finding did Bodor publish? | **The measurement has precedent.** Figure 9c gives summed size by contact count. The same data allow a per-contact reanalysis. | Credit the published measurement. I found no explicit report of the Off Policy geometric contrast or its comparison with IT in that paper. |
| How much of the MICrONS ET sample overlaps Bodor? | **Narrow.** The Figure 9 source table contains 203/516 contacts. Two separate Bodor tables together contain 400/516. | Panel c overlaps 202 measured contacts (39%). The two-table union overlaps 78%. Neither fraction measures how much of the conclusion was known. |
| Does overlap explain the ET finding? | **No evidence that overlap explains the result.** Removing Figure 9 connections leaves a positive ET association. Removing both tables leaves too few multi-contact pairs for a precise estimate. | Keep the distinction between reuse of MICrONS and independent evidence from V1DD. |
| The draft overstates IT invariance. | **Criticism stands.** Layer 5 IT estimates exceed one in both datasets. The pooled IT difference is much smaller than the excitatory-target effect. | Describe the degree of association. Define a biological tolerance before claiming equivalence to one. |
| Does incomplete MICrONS tracing undermine the ET comparison? | **Narrow.** The end-to-end description is wrong. The fully extended subset is too imprecise to refute an ET advantage. | Report coverage and the subset estimate. Do not attribute the full result to incomplete tracing without evidence. |
| The cell labels conflict. | **Strengthened.** Two exact reconstruction IDs are ET senders for Bodor and inhibitory recipients for Off Policy. | Resolve class provenance. Removing the two targets alone barely changes the result. |
| Does the comparison hold within individual interneurons? | **Narrow.** A positive connection-weighted contrast survives on shared receivers. An equal-receiver analysis of the much smaller complete subset does not show consistent ET dominance. | Say which comparison was made. Neither test follows one synapse over time. |
| The MICrONS holdout confirms the headline ET comparison. | **Criticism stands.** The frozen primary comparison tests IT across target types. The direct layer 5 ET-versus-IT ratio in the holdout is 1.090. | Attribute the frozen result to the IT target contrast. Treat the ET comparison separately. |
| Basket-like targets provide especially strong replication. | **Downgrade my earlier confidence.** The point estimates agree, but uncertainty depends on how repeated neurons are handled. | Keep the basket result as a lead. The data do not establish a difference between basket and Martinotti effects. |
| Static anatomy reveals potentiation and cleft size measures quantal current. | **Criticism stands.** Neither measurement follows a change in time or measures the electrical response to one vesicle. | Remove the physical identity in Figure 1 and treat plasticity as a candidate explanation. |
| Has the proposed experiment already been reported? | **No basis for that strong claim.** Projection-specific recordings and target-dependent plasticity have precedents, but I did not identify the exact combined structural experiment. | The experimental prediction remains worth testing. |

## What Bodor actually measured

One connection joins a sending neuron to one receiving neuron. A connection can contain several contacts. Each contact has a segmented cleft size in voxels, the three-dimensional picture elements in electron microscopy. Layer 5 extratelencephalic (ET) neurons project outside the telencephalon. Intratelencephalic (IT) neurons project within the telencephalon.

[Extended Data Figure 9](https://www.nature.com/articles/s41593-025-02004-2/figures/16) has four panels. Panels a and b count connections at each contact count. Panels c and d show summed cleft size for each connection and its mean at each count. Panels a and c use inhibitory targets. Panels b and d use excitatory targets. All senders are ET. Panel d cannot serve as the IT control because panel d changes the receiver.

I checked the published image, the [Figure 9 notebook](https://github.com/AllenInstitute/ET_connectivity/blob/f3c36486ac9596cdb71b62aef3845a2028e734d8/ET_Manuscript_Extended_Figure_9_revision.ipynb) and the [12-axon table](https://github.com/AllenInstitute/ET_connectivity/blob/f3c36486ac9596cdb71b62aef3845a2028e734d8/ET_extended_synapse_table_revision.feather). The notebook groups contacts by sender and receiver identifiers, sums size within each pair and averages the sums at each count.

| Contacts per inhibitory connection | Connections | Mean sum in voxels | Mean per contact in voxels | Difference from one-contact mean |
|---:|---:|---:|---:|---:|
| 1 | 906 | 8,644 | 8,644 | baseline |
| 2 | 219 | 18,426 | 9,213 | +6.6% |
| 3 | 103 | 30,960 | 10,320 | +19.4% |
| 4 | 47 | 41,911 | 10,478 | +21.2% |
| 5 | 21 | 42,851 | 8,570 | −0.9% |

Dividing the plotted mean sum by the contact count recovers the arithmetic mean at that count. A linear rise in total size through the origin would be compatible with constant individual size. The relevant evidence is the departure from proportionality. The arithmetic means do not increase monotonically.

Off Policy averages log size within each connection, gives connections equal weight and exponentiates the difference between multi-contact and single-contact means. Call the resulting ratio R. A sum of 20 could come from contacts of 10 and 10 or 1 and 19. Those two pairs have identical plotted sums but geometric means of 10 and 4.36. **The published dots alone cannot reconstruct R.** The contact table can.

My reanalysis gives R = 1.163 on inhibitory targets and 1.337 on excitatory targets. Inhibitory contacts give 1.126 using arithmetic means and 1.103 using geometric means restricted to exactly two versus one. Ten of twelve senders show a positive within-axon contrast. Giving each sender equal weight gives 1.141. The released Figure 9 rows average 1.82 contacts per inhibitory connection. Restricting to one identified soma as in the [Figure 3 notebook](https://github.com/AllenInstitute/ET_connectivity/blob/f3c36486ac9596cdb71b62aef3845a2028e734d8/ET_manuscript_Figure_3.ipynb) yields 1.89, consistent with the paper’s rounded 1.9, and R = 1.186. These ratios are new calculations on public data.

## How much evidence is shared?

I matched unique synapse IDs and checked equality of cleft sizes on every match. Off Policy has 516 measured ET contacts in 264 inhibitory-target connections. A shared connection below means at least one matching contact. A completely matched connection has a matching contact for every contact counted by Off Policy.

| Bodor source | Matched contacts | Also labelled inhibitory by Bodor | Shared connections | Completely matched | Multi-contact connections among shared |
|---|---:|---:|---:|---:|---:|
| Figure 9 extended | 203 | 202 | 83 | 80 | 39 |
| Separate [column table](https://github.com/AllenInstitute/ET_connectivity/blob/f3c36486ac9596cdb71b62aef3845a2028e734d8/ET_Column_synapse_table_revision.feather) | 261 | 260 | 137 | 101 | 67 |
| Union after deduplication | 400 | 398 | 196 | 166 | 89 |

The distinction between 203 and 202 matters. The 203 matches are in the source table. Panel c selects the 202 inhibitory matches. A shared contact need not occur in a connection with the same total count in each reconstruction.

After removing all 83 connections overlapping the Figure 9 table, the remaining 119 single and 62 multi-contact ET pairs give R = 1.406. The direct ET-to-IT ratio is 1.188 with a crossed bootstrap interval of 0.745–1.877. After dropping the two-table union, only 56 single and 12 multi-contact ET pairs remain. Their R is 0.736 with an interval of 0.204–1.946. This is a selected, sparse remainder. Excluding all published senders is a different test and leaves only six multi-contact ET pairs. None of these exclusions creates an independent animal.

## A new control for the biological interpretation

The draft proposes that ET neurons specifically amplify the recruitment of inhibition. A more general explanation is that ET senders show stronger size scaling on every kind of target. Compare ET with layer 5 IT on each target class, then divide the inhibitory comparison by the excitatory comparison. A value above one would support a larger ET advantage on inhibitory targets.

| Sample | IT → excitatory R | ET → excitatory R | IT → inhibitory R | ET → inhibitory R | Relative specificity |
|---|---:|---:|---:|---:|---:|
| MICrONS | 1.350 | 1.520 | 1.184 | 1.372 | 1.029 |
| V1DD | 1.264 | 1.615 | 1.089 | 1.284 | 0.923 |
| V1DD, two versus one | 1.266 | 1.432 | 1.067 | 1.278 | 1.059 |

In V1DD, the ET advantage is 1.179 on inhibitory targets and 1.277 on excitatory targets. The specificity ratio of 0.923 has a two-way cluster interval of 0.732–1.165 and a crossed bootstrap interval of 0.623–1.468. Exactly two versus one changes the direction and still leaves substantial uncertainty. MICrONS contributes only three multi-contact ET-to-excitatory connections. Its specificity estimate is too unstable for a biological conclusion.

The direct ET advantage on interneurons and a preferential effect on interneurons are different claims. The direct association survives. The current measurements do not establish selectivity for inhibition. A prespecified test in a new animal should include the excitatory reference group.

## Other checks that affect the wording

**Identity.** The [public MICrONS v1412 table](https://storage.googleapis.com/mat_dbs/public/minnie65_phase3_v1/v1412/aibs_cell_info_merged.csv.gz) gives nuclei 495010 and 526436 the broad Baylor classification inhibitory, the Allen fine classification 5P-ET and morphology L5ET. Their reconstruction IDs 864691136578820884 and 864691135273655569 match Bodor’s ET table exactly. The current filter uses these cells as inhibitory receivers in nine layer 5 connections. Removing those receivers changes the comparison from 1.159 to 1.162. Requiring agreement between the broad and fine inhibitory labels removes 131 connections and gives 1.309. Restoring the two ET senders under the latter filter adds 18 connections and gives 1.290. This sensitivity analysis does not resolve every disputed identity.

**Proofreading and count definitions.** Among fully extended layer 5 axons the geometric estimates are 1.243 for IT and 1.242 for ET. Arithmetic estimates are 1.011 and 1.154. The apparent equality is estimator-dependent. Defining multiplicity by the number of measured contacts moves the overall MICrONS ET-to-IT comparison from 1.159 to 1.108. Applying the V1DD minimum distance of 25 micrometres per measured contact within the selected MICrONS sample gives 1.121. No check can recover untraced branches.

**Matching.** Restricting to receivers with any input from each sender class gives 1.218 and 1.190 in MICrONS and V1DD. Requiring all four categories on each receiver and weighting those receivers equally gives 0.952 across 13 cells and 0.905 across 39. The latter restriction selects unusually densely sampled cells. The two analyses estimate different things.

**Uncertainty.** The earlier two-way cluster calculation gave V1DD 1.179 [1.070, 1.301] for ET versus IT on interneurons. Resampling senders and receivers independently gives 1.179 [0.985, 1.420]. The corresponding basket-like intervals widen from [1.126, 1.645] to [0.794, 2.189] in MICrONS and from [1.086, 1.465] to [0.988, 1.654] in V1DD. Crossed resampling can be conservative in sparse tables. These results justify less confidence in a sharp class boundary. Neither uncertainty method can estimate population replication from two mice.

**Mechanism.** [Holler et al.](https://doi.org/10.1038/s41586-020-03134-2) found multiple release sites per anatomical synapse. A cleft voxel count cannot stand in for a single vesicle’s current in a physical equation. [Melander et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8631347/) already tracked different synaptic dynamics on pyramidal and PV cells. [Lu et al.](https://pubmed.ncbi.nlm.nih.gov/17804631/) showed target-dependent functional plasticity. None establishes the proposed structural rule. Sharing a presynaptic spike train within a pair does not make pairs with one versus several contacts equivalent in prior activity, formation or survival.

## Suggested replacement

> In two mouse cortical reconstructions, individual excitatory contacts were larger on average in multi-contact connections. The association was stronger on excitatory than inhibitory targets for pooled IT senders. Among layer 5 inputs to interneurons, the estimated association was larger for ET than IT senders. The data leave open whether the sender difference is specific to inhibitory targets and whether activity-dependent growth produced the pattern.

## Evidence and reproduction

[Reproduction instructions and executable analysis](reproduction.md) include the pinned Bodor release, input digests, sample filters and statistical definitions. I ran the analysis twice and compared the output tables byte for byte. The raw imaging volumes and original tracing decisions were not rechecked. All additional tests are exploratory. This follow-up covers the prior criticisms and does not claim exhaustive new literature coverage.

- The [inhibitory](inhibitory.csv) and [excitatory](excitatory.csv) tables give the Figure 9 means and counts. The [12-axon](Figure9_senders.csv) and [39-axon](Column_senders.csv) tables give the within-sender estimates.
- The [contact ledger](overlap.csv) gives all 516 IDs and matched-source flags. The [identity table](identity.csv) cross-checks the 12 Bodor senders.
- The [estimates](estimates.csv) and [specificity test](specificity.csv) include counts and intervals. The [MICrONS](MICrONS_matched.csv) and [V1DD](V1DD_matched.csv) receiver tables give each fully comparable cell’s ratio.
