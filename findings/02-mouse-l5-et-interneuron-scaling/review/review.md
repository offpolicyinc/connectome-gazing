# Do layer 5 output axons follow a distinct rule for synapse growth?

**Adversarial review of [Off Policy, Open Neuroscience Conjectures, conjecture 1](https://offpolicyinc.com/work/open-neuroscience-conjectures/#conjecture-1), 26 December 2026.** The reviewed heading begins “Cortex-projecting pyramidal axons may keep multi-contact synapses onto interneurons fixed in size”. The corresponding internal verification package is [Track 03, number 02](../README.md).

**Grade C as written.** The anatomical observation merits a paper. The claim of fixed size conflicts with the measurements. The proposed learning rule remains untested. I would publish the anatomical contrast as a result and present the learning mechanism as one of several explanations.

| Claim | Grade | Judgment |
|---|---|---|
| The association between contact count and individual contact size is stronger on excitatory targets than on inhibitory targets for pooled IT senders. | A− | The contrast reproduces in two brains, after adjusting for individual neurons and in an older public dataset. |
| All IT layers maintain constant contact size on interneurons. | F | The page’s own layer 5 data contradict exact invariance in each brain. |
| Layer 5 ET shows a larger association than layer 5 IT on interneurons. | B− | V1DD gives a clear difference. MICrONS gives a positive but imprecise overall difference that depends on the sample. |
| ET and IT obey opposite plasticity rules on the same individual interneurons. | D | The estimates depend on how targets are weighted. No observation tracks growth or measures induction of plasticity. |
| The precise projection-class comparison is original. | B− | I found no earlier publication explicitly testing the full comparison. Prior papers already report major ingredients, and earlier public data recover much of the effect. |

## What the numbers mean

Intratelencephalic (IT) pyramidal cells project within the telencephalon, which includes cortex and striatum. Extratelencephalic (ET) pyramidal cells send axons outside the telencephalon. The analysis concerns local cortical branches. E and I denote excitatory and inhibitory target neurons. The reconstructions use predicted classes.

One connection joins one sending neuron and one receiving neuron. A connection can contain one or several synaptic contacts. Electron microscopy provides a snapshot. An automated detector assigns a set of three-dimensional image elements, called voxels, to each synaptic cleft. The analysis measures the number of assigned voxels. The measurements do not directly report electrical current or change over time.

I averaged log₁₀ cleft size within each connection, subtracted the average for one-contact connections from the average for connections with at least two contacts, then raised ten to that difference. The resulting ratio R gives each connection equal weight. A ratio of 1.20 means that the geometric mean contact size is 20% higher in the multi-contact group. No particular contact was observed to grow by 20%.

### The broad anatomical finding survives

I rebuilt the estimates from cached individual contacts and connection tables and reproduced the following ratios from the [figure data](../../../post/data/finding01_mouse_it_et.json).

| Sample | IT → E | IT → I | Layer 5 IT → I | Layer 5 ET → I |
|---|---:|---:|---:|---:|
| MICrONS discovery | 1.387 | 1.060 | 1.294 | 1.557 |
| MICrONS held-out region | 1.411 | 1.023 | 1.131 | 1.233 |
| MICrONS combined | 1.400 | 1.042 | 1.184 | 1.372 |
| V1DD | 1.342 | 1.052 | 1.089 | 1.284 |

The pooled IT difference between target types remains large after fitting a separate baseline for every sender and receiver. The adjusted ratio of the E effect to the I effect is 1.247 in MICrONS and 1.306 in V1DD. Excluding the ambiguous layer 6 group leaves ratios of 1.246 and 1.312. These estimates are the strongest part of the work.

**“Every IT class stays flat” fails even under the page’s own statistical procedure.** The page gives layer 5 IT → I ratios of 1.184 with a 95% interval of 1.062–1.320 in MICrONS and 1.089 with an interval of 1.034–1.146 in V1DD. MICrONS layer 6 IT → I is 1.141. Even the pooled V1DD IT → I estimate has a reported interval of 1.032–1.073. The pooled ratios mostly reflect the numerous superficial-layer connections. A practical claim of near-invariance requires a biologically justified tolerance and a test that rules out departures beyond that tolerance.

### The direct test the headline needs

Figure 1c compares pooled IT from the MICrONS holdout with ET from the combined discovery and holdout sample. The figure also compares pooled IT across inhibitory targets with separate ET target classes in V1DD. The appropriate question is whether the multi-contact difference is larger for ET than for **layer 5 IT**, using identical target and sampling criteria. I tested the interaction directly. The numbers below divide R for ET by R for layer 5 IT. A ratio of one means no difference between sender classes.

| Analysis | MICrONS | V1DD |
|---|---:|---:|
| All inhibitory targets | 1.159 [0.959, 1.400] | 1.179 [1.070, 1.301] |
| Individual sender and receiver baselines | 1.145 [0.888, 1.477] | 1.205 [1.087, 1.336] |
| Exactly two contacts versus one | 1.042 [0.815, 1.331] | 1.198 [1.070, 1.341] |
| Basket-like targets | 1.361 [1.126, 1.645] | 1.261 [1.086, 1.465] |
| Martinotti-like targets | 1.317 [0.873, 1.987] | 1.081 [0.952, 1.229] |
| Shared basket-like or Martinotti-like targets, individual sender and receiver baselines | 1.394 [1.038, 1.874] | 1.199 [1.076, 1.336] |

The MICrONS held-out region alone gives 1.090 [0.854, 1.392]. The page’s small holdout probability for the IT target split answers a different question. The [frozen verifier](../verify.py) defines IT as the primary analysis. I found no corresponding frozen primary test of the ET versus layer 5 IT interaction. The discovery and holdout regions share 1,062 IT senders across target types and 37 ET senders in the inhibitory comparison. Holding out receiving neurons tests spatial generalization within one animal.

**The strongest narrower lead is basket-like targets.** The separate Martinotti-like comparisons remain uncertain. Calling the basket effect larger than the Martinotti effect would require another interaction test. The subclass analyses are exploratory.

### Does the difference occur on the same interneurons?

The MICrONS layer 5 comparison includes 97 inhibitory targets. Only 48 receive observed inputs from IT and ET. In V1DD the corresponding counts are 470 and 203. Only 13 and 39 targets, respectively, receive all four combinations of sender class and contact category.

For each of those fully comparable targets, I computed the ET and IT differences separately and gave each target equal weight. The ET advantage appeared in 6/13 MICrONS targets and 14/39 V1DD targets. The geometric averages of the direct contrasts were 0.952 and 0.905. The descriptive target-based intervals are wide and include one. Restricting MICrONS to basket-like and Martinotti-like targets changes the result to 1.244 in ten targets. Selecting targets with all four categories favours densely connected cells and can introduce bias. This check does not establish a reversal. The check shows why the page should distinguish a connection-weighted effect from what happens on a typical individual interneuron.

## The most consequential methodological problems

**Proofreading coverage changes the interpretation.** The [MICrONS builder](../../../data/build_connectome_playground.py) sets the axon flag from the cleaned field. The source metadata distinguish partial extension from full extension. Of the 14,132 IT pairs, 12,157 came from partially extended axons, 373 from the interareal category and 1,602 from fully extended axons. [Allen’s proofreading guide](https://allenswdb.github.io/anatomy/microns-em/proofreading.html) describes the consequences of missing branches. Even complete tracing inside the volume cannot observe branches outside the volume.

Among fully extended layer 5 axons, R is 1.242 for ET and 1.243 for IT. Their ratio is 0.999 [0.699, 1.426]. Only 12 ET and 40 IT axons contribute. The interval allows substantial differences. The main pooled IT target contrast stays at 1.344 in the fully extended subset. This specificity makes the proofreading check particularly informative.

**The labels need reconciliation.** The MICrONS broad inhibitory label coexists with a fine 5P-IT or 5P-ET label for 131 of 1,059 layer 5 connections to nominally inhibitory targets. The holdout alone includes 230 pooled IT connections assigned to seven broad inhibitory targets labelled 5P-ET. A conflict does not tell us which label is correct. Removing the conflicting layer 5 rows raises the ET-to-IT contrast to 1.271 [0.958, 1.685] after sender and receiver adjustment. The effect can move in either direction. The claim that all classification errors merely attenuate the contrast has no demonstrated basis.

The [V1DD mapping](../../../bridge/build_v1dd.py) assigns 5P to IT and includes 6P as a mixed corticothalamic/IT class. Proximal-targeting and distal-targeting cells become PV-like and SST-like categories. These are anatomical proxies. The original measurements did not directly identify the projection endpoint or sequence every reconstructed neuron. The phrase “official tables” leaves out the local mapping step.

**The samples use different selection rules.** MICrONS uses mean distance of at least 25 µm per connection, excludes soma and axon-initial-segment contacts and requires nearly all contacts on excitatory targets to be spine-labelled. V1DD Figure 1 numbers reproduce when individual contacts nearer than 25 µm are removed before counting. MICrONS uses the connection-table count, which exceeds the available positive-size contact count in 15 layer 5 inhibitory pairs. Of all 14,132 MICrONS IT pairs, 710 have at least one endpoint outside the V1 label. Figure 2 should identify the area and filters accurately.

**The proposed causal inference is underdetermined.** Two contacts on one axon can share the same source spikes while experiencing different release failures, local voltage, receptor composition and calcium signals. A pair with two contacts need not have experienced more correlated firing than a pair with one. The same snapshot can result from larger initial contacts, selective survival, stronger shared input, more opportunities for contact, or size-dependent detection. A useful null model would generate contact counts and sizes jointly, then apply the observed truncation and detection process. A spatial shuffle alone cannot distinguish these histories.

## Priority audit

### Earlier publications contain much of the evidence

**The closest ET precedent is [Bodor et al., Nature Neuroscience 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12321573/).** Figure 4e compares ET synapse sizes by target type, including interneurons. Extended Data Figure 9c plots total synapse size against count for inhibitory targets. The [released analysis](https://github.com/AllenInstitute/ET_connectivity) computes a sum per connection. Dividing each point by its count gives the arithmetic mean contact size. The original figure therefore contains information about the proposed effect. The original analysis does not compare average log contact size across count categories in ET versus IT.

I independently grouped the authors’ two released synapse tables by sending and receiving root identifiers and used the consensus target class. I retained all positive-size contacts in the released samples. For the 12 extensively reconstructed ET cells, the 906 one-contact and 447 multi-contact inhibitory connections give R = 1.163 [1.081, 1.251]. The arithmetic mean per connection is 12.6% higher. For the 39 column ET cells, 907 single and 463 multi-contact connections give R = 1.151 [1.036, 1.277]. These are overlapping selections from MICrONS. The difference from Off Policy’s 1.372 is sensitive to sampling and inclusion rules.

**The evidence overlaps at the level of individual synapses.** Matching MICrONS synapse IDs against the union of Bodor’s two released tables recovers 400/516 measured contacts from 196/264 ET-to-inhibitory connections. Matching sender nucleus IDs finds 39/53 ET senders. Of the 101 multi-contact pairs, 89 have the same sender and receiver nucleus IDs in the earlier tables. The 68 remaining pairs contain only 12 multi-contact connections and give R = 0.736 [0.381, 1.419]. The smaller subset is selected and imprecise. V1DD provides the main independent support for the ET observation. Reanalysis of shared data is legitimate, but readers should know how much evidence was already available.

**The closest superficial IT precedent is [Dorkenwald et al., eLife 2022](https://elifesciences.org/articles/76120).** Figure 2 includes inhibitory targets in the analysis of contact counts and sizes. The article reports one-contact fractions of 89.1% for pyramidal-to-pyramidal connections and 60.3% for pyramidal-to-inhibitory connections. Figure 3 shows that larger contacts become more prevalent with multiplicity in pyramidal pairs. The blanket statement that prior size studies excluded smooth targets is too broad.

I joined the [released layer 2/3 synapse and soma tables](https://doi.org/10.5281/zenodo.5579388) by root ID. The public resource lists 363 pyramidal and 34 inhibitory cell IDs. I used the pyramidal class as a superficial IT proxy and excluded contacts within 25 µm of the target soma using the supplied voxel coordinates and 4 × 4 × 40 nm spacing.

| Reanalysis of older tables | Pyramidal targets | Inhibitory targets | Ratio of effects |
|---|---:|---:|---:|
| All assigned contacts | 1.452 across 2,182 pairs | 1.122 across 545 pairs | 1.293 [1.119, 1.495] |
| At least 25 µm | 1.453 across 2,081 pairs | 1.079 across 483 pairs | 1.346 [1.142, 1.588] |

The published analysis used curated subsets including 362 pyramidal cells. My initial one-contact fractions are 90.4% and 60.6%. The public-table reanalysis is an approximate external check, not a recreation of every original exclusion. The older data reproduce the relative contrast and give little reason to claim zero change. I did not find a paper that had explicitly reported this exact reanalysis.

### What was known about the idea and the proposed experiments?

| Prior work | Implication for the conjecture |
|---|---|
| [Bloss et al., 2018](https://www.janelia.org/sites/default/files/Bloss_NN_2018.pdf) | Individual spines in compound hippocampal connections had larger heads and postsynaptic densities. Projection-dependent clustering already had a precedent in distinct afferent pathways. |
| [Motta et al., 2019, Fig. 7](https://brain.mpg.de/555724/science-aay3134.pdf) | Inferring possible plasticity signatures from correlated spine sizes on the same axon and dendrite is established. Similarity between two contacts and the mean difference between single and multiple contacts answer different questions. |
| [Buhl et al., 1997](https://pmc.ncbi.nlm.nih.gov/articles/PMC1159419/) and [Molnár et al., 2016](https://elifesciences.org/articles/18167) | Multiple pyramidal contacts onto interneurons and their physiological consequences were studied directly. Molnár found similar quantal sizes despite substantial species differences in release sites per contact. |
| [Morishima et al., 2017/2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5905586/) and [Campagnola et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9970277/) | Paired recordings distinguishing projection-defined layer 5 pyramids and inhibitory classes already exist. Morishima compared corticopontine and crossed corticostriatal inputs to fast-spiking and low-threshold-spiking cells. Campagnola separated ET and IT in mouse visual cortex. Their questions concerned circuitry and synaptic dynamics. |
| [Melander et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8631347/) | Longitudinal imaging already showed different dynamics and greater stability of excitatory synapses on PV interneurons than on pyramidal cells. PV synapses also changed. The general stability idea predates Off Policy. |
| [Rutherford et al., 1998](https://doi.org/10.1016/S0896-6273(00)80563-2) and [target-specific presynaptic NMDA receptor study, 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3657167/) | Opposing regulation of quantal amplitudes by target class and target-dependent control of release already have experimental precedents. Neither study tests the proposed count-by-projection interaction. |
| [Lu et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17804631/), [Sarihi et al., 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC6671411/) and [adult visual cortex SST study, 2023](https://www.nature.com/articles/s41467-023-42968-y) | Lu found timing-dependent strengthening or weakening onto low-threshold-spiking interneurons and weakening onto fast-spiking cells under their protocol. Sarihi induced potentiation on fast-spiking cells with a different protocol. SST inputs also have heterogeneous plasticity. Physiology alone does not establish constant dimensions. |
| [Alle et al., 2001](https://doi.org/10.1073/pnas.251610898), [Lamsa et al., 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC3369266/) and [Kullmann and Lamsa, 2007](https://doi.org/10.1038/nrn2207) | Page references 11, 12 and 14 concern hippocampal circuitry. Reference 14 is a review. These sources cannot establish a general structural rule for projection-defined visual cortical axons. |
| [Visual cortex ultrastructure, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8023854/) | Some SST cells have substantial spines. The authors studied contacts on individual spines and boutons, a different unit from a whole neuron pair. |
| [Wagner-Carena et al., 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13722110/) and [2026 cortical microcircuit preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13131569/) | The V1DD paper uses contact counts and anatomical connectivity in a functional assembly analysis. The preprint studies cell-specific cortical pathways. I did not find the full Off Policy interaction in either source. |

### Figure 1 confuses two physical quantities

Quantal amplitude is the electrical response to a single released vesicle, often measured in picoamperes under voltage clamp. A cleft voxel count measures segmented anatomy. Multiplying the number of anatomical contacts by a release probability and a voxel count cannot yield a current. A simple model for mean current sums the product of release probability and quantal current over functional release sites. One anatomical synapse can contain several sites.

[Holler et al., Nature 2021](https://doi.org/10.1038/s41586-020-03134-2) compared connected pyramidal cells in somatosensory cortex and reported at least 2.7 release sites per synapse on average. The [public author manuscript](https://doi.org/10.1101/2019.12.13.875971) reports no statistically significant correlation between estimated quantal size and individual postsynaptic density area. The manuscript’s numerical estimates differ from the journal abstract. I use the journal estimate for site count. Neither version establishes that a detector’s cleft volume equals quantal amplitude, nor does the cited experiment demonstrate induced structural potentiation in these classes.

### The two follow-ups

**Projection-specific pairing.** I found no exact earlier test combining identified layer 5 IT and ET inputs, the same inhibitory target, controlled pairing and a structural measurement of individual contacts. The recording design has clear precedents. The distinguishing test would track identified contacts before and after pairing, with unpaired controls and a prespecified difference in change. Expansion microscopy gives a terminal measurement. Structural measurements taken only after pairing need randomized controls and cannot by themselves track the same contact over time.

**Triple recordings with strontium.** A useful question is whether one presynaptic IT cell produces different changes in unitary responses on two target classes. Target-specific transmission and quantal regulation are established. I found no exact prior test of the proposed combination. Asynchronous events in strontium estimate a distribution of responses. Without site identity, the events cannot assign a change to one anatomical contact. Neither a positive nor a negative electrical result uniquely determines structural growth.

## What to publish

**Proposed headline** — In mouse visual cortex, the association between contact count and synapse size depends on the sending and receiving cell types.

**Proposed result** — Across two mouse reconstructions, multi-contact connections from putative IT neurons had substantially larger individual clefts on excitatory targets and modestly larger clefts on inhibitory targets. Among layer 5 axons, the association on basket-like interneurons was stronger for putative ET than IT senders. The measurements leave open whether plasticity, selective retention or differences in contact formation produced the pattern.

Before making the ET effect the primary discovery, lock a matched layer 5 comparison in another animal. Prespecify target labels, degree of tracing, distance filters, handling of missing synapses and a primary interaction test. Report the exact-two-contact comparison, weights per receiver and sensitivity to ambiguous labels. A longitudinal measurement is needed to call the effect growth.

### Citation corrections on the reviewed page

- Reference 3 linked to NEURD. The correct [Elabbady paper](https://doi.org/10.1038/s41586-024-07765-7) supplies the cell classification context.
- Reference 5 linked to a different article. The [Bodor paper](https://doi.org/10.1038/s41593-025-02004-2) is the closest precedent.
- Reference 7 linked to an [Allen software repository](https://github.com/AllenInstitute/allen_v1dd) under a different title. Cite the [Cell Reports article](https://doi.org/10.1016/j.celrep.2026.117900) and [V1DD documentation](https://allenswdb.github.io/anatomy/microns-em/em-v1dd-tables.html) separately.
- The local file named holler_2021_nat.xml in the critic cache contains a ChipCytometry paper. I checked the actual Holler record and author manuscript separately.

## Audit scope and data

The [search terms](queries.csv) cover contact multiplicity, cleft and postsynaptic density size, cortical projection classes, interneuron plasticity, quantal responses and papers citing key predecessors. The [Europe PMC ledger](search.csv) contains 2,003 records grouped by DOI or fallback record ID, including separate preprints and journal versions. The full-text column flags 668 retrieved article bodies. I used automated searches of titles, abstracts and passages, targeted web searches, and close reading of the nearest results, figures, methods and source tables. I did not read every record or supplement end to end. No search establishes priority with certainty.

I obtained institutional copies of Bloss, Motta and the Holler preprint. I could not verify the final Holler full text through the available route. My checks of Lu, Sarihi, Buhl and several older physiology papers were limited to indexed material, abstracts or accessible excerpts. Failed machine-readable downloads can reflect repository coverage or access restrictions. I found no access barrier to the key Bodor and Dorkenwald data. I did not inspect raw electron micrographs, retrace individual axons, reproduce the spatial permutation procedure or certify the historical blinding process.

The estimates use cached MICrONS and V1DD data, the [figure generator](../../../post/build_open_neuroscience_conjectures.py), the [Bodor tables](https://github.com/AllenInstitute/ET_connectivity), and Zenodo’s pni_synapses_v185.csv and pyramidal and inhibitory soma lists from the resource statistics archive. The direct comparison fits mean log size to multiplicity, sender class and their interaction. Fixed effects remove separate baseline means for neuron identities by iterative demeaning. The reported approximate 95% intervals cluster residual contributions by sender and receiver, subtract the duplicated connection component and use a t multiplier based on the smaller cluster count minus one. The matched-target intervals instead summarize variation across individual target contrasts and ignore shared senders. All intervals describe uncertainty within samples. Two animals cannot establish population-level precision. Extra tests were exploratory and uncorrected for multiple comparisons.

- [Primary comparisons and Bodor reanalysis](contrasts.csv) report connection counts, unique senders and receivers, estimates and intervals. The fields lower and upper give the interval endpoints. FE denotes individual baseline adjustments.
- [Sensitivity checks and older layer 2/3 reanalysis](sensitivity.csv) include the projection-class subsets and Zenodo samples. In the Zenodo rows the number is the minimum distance in µm. The suffixes 0.0 and 1.0 on BC/MC denote layer 5 IT and ET respectively.
- [Proofreading strata](proofreading.csv), [shared receivers](shared.csv) and [equal-weight receiver comparisons](matched.csv) separate connection-weighted and target-weighted tests. The column positive counts receivers with a larger ET effect.
