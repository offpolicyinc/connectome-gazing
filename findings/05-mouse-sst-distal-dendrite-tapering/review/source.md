# Original website text for conjecture 2

Extracted from the local page on 26 December 2026. The following quotations preserve the text under review, including the original reference numbers. The extraction omits the plots.

> Conjecture 2 · Dendritic Integration & Inhibitory Plasticity

> Thin cortical dendrites may shrink excitatory synapses toward their sealed tips while keeping Sst Martinotti inhibitory synapses full-sized

> Significance if true

> Along a neuron’s thick main trunk, distant excitatory synapses would fade before reaching the cell body unless distal contacts grew stronger (“synaptic democracy”)23, though neocortical recordings found no such upward scaling24. Thin lower and side dendrites face the opposite electrical problem: near a branch’s sealed tip, incoming current has nowhere to leak away, so hippocampal thin branches shrink distal excitatory synapses to keep lone inputs from saturating local voltage and force neighboring spines to fire together to ignite a local voltage-gated NMDA glutamate-receptor spike25. In parallel, slice recordings showed that dendritic NMDA calcium entry drives inhibitory long-term potentiation (iLTP) selectively at dendrite-targeting somatostatin (Sst Martinotti) synapses while leaving cell-body-targeting parvalbumin (Pvalb Basket) synapses unchanged26–28. Reconstructing complete 3D pyramidal trees across two mouse V1 connectomes tests how those rules act together across every branch compartment and inhibitory class in vivo. Thin local branches shrink excitatory, Pvalb, and slow-acting Lamp5 (Neurogliaform) inhibitory synapses toward their sealed tips, yet selectively spare both Layer-1 feedback tufts and Sst Martinotti synapses — raising each distal Martinotti synapse’s size relative to neighboring excitatory spines by roughly a third right where high tip resistance makes dendritic spikes easiest to ignite.

> Summary

> In 3D electron microscopy (EM), each synapse’s strength is tracked by its synaptic cleft volume — the receptor-lined contact zone between axon and dendrite12 — along human-proofread dendritic trees traced end-to-end from the cell body to every sealed branch tip. Prior neocortical recordings showed that pyramidal dendrites do not enlarge distal excitatory synapses24, and small-sample EM noted that Pvalb Basket synapses shrink on thinner shafts while Sst Martinotti terminals do not29, without testing how excitatory and subtype-specific inhibitory synapse sizes co-vary across whole cortical arbors (Fig. 1a). Across MICrONS discovery, a blind spatial holdout, and a second mouse V1 connectome (V1DD)2,7, excitatory cleft volumes shrink steadily toward the tips of thin lower (basal) and side-branch (apical oblique) dendrites while Sst Martinotti cleft volumes stay flat or slightly grow (Fig. 1b, c). By contrast, thick main apical trunks stay flat and Layer-1 feedback tufts keep both large excitatory spines30 and large Martinotti synapses.

> Fig. 1 Opposite distal scaling of excitatory spines and Sst Martinotti inhibition on thin dendrites. (a) Thin lower (basal) and side (oblique) dendrites end in sealed tips where current cannot leak away; excitatory, Pvalb, and Lamp5 synapses shrink toward the tip while Sst Martinotti synapses stay full-sized, whereas Layer-1 feedback tufts keep large spines. (b) Within-neuron distal-over-proximal cleft-volume ratio (geometric mean ± 95% CI across axon- and dendrite-proofread pairs; x-axis lists excitatory-paired cells, alongside 224, 128, and 4,224 Sst-paired cells) for excitatory spines (teal) and Sst Martinotti synapses (terracotta). (c) Excitatory cleft volume along individual ≥ 40 µm unbranched terminal dendrites from the last fork to the sealed tip (z = −11.1 on holdout).

> Supporting evidence

> 1. Segmenting dendritic compartments shows that excitatory shrinkage is confined to thin basal and side branches, while main trunks stay flat and Layer-1 tufts carry large spines.

> A cortical pyramidal tree combines four physically distinct cables: thin basal dendrites radiating from the cell body, thin apical oblique side-branches, a thick vertical apical trunk, and a Layer-1 apical tuft at the top of cortex that receives long-range feedback from higher areas and thalamus. Splitting proofread pyramidal trees by compartment shows that distal excitatory shrinkage happens specifically on thin dead-end cables — basal dendrites and non-Layer-1 apical obliques — whereas the low-resistance main apical trunk stays flat and Layer-1 tuft spines are larger than distal basal spines on the same cells30, matched there by the largest Sst Martinotti synapses (Fig. 2a). Across receiving pyramidal cell classes in V1DD, within-neuron distal Sst-over-excitatory synapse-size amplification holds in every major tuft-bearing class from Layer 2/3 to Layer 6 (Fig. 2b), while Layer-6 corticothalamic (CT) cells whose apical trunks stop in Layer 4 without thin tufts show flat profiles.

> Fig. 2 Compartment and pyramidal-class breakdown. (a) Within-neuron excitatory cleft-volume ratios by dendritic compartment in MICrONS discovery (circles ± 95% CI) and blind holdout (diamonds shown where n ≥ 50 paired cells: basal n = 168, oblique n = 62; Layer-1 tuft row compares tuft spines against distal basal spines on the same neuron, p = 0.015). (b) Distal-over-proximal excitatory shrinkage (teal) and paired within-neuron Sst / Excitatory cleft-ratio gain (terracotta, all p < 0.03) across five pyramidal cell classes in V1DD (1,467 paired neurons).

> Compartments: MICrONS v1412 skeleton-snapped proofread spines partitioned into basal, non-L1 apical oblique (depth ≥ 5th percentile of L2/3 cell bodies, 415.8 µm), L1 apical tuft (< 415.8 µm), and main apical trunk (holdout trunk n = 20 and L1 tuft n = 14 underpowered and omitted from diamonds).

> Pyramidal subclasses: 1,467 paired V1DD v742 pyramids with ≥ 2 proximal (35–80 µm) and ≥ 2 distal (≥ 130 µm) proofread excitatory and Sst Martinotti contacts.

> 2. Comparing all four interneuron classes shows that only Sst Martinotti synapses resist distal shrinkage, while human H01 counts prove a synapse-size rather than synapse-count rule.

> Using the official Patch-seq-calibrated interneuron tables (cell types matched to single-cell RNA and 3D anatomy recordings)3,4,11, we compared distal scaling across all four inhibitory classes onto proofread pyramidal dendrites in V1DD and MICrONS. Pvalb Basket synapses and Lamp5 Neurogliaform synapses both shrink significantly away from the cell body — tracking narrower distal shaft circumferences29 — and Vip Bipolar cells rarely contact pyramids, leaving Sst Martinotti cells as the sole inhibitory class whose synapses stay full-sized or enlarge distally (Fig. 3a). Across manually proofread pyramidal trees from human temporal cortex (H01, which records synapse positions without cleft volumes)8, inhibitory synapse counts per micrometer of dendrite fall faster than excitatory spine counts toward distal tips (Fig. 3b), showing that distal inhibitory amplification operates through individual Sst synapse size rather than adding more inhibitory contacts per micrometer.

> Fig. 3 Inhibitory cell-type dissociation and human synapse-count contrast. (a) Distal-over-proximal cleft-volume ratios across sending classes onto V1DD pyramids (circles ± 95% CI: Exc p = 1.6 × 10−16, Pvalb p = 3.4 × 10−20, Lamp5 p = 0.0018, Vip p = 0.32, Sst p = 1.1 × 10−11; paired Sst / Pvalb dissociation 1.15× across 2,374 pyramids, p = 2.6 × 10−16) and MICrONS holdout (diamonds). (b) Human H01 distal-over-proximal linear synapse density (79 reconstructed human pyramidal trees, Inh / Exc count ratio 0.78×, p = 0.00011) contrasted against mouse unitary Sst / Exc cleft-volume gain (holdout 1.35×, p = 0.0029; V1DD 1.31×, p = 6.0 × 10−18).

> Mouse inhibitory classes: 2,129 Exc, 4,224 Sst, 3,550 Pvalb, 486 Lamp5, and 374 Vip paired pyramidal target profiles in V1DD v742 (axon- and dendrite-proofread synapses), plus MICrONS blind holdout.

> Human H01 counts & caveat: 79 paired human pyramidal trees (distal ≥ 160 µm vs proximal 40–100 µm). Because the public Human H01 release does not segment 3D cleft volumes, whether human Sst terminals show mouse-like distal cleft stability remains untested.

> 3. Distal excitatory shrinkage and Sst ratio gain reproduce on the blind holdout slab across branch-diameter controls, fixed sender-receiver pairs, and all eight spatial sub-columns.

> Running our frozen verification script once on the unseen MICrONS spatial holdout replicated excitatory shrinkage, Sst stability, and terminal-branch tapering, while shuffling cleft volumes within cells erased every effect. Because distal dendrites are thinner and sit at different cortical depths, we statistically subtracted local branch diameter and depth below the cortical surface inside pure basal arbors and also held both sending and receiving excitatory subclasses fixed (such as Layer-2/3 IT onto Layer-2/3 IT), confirming that shrinkage is not caused by narrower shaft geometry or pathway switching near branch tips (Fig. 4a). Splitting the holdout slab into eight disjoint spatial sub-columns showed excitatory shrinkage and Sst-over-excitatory amplification in all eight sub-columns (Fig. 4b).

> Fig. 4 Diameter, pathway, and spatial sub-column controls on blind holdout. (a) Distal-over-proximal ratios across proofreading, pure basal arbors (p = 0.00085), branch-diameter and cortical-depth regression residuals (p = 0.0079), fixed sending × receiving excitatory classes in V1DD (285 pairs, p = 4.6 × 10−8), pure basal Sst / Exc gain (p = 0.0059), and 3-seed within-cell cleft shuffles. (b) Paired Sst / Exc gain (terracotta) and excitatory shrinkage (teal) across all eight spatial sub-columns on MICrONS blind holdout (also 8/8 in V1DD and 11/12 imaging scans).

> Terminal branches & diameter control: 3,533 holdout ≥ 40 µm unbranched terminal dendrites (12,670 proofread-dendrite spine synapses; 2,000-trial within-branch permutation z = −11.1); 176 pure basal holdout neurons for branch-diameter and cortical-depth regression.

> Sub-columns: 8 (4 X × 2 Z) disjoint soma sub-columns on MICrONS holdout and 8 in V1DD.

> Key methods

> Skeleton path distances and compartment rules: Every synapse on 939 human-proofread MICrONS pyramidal trees (570 discovery, 369 blind holdout) was snapped in 3D to its dendritic skeleton node to compute exact path distance along the tree from the cell body and relative position u ∈ [0, 1] from last branch fork to sealed tip along ≥ 40 µm unbranched terminal segments. On shallow Layer-2/3 pyramids whose cell bodies sit just below Layer 1, separating basal branches from Layer-1 tufts prevents large feedback-tuft spines from blurring thin-branch tapering at matched radial distance.

> Paired within-neuron ratios: Primary mouse metrics compare distal (≥ 120 µm in MICrONS; ≥ 130 µm in V1DD) minus proximal (30–75 µm; 35–80 µm in V1DD) mean log10(cleft_size) paired within the same receiving pyramidal cell (requiring ≥ 2 proofread synapses per zone), eliminating cell-to-cell baseline volume differences.

> Blind holdout and confound controls: All thresholds were frozen on discovery before one-shot evaluation on the 369-neuron holdout behind an ≥ 82 µm 3D buffer, alongside regressions subtracting log10(branch radius) and cortical depth, fixed sender × receiver excitatory class pairs, and within-cell cleft permutations. Static EM cannot separate initial synapse-assembly sizing from ongoing NMDA-driven Sst iLTP27,28.

> Potential follow-ups

> If thin cortical branches shrink excitatory synapses toward their tips while keeping Sst Martinotti synapses full-sized…

> Does two-photon uncaging along a single basal branch confirm smaller unitary AMPA currents alongside unchanged unitary Sst GABAA currents near the tip? In mouse V1 slices under tetrodotoxin, pairing single-spine glutamate uncaging with adjacent optogenetic or caged-GABA activation of Sst terminals at 45 µm versus 135 µm along one basal dendrite (correcting for cable attenuation by dendritic patch or voltage imaging) can test whether unitary Sst-to-AMPA conductance increases by ~30% toward the tip.

> Does blocking dendritic NMDA receptors or CaMKIIα selectively shrink distal Sst Martinotti synapses down to Basket-like shaft scaling? Conditional postsynaptic deletion of Sst-synapse iLTP machinery (such as Gephyrin / GABAA-β2 CaMKIIα phosphorylation sites27) followed by expansion microscopy can test whether full-sized distal Martinotti synapses are actively maintained by local NMDA spikes.
