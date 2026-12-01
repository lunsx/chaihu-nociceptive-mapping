# DECIMAP: a falsifiable, physics-constrained computational framework for screening cross-organ cell–cell communication

Fengkai Liu^a (ORCID: 0009-0008-8294-6292), Tianhui Gao^a,*

^a School of Pharmacy, Qilu Medical University, Zibo, Shandong, China

* Corresponding author. Tianhui Gao, School of Pharmacy, Qilu Medical University, Zibo, Shandong, China. E-mail: gaotianhui@qlmu.edu.cn.

## Abstract

**Background and Objectives.** Single-cell atlases make it possible to propose thousands of ligand–receptor links between a diseased organ and a distant sensory ganglion, but co-expression of a ligand and a receptor does not establish communication, and permutation-based enrichment is fragile when donors, rather than cells, are the independent units. Existing cell–cell communication tools largely rank paths by expression and enrichment rather than attempting to falsify them. We therefore redeveloped DECIMAP into a falsifiable, physics-constrained screening framework that asks which proposed cross-organ links survive independent evidence rather than which score highest.

**Methods.** Starting from a curated ligand–receptor reference, candidate paths were registered with explicit provenance. A donor-level abundance posterior and leave-one-donor-out (LODO) stability tested the supply side. A physical compartment model converted plasma concentration and measured binding affinity into receptor occupancy, including a precursor-to-enzyme kinetic model, membrane partitioning, and a three-scenario Monte Carlo analysis. A response-side module converted receptor mRNA to relative protein under a wide, logged prior and registered the downstream signaling interface. Four independent falsification tests—supply, physical accessibility, response, and where available genetic anchoring—then assigned each path to an evidence tier. The pipeline was replicated in five independent public datasets.

**Results.** Of 856 registered paths, 113 survived falsification, spanning 54 ligands and 89 receptors. Only two paths were both directly accessible through circulation and robustly supplied, both involving CCL5; pair-specific curation identified two provisional circulation-accessible prosaposin paths, and a targeted literature search recovered measured affinities for 22 further paths, seven of which were robustly supplied signaling-receptor Tier1 secondary candidates, while 46 paths with no quantitative binding evidence remained unassigned. The large majority of surviving paths required local paracrine signaling. A previously central hypothesis, long-range delivery of mature endothelin-1 from liver to dorsal root ganglion, was physically falsified and replaced by a local endothelial–neural paracrine model. Receptor expression replicated in 70.8–78.8% of paths across independent human and mouse neural datasets, and CCL5 showed disease-associated elevation followed by treatment-linked reversal in an independent peripheral-blood cohort.

**Conclusions.** Explicit falsification, physical occupancy constraints, and donor-level replication reduce the cross-organ communication problem from a large list of co-expressed pairs to a smaller, tiered set of testable links without collapsing the map to empty. The framework is fully CPU-based, versioned, and checksummed to support independent reproduction.

**Keywords:** computational methodology; cell–cell communication; receptor occupancy; falsification; reproducibility; single-cell analysis

## 1. Introduction

Single-cell RNA sequencing has made cell–cell communication (CCC) inference a routine analysis. Given two atlases, a tool such as CellPhoneDB, CellChat, or NicheVar can return hundreds or thousands of ligand–receptor interactions, each supported by expression in a sender population and a receiver population. In a cross-organ setting, the same logic can be extended to propose signaling from a diseased organ to a distant target, such as a sensory ganglion implicated in pain.

This inferential step is weaker than its output suggests. Four problems recur. First, co-expression is not communication: a ligand and a receptor can both be expressed without the ligand ever reaching the receptor at an effective concentration. Second, the statistical evidence usually rests on permutation of individual cells, but cells from the same donor are not independent, so nominal enrichment can be driven by a small number of donors and overstate significance. Third, many candidate paths share ligands, receptors, or complexes, so apparently independent hits are statistically coupled. Fourth, the physical step—delivery through circulation or across a local compartment, including precursor processing and clearance—is rarely modeled, even though it determines whether a path is biologically accessible.

These problems are acute in the motivating biology. Chronic liver disease is associated with pain, and the dorsal root ganglion (DRG) houses the sensory neuron cell bodies that innervate the liver and its capsule. A naïve CCC analysis of a liver atlas and a DRG atlas proposes many links, but the liver parenchyma has limited classic nociceptive innervation, and most circulating peptides are present at picomolar concentrations against nanomolar-to-picomolar receptor affinities. Whether a given ligand can occupy its receptor after systemic delivery is a quantitative question with a frequently negative answer.

Rather than add another expression-based ranking, we redeveloped DECIMAP around a falsification principle. Each candidate path is kept only if it survives independent tests on the supply side, the physical accessibility side, and the response side; genetic evidence is used when a public anchor exists. A path that fails is removed or downgraded, and absence of evidence is recorded separately from contrary evidence. This report describes the framework, documents a case in which a leading hypothesis was falsified, and shows across five independent public datasets that the surviving map is non-empty and largely replicable.

## 2. Materials and methods

### 2.1. Overall design and falsification logic

The framework takes two single-cell objects—a diseased-organ atlas and a target ganglion atlas—and a curated ligand–receptor reference. It proceeds through six stages: candidate registration, supply-side abundance, physical occupancy, response-side abundance, integrated falsification, and external validation. Each stage writes a versioned table, and the gate between stages requires the preceding table to be non-empty and internally consistent.

The central logical operation is falsification rather than enrichment. For each candidate path, four Boolean tests are evaluated. A path is retained only if it is not falsified on the supply, physical, and response dimensions. The genetic dimension is recorded as anchored or unanchored rather than forced into a binary pass/fail, because public genetic coverage is incomplete.

### 2.2. Data and reference

The diseased-organ atlas comprised 89,637 human liver cells across 27 annotated cell types and 16 donors, including primary sclerosing cholangitis (PSC), primary biliary cholangitis (PBC), and non-diseased donors; each donor belonged to a single condition. The target atlas comprised 1,837 human DRG cells in 15 clusters (H1–H15) from six non-diseased donors. Expression was log-normalized and stored as sparse matrices.

Ligand–receptor pairs were drawn from a curated reference and restricted to pairs with resolvable identifiers and a true secreted ligand, defined by protein-level annotation as secreted and not itself a receptor. Candidate paths were registered with ligand and receptor identifiers, complex membership, and provenance. Receptor UniProt accessions were mapped to gene symbols and manually checked against known naming conflicts; enzyme entries misclassified as signaling receptors and non-cognate ligand pairs were flagged.

### 2.3. Supply-side abundance posterior and LODO stability

For each ligand and sender cell type, expression was summarized within donor, preserving the donor as the independent unit. A donor-level posterior summarized the distribution of ligand abundance under each condition, with explicit handling of zero counts. Robust supply required both a positive disease-associated change and donor-level support.

To test whether the apparent supply depended on a single donor, a leave-one-donor-out (LODO) analysis recomputed the direction of change after removing each donor in turn. A direction was classified as stable only when it retained its sign across all held-out donors and met pre-specified abundance thresholds. The strict supply criterion combined LODO stability with disease and baseline abundance cutoffs.

### 2.4. Physical dose and receptor occupancy

The physical module asks whether a ligand can reach its receptor at an effective concentration. Plasma concentration was obtained from a public blood-protein resource and converted to molar concentration using the protein molecular mass. Receptor affinity was obtained from a public binding database as the median measured affinity, with the data source recorded for each receptor.

Baseline receptor occupancy without any local enrichment was computed by the Langmuir relation

\[
\theta_0 = \frac{c_{\mathrm{plasma}}}{c_{\mathrm{plasma}}+K_d},
\]

and the enrichment factor required to reach 20% occupancy was derived as

\[
E_{20} = 0.25\,\frac{K_d}{c_{\mathrm{plasma}}}.
\]

For ligands secreted as inactive precursors, a kinetic model was built from the precursor plasma concentration, the processing enzyme's Michaelis–Menten parameters, local clearance, and the resulting occupancy. Enzyme kinetic constants were taken from published measurements rather than fitted. A membrane-partition term represented the concentration increase available when a membrane-bound enzyme restricts reactants to a thin sub-membrane layer. Three scenarios—pure circulation, membrane surface concentration, and local endothelial paracrine release—were evaluated by Monte Carlo simulation over the logged parameter uncertainty, reporting median occupancy and the probability of exceeding 5% and 20% occupancy.

Paths were then assigned a physical tier: directly accessible through circulation, requiring local enrichment, restricted to local paracrine or membrane-anchored signaling, dependent on precursor processing, or unsupported by sufficient data.

For paths whose receptor-level median affinity was unavailable because the receptor was a complex or had insufficient single-protein measurements, a pair-specific affinity was curated rather than substituted by a receptor-level median. Pair-specific values were taken from IUPHAR/BPS Guide to Pharmacology and, where a genuine signaling pair was present, from the integrated PPB-Affinity resource. Following the IUPHAR convention, complex receptors were mapped at the minimal 1:1 level to the subunit that directly binds the ligand. Affinities measured against therapeutic antibodies or viral binding proteins were excluded because they do not represent the endogenous signaling receptor. When no pair-specific value existed in the accessible resources, the path was left unassigned rather than imputed. Occupancy and the enrichment factor were then recomputed for these pairs using the same Langmuir equations and thresholds.

Because batch-queryable resources did not cover the remaining data-limited paths, a second, targeted curation step was performed by reading the primary literature for each well-studied pair. Only direct, endogenous protein-to-receptor binding measurements with an explicit source and assay were retained; the assay type, measured affinity range, and any dependence on lipidation or oligomerization were recorded per pair. Functional potency values such as calcium-flux or migration EC50 were not substituted for binding Kd when no equilibrium affinity was available. Paths for which no quantitative binding measurement existed after this targeted search remained unassigned. The same Langmuir equations and thresholds were applied, and the receptor functional class (signaling receptor, endocytic receptor, decoy, or co-receptor) was annotated so that high occupancy at a non-signaling receptor would not be interpreted as a communication link.

### 2.5. Response-side abundance and signaling interface

On the receiver side, receptor expression was computed per DRG cluster, taking the minimum across subunits for complex receptors. Because absolute protein abundance cannot be inferred from mRNA without calibration, a wide logged prior (noise standard deviation 0.5–1.0) was used to convert receptor mRNA to a relative, dimensionless protein abundance by Monte Carlo, retaining the constraint that zero mRNA implies a low protein level. Credible intervals and an uncertainty width were reported rather than point estimates.

Each receptor was also mapped to its signaling family, proximal effector, and functional role, providing an explicit interface between occupancy and response without asserting an unobserved causal effect size.

### 2.6. Integrated falsification and tier assignment

The four tests were combined into a path-level falsification table. A path was removed if its receptor was undetectable across all DRG clusters or if it represented a confirmed non-cognate or enzyme-only association. It was downgraded if supply was not robust. Surviving paths were assigned an evidence tier combining the physical and supply results, from circulation-accessible and robustly supplied at the top, through locally enriched and local paracrine tiers, to an unanchored tier for paths limited by missing complex or affinity data.

### 2.7. External validation

The pipeline was applied to five independent public datasets spanning mouse and human, neural tissue and peripheral blood, and several disease and treatment conditions. Receptor expression replication, local ligand production, and disease-associated change with treatment-linked reversal were evaluated, with threshold sensitivity reported across multiple detection cutoffs. Human-to-mouse gene mapping used the standard symbol convention and recorded unresolved identifiers as missing rather than imputing orthology.

### 2.8. Reproducibility and software

All stages were implemented in Python 3.13 and R 4.6.2 and run on CPU. The repository includes a sequential pipeline document, an environment file, a data manifest with download links and checksums, and a SHA-256 checksum table for every tracked file. Large binary inputs are excluded from version control and re-acquirable through the manifest. A verification script recomputes and compares checksums.

## 3. Results

### 3.1. Candidate paths and supply-side filtering

After identifier resolution and restriction to true secreted ligands, 856 candidate paths were registered, involving 358 ligands and 339 receptors. Receptor curation identified systematic naming problems, including enzyme entries and non-cognate pairs, and a class of precursor ligands that require enzymatic processing before receptor binding.

The supply-side analysis separated ligands with donor-robust, disease-associated increases from those driven by individual donors or failing the abundance thresholds. LODO stability was the dominant filter: most candidate ligands did not retain a consistent direction across all held-out donors.

![Figure 1. Sending and receiving compartments.](../figures/fig_send_receive_panels.png)

**Figure 1.** Sending and receiving compartments. (A) Ligand expression across human liver (PSC/PBC) sender cells; (B) receptor expression across human DRG clusters; (C) edge-graded sending–receiving schematic, in which protein ligand–receptor pairs are distinguished from transport or activation links that remain unmeasured.

### 3.2. Physical falsification of long-range endothelin-1

The first physical model applied a precursor-to-enzyme pathway to endothelin-1 (ET-1), converting circulating big ET-1 through a local enzyme to mature peptide and then to occupancy using measured kinetic parameters. The result was a near-zero mature concentration and negligible occupancy across the plausible enzyme range. Reaching meaningful occupancy required an enzyme concentration several orders of magnitude above the physiological range, because the precursor plasma concentration lies roughly six orders of magnitude below the enzyme's Michaelis constant.

Literature review confirmed the mechanism: mature ET-1 is produced predominantly by intracellular processing in endothelial storage organelles, while circulating big ET-1 is the escaped fraction, and plasma ET-1 is a locally released rather than a circulating peptide. Adding membrane partitioning and a local paracrine scenario reversed the conclusion only for the local model. Long-range hepatic delivery of mature ET-1 to the DRG was therefore physically falsified, and the mechanism was reformulated as local endothelial–neural paracrine signaling.

Across all 856 paths, the physical analysis found only 12 directly accessible through circulation without enrichment, 16 requiring local enrichment, 139 restricted to local paracrine signaling, and 18 membrane-anchored, with the remainder limited by complex architecture, precursor processing, or insufficient data.

![Figure 2. Inflammatory mediator receptors and excitatory channels across human DRG clusters.](../figures/drg_receptor_dotplot.png)

**Figure 2.** Inflammatory mediator receptors and excitatory channels across the 15 human DRG clusters. Dot size encodes the percentage of expressing cells and color the mean log expression, showing the cluster-specific distribution of candidate receptors.

### 3.3. Integrated falsification produces a small tiered map

Combining the four tests reduced 856 candidates to 113 surviving paths spanning 54 ligands and 89 receptors. Two paths were both circulation-accessible and robustly supplied, both involving CCL5; four required local enrichment and were robustly supplied, and 35 were robustly supplied but restricted to local paracrine signaling. Of the 72 paths initially limited by complex or affinity data, the first pair-specific curation recovered a measured affinity for nine. Two prosaposin (PSAP) paths to GPR37 and GPR37L1 met the circulation-accessible threshold on a provisional basis, one vascular endothelial growth factor A path met the local-enrichment tier, three paths (interleukin-18 and transforming growth factor beta 3) had a measured pair affinity but remained local paracrine because their plasma occupancy was negligible, and three R-spondin 3 paths had a measured affinity but no plasma concentration.

A second, targeted literature curation then recovered a measured affinity for 22 further paths, of which 17 came from the 63 paths that batch-queryable resources had left unassigned, reducing that unassigned set to 46; the other five paths belonged to local-paracrine or non-robust tiers. By the physical E20 threshold, ten of the 22 were Tier1, six were Tier2, and six remained Tier3. Two of the ten Tier1 results were not counted as communication links: the lipocalin-2 path because its receptor SLC22A17 is an endocytic clearance receptor rather than a signaling receptor and its sub-nanomolar value derives from a mouse system, and the BMP10 path because its supply was not robust. The placental growth factor Tier2 path was likewise excluded for non-robust supply. The remaining seven robustly supplied, signaling-receptor Tier1 paths—apolipoprotein E to TREM2, BMP9 to ALK1, TGF-beta1 to TGFBR2, PDGF-B to PDGFR, two BAFF/APRIL paths, and GAS6 to AXL—are reported as secondary candidates rather than promoted to the principal tier, because their occupancies were computed from total plasma concentration and several ligands circulate largely in a latent, particle-bound, or co-factor-dependent form. The 46 paths with no quantitative binding measurement after the targeted search stayed unassigned rather than being imputed. The other candidates were removed as undetectable or non-cognate, or downgraded for non-robust supply.

![Figure 3. Pair-specific affinity curation across the 22 recovered paths. The enrichment factor for 20% occupancy (E20) is shown on a log scale, colored by physical evidence tier; dashed lines mark the Tier1 (E20 <= 10) and Tier2 (E20 <= 100) thresholds.](../figures/fig_round2_affinity.png)

**Figure 3.** Pair-specific affinity curation across the 22 recovered paths. The enrichment factor for 20% occupancy ($E_{20}$) is shown on a log scale, colored by physical evidence tier; dashed lines mark the Tier1 ($E_{20} \leq 10$) and Tier2 ($E_{20} \leq 100$) thresholds.

The two highest-tier paths, CCL5 to CCR1 and CCL5 to CCR3, combine a strong, donor-robust hepatic increase with direct circulation accessibility; the CCR1 link is the stronger of the two on independent replication. The two provisional PSAP paths are evidence-weaker: the quantitative affinities were measured on the active fragment prosaptide rather than full-length PSAP, the receptor pairing has a history of dispute, and the two receptors occupy different neuron types. GPR37L1 is expressed in a peptidergic nociceptor cluster and is the stronger pain-relevant candidate, whereas GPR37 is concentrated in a large-diameter myelinated cluster.

### 3.4. External validation across five datasets

In an independent mouse sciatic-nerve atlas, receptor expression replicated in 78.8% of surviving paths at the primary detection threshold, and 72.6% formed complete local units with a locally producible ligand, remaining between 69.9% and 83.2% across thresholds. In an independent human DRG neuronal dataset, receptor expression replicated in 70.8% of paths across thresholds, with strong replication of the CCL5–CCR1 link.

In an independent peripheral-blood cohort of pulmonary hypertension, CCL5 was elevated across five immune cell types in disease and downregulated after combined treatment including an endothelin receptor antagonist, forming a disease-elevation and treatment-reversal pattern. In a complete mouse DRG injury dataset, receptor detection increased after injury, and in a human stem-cell-derived sensory neuron model most receptors were expressed at baseline, although CCL5 receptors were low in isolated neurons and were not directly upregulated by the profiled cytokine, indicating dependence on the tissue microenvironment.

## 4. Discussion

DECIMAP 3.0 reframes cross-organ CCC inference as a screening problem governed by falsification. The framework does not claim that surviving paths are causal; it claims that they have not been falsified by independent evidence on supply, physical accessibility, and response. This is a weaker but more defensible statement than the ranked, enrichment-based outputs of conventional CCC tools, and it maps directly onto the four weaknesses that motivated the redesign.

The physical module is the clearest departure from standard practice. Modeling receptor occupancy and precursor processing produced a substantive negative result: a leading hypothesis about long-range ET-1 delivery did not survive, and the framework's output changed accordingly. The same module identified CCL5 as the most defensible circulation-accessible candidate, an outcome that emerged from the tests rather than from prior assumption. The predominance of local paracrine tiers is consistent with the biological view that much cross-organ signaling operates within local vascular–neural units rather than through long-range systemic delivery.

External validation supports the map without overstating it. Receptor replication around 70–80% across independent neural datasets, together with a disease-and-treatment pattern in peripheral blood, indicates that the surviving paths are not artifacts of a single atlas. The mixed results in isolated neuronal cultures are informative: low receptor expression outside the tissue context reinforces the role of intermediate cells and the local-unit interpretation.

Several limitations remain. Public genetic anchoring is sparse, so the genetic dimension is mostly unanchored rather than positively tested. Pair-specific curation and targeted literature review resolved affinities for 26 of the 72 data-limited paths, but 46 still lack any measurable pair affinity in the accessible public resources and were left unassigned rather than filled from receptor-level medians or antibody measurements. The seven secondary Tier1 candidates carry a specific caveat: their occupancies use total plasma concentration, whereas TGF-beta1 circulates largely in a latent complex, GAS6 signaling requires phosphatidylserine co-assembly, and apolipoprotein E exists as a lipoprotein particle, so the free, active concentration may be lower and the true occupancy overstated. The two provisional PSAP paths are also evidence-weaker: their quantitative affinities derive from the prosaptide fragment rather than full-length protein, and the receptor pairing has been disputed. The external datasets use different organisms, tissues, and conditions, so they test mechanism and direction rather than exact effect sizes. Finally, replication of expression and direction still does not establish causal effect, which would require interventional or well-powered individual-level data that the public resources do not provide.

## 5. Conclusions

A falsifiable, physics-constrained design reduces thousands of co-expressed ligand–receptor pairs to a smaller, tiered set of independently testable links without emptying the map. Long-range delivery can be rejected on physical grounds while local paracrine signaling remains supported, and the principal surviving candidate is replicable across independent datasets. The complete pipeline is CPU-based, documented, and checksummed so that others can reproduce, extend, or falsify the results.

## Declarations

**Funding.** Not applicable.

**Conflicts of interest.** The authors declare no competing interests.

**Data availability.** All public datasets used are identified in the repository data manifest with download links; versioned intermediate outputs are included in the repository. Large binary inputs are excluded from version control and re-acquirable through the manifest.

**Code availability.** The analysis code, environment specification, pipeline documentation, and checksum verification tools are available in the public versioned repository.

**Authors' contributions.** Conceptualization, methodology, analysis, and writing were carried out by both authors, who approved the final manuscript.
