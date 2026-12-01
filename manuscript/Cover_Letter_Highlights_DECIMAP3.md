# Cover Letter

Dear Editor,

We are pleased to submit our manuscript entitled "DECIMAP 3.0: a falsifiable, physics-constrained computational framework for screening cross-organ cell–cell communication" for consideration in Computer Methods and Programs in Biomedicine.

Single-cell atlases routinely propose thousands of ligand–receptor links between organs, yet most cell–cell communication tools rank paths by expression and permutation enrichment rather than test whether a link is physically and biologically accessible. This matters because cells from the same donor are not independent, co-expression does not establish communication, and the physical delivery step is rarely modeled.

Our work addresses this gap with three methodological contributions. First, DECIMAP replaces enrichment ranking with explicit falsification across supply, physical accessibility, and response dimensions, treating the donor as the independent unit and separating absence of evidence from contrary evidence. Second, it introduces a physical compartment model that converts plasma concentration and measured affinity into receptor occupancy, including precursor processing and membrane partitioning. This model produced a genuine negative result: long-range delivery of endothelin-1 was physically falsified, and it identified a defensible circulation-accessible candidate through the same tests. Third, the framework is fully CPU-based, versioned, and checksummed, and the surviving map replicates across five independent public datasets.

We believe the falsification-first design, the physical occupancy module, and the emphasis on reproducibility fit the scope of the journal and offer a practical alternative to conventional communication inference. The manuscript is original, has not been published elsewhere, and is not under consideration by another journal. All authors have approved the submission and declare no competing interests.

Thank you for your time and consideration. We look forward to your response.

Sincerely,

Tianhui Gao, on behalf of the authors
School of Pharmacy, Qilu Medical University, Zibo, Shandong, China

# Highlights

- Converts cross-organ communication inference from enrichment ranking into explicit falsification.
- Uses donor-level abundance and leave-one-donor-out stability rather than treating cells as independent.
- Models receptor occupancy from plasma concentration, measured affinity, precursor processing, and membrane partitioning.
- Physically falsifies long-range endothelin-1 delivery and retains local paracrine signaling.
- Reduces 856 candidate paths to 113 surviving, tiered links that replicate across five independent datasets.
- Fully CPU-based, versioned, and checksummed for independent reproduction.
