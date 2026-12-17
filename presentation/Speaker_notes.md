## Slide 1 — Identifying bacterial features associated with UC remission
I selected the SecondGenome problem. I propose a raw-read workflow and demonstrate downstream analysis with simulated paired counts. No actual clinical data were available.

## Slide 2 — Clinical question and study design
Pairing controls stable differences between individuals. Our question is association, not whether bacteria cause remission.

## Slide 3 — What 16S sequencing can and cannot tell us
A sequence variant is not necessarily a species. Relative composition depends on all features and sequencing depth.

## Slide 4 — Proposed raw-read processing
These upstream steps are proposed only. Trimming depends on actual quality and amplicon region. ASVs are preferred over OTUs for resolution and reproducibility.

## Slide 5 — Worked implementation: simulated counts
We simulate latent abundance, convert to proportions and sample multinomial read counts. Ten rare features model sparsity. The truth file is used only for evaluation.

## Slide 6 — Quality control and compositional preparation
The prevalence filter reduces rare-feature noise. The pseudocount enables logs of zero entries. Both choices are evaluated later; alpha diversity uses the full QC count table.

## Slide 7 — Alpha diversity: no significant change
Median Shannon is 3.236 in flare and 3.229 in remission. Richness medians are both 50. Diversity can remain stable while composition changes.

## Slide 8 — Beta diversity: composition differs
The condition effect is tested after patient fixed effects. The plot is illustrative of actual simulated analysis. Time-varying factors can drive separation; dispersion was not separately tested.

## Slide 9 — Primary analysis: paired CLR regression
Differencing cancels patient fixed intercepts. The model intercept is the contrast at mean elapsed interval and no change in other covariates. This is a relative abundance contrast, not absolute abundance.

## Slide 10 — Differential abundance: 12 discoveries
The plot reports CLR coefficients and pointwise confidence intervals. The extra features have no planted direct disease effect but do have a time effect. The observed fraction is not an estimate of general FDR.

## Slide 11 — Sensitivity analysis and prioritization
Sensitivity settings confirm preprocessing robustness but do not resolve time confounding. Candidate prioritization should also consider prevalence and consistency across patients.

## Slide 12 — Limitations and validation
No direct clinical conclusions can be made. Additional timepoints or appropriate controls would help distinguish time effects. One simulation cannot establish general method performance.

## Slide 13 — Reproducibility and conclusion
The repository includes simulated count data, metadata, truth, scripts, results and README. The pipeline demonstrates recovery of planted features and exposes the limitations of attribution. Peer review and remote repository submission remain to be completed.

## Slide 14 — Selected references
Full DOI references are provided in the report and README. Thank you; I welcome questions.