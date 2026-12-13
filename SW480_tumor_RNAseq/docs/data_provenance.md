# Notes on data provenance

The input expression values and gene annotations were extracted from the Novogene all-gene export supplied for this study. The public repository retains only the 12 sample columns selected for the manuscript analyses. Differential-expression statistics are generated from the selected raw count matrix by `scripts/01_differential_expression.R`; the one pairwise-statistics block present in the combined provider export was not used because it did not encode the two manuscript contrasts across the selected three biological replicates per group.

This makes the analysis steps explicit and executable from the files in this repository. Numerical results can differ from the original NovoMagic platform output if its internal model settings, annotation release, or software versions differed.
