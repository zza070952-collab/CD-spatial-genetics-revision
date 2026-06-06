# Code release for Crohn's disease spatial genetics revision

This repository contains analysis scripts and reproducible command wrappers for:

1. GWAS formatting
2. S-LDSC and LDSC-SEG processing
3. MAGMA and PoPS integration
4. E16.5 gsMap summary
5. GO enrichment
6. SCP2959 adult human CD spatial validation
7. RT-qPCR statistics
8. Figure generation

## Important note

Some original command scripts for the first-round analyses were not recovered as standalone scripts from the working directory search. For these components, this repository includes formal reproducible wrapper scripts that implement the analysis steps described in the Methods section and point to the expected input/output structure. These wrappers should be updated with local paths to third-party tools and downloaded datasets before execution.

## Evidence labels

- Corrected significant: Bonferroni- or BH-FDR-adjusted significance.
- Nominal: raw P < 0.05 but not corrected.
- Suggestive: 0.05 <= raw P < 0.10.
- Trend-level: descriptive adult gsMap ACAT signal not reaching nominal threshold.

## Large files

Large public resources and third-party software are not redistributed. Please download from the original sources listed in Supplementary Table S1.
