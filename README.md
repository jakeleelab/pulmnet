# pulmnet
This repository contains code supporting the manuscript **Chromothripsis Defines a High-Risk Subgroup of Pulmonary Carcinoids.** It includes scripts used for data analysis, definition of chromothripsis, and generation of the figures presented in the study.

<img width="800" alt="Genome-wide copy-number profiles of 38 lung carcinoids with chromothripsis" src="images/Figure2C.png" />

*Genome-wide copy-number profiles of lung carcinoids with chromothripsis (Figure 2C).*

Citation: to be updated

### Data
De-identified genomic, basic clinical and survival data are in [data](data), with a description of every table.

### Figure-related Codes
For the source code and instructions for the figures, see [figure_codes](src/figure_codes).

### Software and Tools
`ctx_finder` detects chromothripsis from FACETS copy-number profiles of targeted sequencing panels such as MSK-IMPACT. For the source code, documentation and an example dataset, see [ctx_finder](src/ctx_finder).
