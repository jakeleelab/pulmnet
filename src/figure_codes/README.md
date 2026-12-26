# Figure codes

R scripts for the figures of the paper (276 patients with lung carcinoid; 1,045 patients with neuroendocrine tumors of three primary sites). Input tables are described in [data](../../data).

## Running

```bash
cd src/figure_codes
Rscript Figure1.R   # PDFs are written to output/
```

Each script sources `common.R`, which loads the data and defines the Ki-67, FGA and genomic risk groups. Tested with R 4.3 and ComplexHeatmap 2.18.0, circlize 0.4.18, survival 3.5-7, survminer 0.5.2, pROC 1.19.0.1, Rediscover 0.3.3, GenomicRanges 1.54.1, viridis 0.6.5, MetBrewer 0.2.0 and stringr 1.6.0.

## Data availability and protected files

Only de-identified genomic and basic clinical data are included. Copy-number segments, probe- or SNP-level data, treatment history and data of the atypical SCLC cases are not distributed. Panels that need them print "Panel skipped" and the rest of the script runs normally; their code is provided for transparency. Additional data may be made available upon reasonable request, subject to institutional approval. With access, set the environment variable `PULMNET_PROTECTED` to the folder that holds these files.

## Panels

| Script | Panel | Content | Runs with public data |
|---|---|---|---|
| `Figure1.R` | 1A | Oncoprint | yes |
| | 1C | Allelic status of *ARID1A*, *MEN1*, *ATM* | yes |
| | 1D | Mutual exclusivity and co-occurrence | yes |
| `Figure2.R` | 2B | LNT164, WGS and MSK-IMPACT copy number | no |
| | 2C | Copy-number heatmap and average copy number | no |
| | 2F | LNT041 chromosome 1, LNT238 chromosome 11 | no |
| `Figure3.R` | 3A | Oncoprints of three primary sites | yes |
| | 3B | PNT172 and GNT172, chromosomes 11 and 12 | no |
| `Figure4.R` | 4B | Overall survival by genomic subgroup | yes |
| | 4C-E | Stage, Ki-67 and fraction of genome altered | yes |
| | 4F | IHC H-scores | yes |
| | 4G | Multivariable Cox model | yes |
| `Figure5.R` | 5A-E | Recurrence-free and carcinoid-specific survival | yes |
| `Figure6.R` | 6A-B | Ki-67 and overall survival versus atypical SCLC | no |
| `SupplementaryFigures.R` | S4 | Copy-number profiles of the tumors in 2C | no |
| | S10A-C, S11 | Univariable and multivariable survival analyses | yes |
| | S10D | Mitotic count by genomic subgroup | yes |
| | S12 | ROC curves for Ki-67 | yes |

Survival times are rounded to 0.1 month as in Supplementary Table 1, so p-values and hazard ratios can differ slightly from the paper. The scripts draw the individual panels; labels and layout were finalized in a graphics editor. Germline variants are drawn by their variant class, like somatic variants, so the oncoprints have no separate germline category (see the disclaimer in [data](../../data)). Images, diagrams, tables and panels made with other tools are not covered.
