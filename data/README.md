# Data

De-identified genomic and basic clinical data behind the figures. IDs are study codes used only in this work (`LNT`, lung; `PNT`, pancreatic; `GNT`, gastrointestinal) and match the IDs in the paper. Empty cells mean "not altered" for alteration columns and "not available" for clinical, numeric and IHC columns.

## `pulmnet.csv` (276 patients with lung carcinoid, one row each)

| Columns | Content |
|---|---|
| `study_id` | Patient ID |
| `SEX`, `SMOKING` | Sex; never, former or current smoker |
| `age_dx` | Age at diagnosis in completed years; 90 means 90 or older |
| `stage_simple` | Stage at initial presentation (I-IV) |
| `histology`, `NECROSIS`, `MITOSIS` | Typical/atypical carcinoid (`03_no_resection`: biopsy only), necrosis, mitotic count per 2 mm² |
| `KI67MAX`, `KI67SURG` | Ki-67 index (%): highest value of all specimens; surgical specimen |
| `TMB`, `PURITY`, `PLOIDY`, `FGA`, `WGD` | Tumor mutational burden and FACETS estimates (FGA: fraction of genome altered; WGD: whole-genome doubling) |
| `CTX` | Chromothripsis |
| `gen_group` | Genomic subgroup used in the paper |
| `EIF1AX` ... `U2AF1` | Alterations, separated by `;` (`Amp`: amplification, `Del`: deep deletion, `sv`: rearrangement, `upstrea_reg`: promoter/5' region). `SMARCA4`, `SMARCB1`, `SF3B1` and `U2AF1` were considered when assigning `gen_group` but are not drawn in Figure 1A |
| `LOH_ARID1A`, `LOH_MEN1`, `LOH_ATM` | Loss of heterozygosity (minor copy number 0) |
| `otp` ... `sez6` | IHC H-score (0-300), highest value per patient |
| `os_month`, `os_event2` | Overall survival in months; death from any cause (1) or censored (0) |
| `dss_event` | Death from carcinoid (1); used with `os_month` for carcinoid-specific survival |
| `rfs_month`, `recurrence` | Recurrence-free survival in months; recurrence (1) or censored (0). Empty where recurrence-free survival was not assessed. The analyses in the paper use stage I-III patients with a resection only |

## `net_alterations.csv` (1,045 patients, three primary sites)

Alterations shown in Figure 3A. `cohort`: `carcinoid` (lung, 276), `pancnet` (pancreatic, 476), `ginet` (gastrointestinal, 293).

## `chromothripsis_chromosomes.csv`

Chromosomes with chromothripsis after manual review, one row per tumor (111 tumors from 98 patients: 38 lung, 34 pancreatic, 26 gastrointestinal). `drawn_in_fig2c` marks the one tumor per lung patient shown in Figure 2C, `fig2c_row` its row (1 = bottom), and `amplified_chroms` the chromothripsis chromosomes with amplification (assessed only for the tumors drawn in Figure 2C).

## `reference/`

GRCh37/hg19 chromosome coordinates, cytobands and positions of the labelled genes.

## Notes

- **Germline variants are not distinguished from somatic variants.** A small number of pathogenic germline variants, shown as a separate category in the paper, are listed here by their variant class (missense, frameshift, etc.) as if somatic. Counts of altered patients are unaffected. Do not use these tables to infer somatic or germline origin. `mutation` means that the variant class was not recorded.
- `sv` differs between the two alteration tables: `net_alterations.csv` (Figure 3A) also counts loss-of-function rearrangements of tumor suppressor genes, whereas `pulmnet.csv` (Figure 1A) counts gain-of-function rearrangements only. One *MEN1* variant listed as `mutation` in `pulmnet.csv` is not in `net_alterations.csv`.
- Survival times are the values in Supplementary Table 1 of the paper, rounded to 0.1 month. Statistics can therefore differ slightly from the paper, which used unrounded times.
- Treatment history, dates, sample-level copy-number files and probe- or SNP-level data are not distributed.
