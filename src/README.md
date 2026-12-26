# Source code

| Folder | Content |
|---|---|
| [figure_codes](figure_codes) | R scripts for the figures |
| [ctx_finder](ctx_finder) | Detection of chromothripsis from FACETS copy-number profiles (Python; see its README for requirements) |
| [ctx_heuristic](ctx_heuristic) | Initial screening script, no longer used; kept for reference |

## R packages for the figures

The figure scripts were run with **R 4.3.2** and these packages:

| Package | Version |
|---|---:|
| ComplexHeatmap | 2.18.0 |
| GenomicRanges | 1.54.1 |
| circlize | 0.4.18 |
| MetBrewer | 0.2.0 |
| pROC | 1.19.0.1 |
| Rediscover | 0.3.3 |
| stringr | 1.6.0 |
| survival | 3.5-7 |
| survminer | 0.5.2 |
| viridis | 0.6.5 |

```r
install.packages(c("BiocManager", "circlize", "MetBrewer", "pROC", "Rediscover", "stringr", "survival", "survminer", "viridis"))
BiocManager::install(c("ComplexHeatmap", "GenomicRanges"))
```
