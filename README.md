# energy-IDF

R implementation of the inverse detection frequency (IDF)-weighted module-scoring procedure used to quantify metabolic and inflammatory programmes and derive inflammatory-efficiency niches in psoriasis transcriptomic datasets.

The implementation includes IDF weighting, module definitions, module-score calculation, the composite metabolic index, residual inflammatory-efficiency scores, and the thresholds used for niche classification.

GSE202011 is provided as the reference implementation. The script also includes the expression-mean scoring procedure used for GSE206391 at the Visium-spot level and the count-based scoring procedure used for GSE194315 at the single-cell level following dataset-specific preparation of the RNA expression matrices.

## Requirements

The reference implementation uses R with the Seurat, Matrix, dplyr, tibble and tidyr packages.

## Script

`energy_IDF.R` contains the module-scoring procedures and downstream efficiency-niche classification. Load the prepared GSE202011 Seurat object as `obj` and run `source("energy_IDF.R")`. Input metadata and additional scoring functions are documented within the script.

## Data availability

The datasets analysed in the study are publicly available through GEO under accession numbers GSE206391, GSE202011 and GSE194315.
