# ============================================================
# Energy module scoring and inflammatory efficiency
# Reference implementation GSE202011
# Author Caio Santos Bonilha
# ============================================================
#
# Study
# Inflammatory efficiency is associated with epidermal myeloid
# antigen-presenting niches and disease severity in psoriatic inflammation
#
# The reference workflow begins with the prepared GSE202011 Seurat
# object loaded as obj. Its Spatial data layer supplies log-normalised
# RNA expression. Required harmonised metadata are
#   orig.ident       Tissue-section identifier
#   status_use       HC, PsO NL, PsO L, PsA NL or PsA L
#   Region2          dermis or epidermis
#   leukocyte_rich   Logical indicator from the study annotations
#
# Run the reference workflow with source("energy_IDF.R").
# When obj is absent, sourcing defines the functions for subsequent use.
# Set options(energy.IDF.autorun = FALSE) to load functions independently.
#
# Core modules define the metabolic index and inflammatory output.
# Context and severity modules provide separate descriptive scores.
# Expression-mean and count-based functions preserve the corresponding
# procedures for GSE206391 and GSE194315 after dataset preparation.
# Scores describe expression programmes and their relative balance.
# Dataset preparation, spatial annotation and ADT gating precede scoring.

.energy_packages <- c("Seurat", "Matrix", "dplyr", "tibble", "tidyr")
.energy_missing <- .energy_packages[!vapply(
  .energy_packages, requireNamespace, logical(1), quietly = TRUE
)]
if (length(.energy_missing)) {
  stop("Install required R packages ", paste(.energy_missing, collapse = ", "))
}

## ========================= COMPLETE MODULE DEFINITIONS =========================

energy_core_modules <- list(
  OXPHOS = c(
    "NDUFS1", "NDUFS2", "NDUFS3", "NDUFS7", "NDUFV1", "NDUFV2",
    "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2",
    "COX4I1", "COX5A", "COX6C", "COX7A2", "ATP5F1A", "ATP5F1B",
    "ATP5MC1", "ATP5MC3"
  ),
  Glycolysis = c(
    "HK1", "HK2", "GPI", "PFKP", "ALDOA", "GAPDH",
    "PGK1", "PGAM1", "ENO1", "PKM", "LDHA"
  ),
  FAO = c(
    "CPT1A", "ACADM", "ACADVL", "HADHA", "HADHB"
  ),
  Hypoxia = c(
    "HIF1A", "VEGFA", "SLC2A1", "CA9"
  ),
  AMPK = c(
    "PRKAA1", "PRKAA2", "PRKAB1", "PRKAG1"
  ),
  Inflammatory_output = c(
    "IL17A", "IL17F", "IL17RA", "IL17RC", "TNF", "TNFRSF1A",
    "TNFRSF1B", "NFKB1", "NFKB2", "RELA", "RELB", "CCL20",
    "CXCL1", "CXCL2", "CXCL3", "CXCL8", "CXCL10", "CCL2",
    "CCL3", "CCL4", "S100A7", "S100A8", "S100A9", "DEFB4A",
    "DEFB4B", "LCN2", "NFKBIZ", "ICAM1", "VCAM1", "BCL2A1",
    "TNFAIP3", "TRAF1", "TRAF2"
  )
)

# Descriptive programmes used in the Figure 1 panels.
energy_context_modules <- list(
  Ribosomal_proteins = c(
    "RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL7A",
    "RPL8", "RPL9", "RPL10", "RPL11", "RPL12", "RPL13",
    "RPL13A", "RPL14", "RPL15", "RPL17", "RPL18", "RPL18A",
    "RPL19", "RPL21", "RPL22", "RPL23", "RPL23A", "RPL24",
    "RPL26", "RPL27", "RPL27A", "RPL28", "RPL29", "RPL30",
    "RPL31", "RPL32", "RPL34", "RPL35", "RPL35A", "RPL36",
    "RPL36A", "RPL37", "RPL37A", "RPL38", "RPL39", "RPL39L",
    "RPLP0", "RPLP1", "RPLP2", "RPS2", "RPS3", "RPS3A",
    "RPS4X", "RPS4Y1", "RPS5", "RPS6", "RPS7", "RPS8",
    "RPS9", "RPS10", "RPS11", "RPS12", "RPS13", "RPS14",
    "RPS15", "RPS15A", "RPS16", "RPS17", "RPS18", "RPS19",
    "RPS20", "RPS21", "RPS23", "RPS24", "RPS25", "RPS26",
    "RPS27", "RPS27A", "RPS28", "RPS29"
  ),
  Translational_initiation = c(
    "EIF1", "EIF1AX", "EIF2S1", "EIF2S2", "EIF2S3", "EIF3A",
    "EIF3B", "EIF3C", "EIF3D", "EIF3E", "EIF3F", "EIF3G",
    "EIF3H", "EIF3I", "EIF3J", "EIF4A1", "EIF4A2", "EIF4E",
    "EIF4EBP1", "EIF4G1", "EIF4G2", "EIF5", "EIF5A", "EIF6"
  ),
  Stress_adaptation = c(
    "HSPA1A", "HSPA1B", "HSPA5", "HSPA8", "HSP90AA1", "HSP90AB1",
    "HSPD1", "HSPE1", "DNAJB1", "DNAJB4", "DNAJC3"
  ),
  Biosynthetic_investment = c(
    "RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL7A",
    "RPL8", "RPL9", "RPL10", "RPL11", "RPL12", "RPL13",
    "RPL13A", "RPL14", "RPL15", "RPL17", "RPL18", "RPL18A",
    "RPL19", "RPL21", "RPL22", "RPL23", "RPL23A", "RPL24",
    "RPL26", "RPL27", "RPL27A", "RPL28", "RPL29", "RPL30",
    "RPL31", "RPL32", "RPL34", "RPL35", "RPL35A", "RPL36",
    "RPL36A", "RPL37", "RPL37A", "RPL38", "RPL39", "RPL39L",
    "RPLP0", "RPLP1", "RPLP2", "RPS2", "RPS3", "RPS3A",
    "RPS4X", "RPS4Y1", "RPS5", "RPS6", "RPS7", "RPS8",
    "RPS9", "RPS10", "RPS11", "RPS12", "RPS13", "RPS14",
    "RPS15", "RPS15A", "RPS16", "RPS17", "RPS18", "RPS19",
    "RPS20", "RPS21", "RPS23", "RPS24", "RPS25", "RPS26",
    "RPS27", "RPS27A", "RPS28", "RPS29", "EIF1", "EIF1AX",
    "EIF2S1", "EIF2S2", "EIF2S3", "EIF3A", "EIF3B", "EIF3C",
    "EIF3D", "EIF3E", "EIF3F", "EIF3G", "EIF3H", "EIF3I",
    "EIF3J", "EIF4A1", "EIF4A2", "EIF4E", "EIF4EBP1", "EIF4G1",
    "EIF4G2", "EIF5", "EIF5A", "EIF6", "HSPA1A", "HSPA1B",
    "HSPA5", "HSPA8", "HSP90AA1", "HSP90AB1", "HSPD1", "HSPE1",
    "DNAJB1", "DNAJB4", "DNAJC3"
  ),
  Inflammatory_overview_Fig1B = c(
    "IL17A", "IL17F", "IL17RA", "IL17RC", "CCL20", "CXCL1",
    "CXCL2", "CXCL3", "CXCL8", "S100A7", "S100A8", "S100A9",
    "DEFB4A", "DEFB4B", "LCN2", "NFKBIZ", "TNF", "TNFRSF1A",
    "TNFRSF1B", "NFKB1", "NFKB2", "RELA", "RELB", "ICAM1",
    "VCAM1", "CXCL10", "CCL2", "CCL3", "CCL4", "BCL2A1",
    "TNFAIP3", "TRAF1", "TRAF2", "MKI67", "PCNA", "TOP2A",
    "CDK1", "CDK2", "CCNB1", "CCNB2", "CCNA2", "E2F1",
    "MYBL2"
  )
)

# Severity-associated programmes characterised in Figure 3G.
energy_severity_modules <- list(
  Th17 = c(
    "RORC", "IL17A", "IL17F", "IL23R", "CCR6", "STAT3",
    "BATF", "IRF4"
  ),
  IFNG_Response = c(
    "STAT1", "CXCL9", "CXCL10", "CXCL11", "IRF1", "GBP1"
  ),
  mTOR = c(
    "MTOR", "RPS6KB1", "EIF4EBP1", "AKT1", "RPS6"
  ),
  MYC = c(
    "MYC", "LDHA", "ENO1", "PGK1", "SLC2A1", "HK2",
    "CAD", "DHODH"
  ),
  Proliferation = c(
    "MKI67", "TOP2A", "PCNA", "CCNB1", "CDK1", "E2F1"
  ),
  AMP = c(
    "S100A7", "S100A8", "S100A9", "DEFB4A", "DEFB4B", "LCN2",
    "CXCL1", "CXCL8", "CCL20"
  ),
  NFkB_Cytokines = c(
    "TNF", "IL1B", "IL6", "NFKB1", "NFKB2", "RELA",
    "TNFAIP3", "NFKBIA", "CXCL8", "CCL2", "CCL3", "CCL4"
  ),
  Costimulation_APC = c(
    "CD80", "CD86", "CD40", "ICOSLG", "TNFSF4", "TNFSF9",
    "CD274", "PDCD1LG2"
  ),
  Oxidative_Inflam = c(
    "CYBA", "CYBB", "NCF1", "NCF2", "HMOX1", "SOD2",
    "NFE2L2"
  ),
  Tcell_Activation = c(
    "CD69", "IL2RA", "NR4A1", "NR4A2", "NR4A3", "ICOS",
    "TNFRSF4", "TNFRSF9", "CD40LG"
  )
)

energy_module_definitions <- c(
  energy_core_modules, energy_context_modules, energy_severity_modules
)

## ========================= INPUT AND COVERAGE HELPERS =========================

.energy_check_matrix <- function(x, allow_na = FALSE) {
  if (!(is.matrix(x) || inherits(x, "Matrix")) || length(dim(x)) != 2L ||
      any(dim(x) < 1L)) {
    stop("Supply a non-empty gene-by-observation matrix.")
  }
  for (ids in dimnames(x)) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      stop("Gene symbols and observation identifiers must be present and unique.")
    }
  }
  if (is.null(rownames(x)) || is.null(colnames(x))) {
    stop("Supply gene symbols as row names and observation identifiers as column names.")
  }
  values <- if (inherits(x, "sparseMatrix")) x@x else as.vector(x)
  if (!is.numeric(values) || any(is.infinite(values)) ||
      (!allow_na && anyNA(values)) || any(values < 0, na.rm = TRUE)) {
    stop("Expression values must be non-negative and finite, with NA allowed only for PBMC inputs.")
  }
  invisible(x)
}

.energy_check_modules <- function(modules) {
  if (!is.list(modules) || !length(modules) || is.null(names(modules)) ||
      anyNA(names(modules)) || any(!nzchar(names(modules))) ||
      anyDuplicated(names(modules)) || any(!vapply(modules, function(g) {
        is.character(g) && length(g) > 0L && !anyNA(g) &&
          all(nzchar(g)) && !anyDuplicated(g)
      }, logical(1)))) {
    stop("Supply a named list of non-empty gene vectors with unique module and gene names.")
  }
  invisible(modules)
}

.energy_coverage <- function(modules, features) {
  tibble::tibble(
    module = names(modules),
    defined_gene_count = lengths(modules),
    present_gene_count = vapply(modules, function(g) {
      as.integer(sum(g %in% features))
    }, integer(1)),
    present_genes = lapply(modules, intersect, y = features),
    missing_genes = lapply(modules, setdiff, y = features)
  )
}

.energy_eligible <- function(eligible, ids) {
  if (is.null(eligible)) return(rep(TRUE, length(ids)))
  if (!is.logical(eligible) || length(eligible) != length(ids)) {
    stop("eligible must be a logical vector in observation order.")
  }
  if (!is.null(names(eligible)) && !identical(names(eligible), ids)) {
    stop("Named eligibility flags must match observation order.")
  }
  eligible[is.na(eligible)] <- FALSE
  unname(eligible)
}

## ========================= SPATIAL IDF SCORING =========================

# GSE202011 uses the complete prepared Spatial data matrix for gene
# detection frequencies, robust rescaling and programme standardisation.
# Leukocyte-rich selection is applied subsequently for model fitting.
energy_scale01 <- function(v) {
  v[!is.finite(v)] <- NA_real_
  nz <- v[v > 0 & is.finite(v)]
  if (!length(nz)) return(rep(0, length(v)))
  lo <- stats::quantile(v, probs = 0.01, na.rm = TRUE, names = FALSE)
  hi <- stats::quantile(v, probs = 0.99, na.rm = TRUE, names = FALSE)
  if (!is.finite(hi) || !is.finite(lo) || hi <= lo) {
    lo <- 0
    hi <- max(nz, na.rm = TRUE)
  }
  v <- pmin(pmax(v, lo), hi)
  rng <- hi - lo
  if (!is.finite(rng) || rng <= 0) return(ifelse(v > 0, 1, 0))
  (v - lo) / rng
}

calculate_energy_idf <- function(expression_matrix) {
  .energy_check_matrix(expression_matrix)
  n_detect <- Matrix::rowSums(expression_matrix > 0, na.rm = TRUE)
  weights <- log((ncol(expression_matrix) + 1) / (n_detect + 1)) + 1
  weights[!is.finite(weights)] <- 1
  stats::setNames(as.numeric(weights), rownames(expression_matrix))
}

score_energy_module <- function(expression_matrix, genes, idf_weights = NULL) {
  .energy_check_matrix(expression_matrix)
  if (is.null(idf_weights)) idf_weights <- calculate_energy_idf(expression_matrix)
  .energy_score_spatial_panel(expression_matrix, genes, idf_weights)
}

.energy_score_spatial_panel <- function(expression_matrix, genes, idf_weights) {
  genes <- intersect(genes, rownames(expression_matrix))
  out <- stats::setNames(numeric(ncol(expression_matrix)), colnames(expression_matrix))
  if (!length(genes)) return(out)
  weights <- idf_weights[genes]
  if (length(weights) != length(genes) || any(!is.finite(weights)) ||
      any(weights <= 0)) stop("Supply positive, named IDF weights for all present genes.")
  for (j in seq_along(genes)) {
    out <- out + energy_scale01(as.numeric(expression_matrix[genes[j], ])) * weights[j]
  }
  out / sum(weights)
}

score_energy_modules <- function(expression_matrix,
                                 modules = energy_module_definitions) {
  .energy_check_matrix(expression_matrix)
  .energy_check_modules(modules)
  weights <- calculate_energy_idf(expression_matrix)
  scores <- vapply(modules, function(genes) {
    .energy_score_spatial_panel(expression_matrix, genes, weights)
  }, numeric(ncol(expression_matrix)))
  scores <- matrix(scores, nrow = ncol(expression_matrix), ncol = length(modules),
                   dimnames = list(colnames(expression_matrix), names(modules)))
  list(
    idf_weights = weights,
    module_scores = scores,
    module_coverage = .energy_coverage(modules, rownames(expression_matrix))
  )
}

## ========================= EXPRESSION-MEAN SCORING =========================

# For the GSE206391 expression-mean implementation, supply the prepared
# log-normalised matrix restricted to the annotated leukocyte spots.
score_energy_expression_means <- function(expression_matrix,
                                          modules = energy_module_definitions) {
  .energy_check_matrix(expression_matrix)
  .energy_check_modules(modules)
  scores <- vapply(modules, function(genes) {
    present <- intersect(genes, rownames(expression_matrix))
    if (!length(present)) return(numeric(ncol(expression_matrix)))
    as.numeric(Matrix::colMeans(expression_matrix[present, , drop = FALSE]))
  }, numeric(ncol(expression_matrix)))
  scores <- matrix(scores, nrow = ncol(expression_matrix), ncol = length(modules),
                   dimnames = list(colnames(expression_matrix), names(modules)))
  list(
    module_scores = scores,
    module_coverage = .energy_coverage(modules, rownames(expression_matrix))
  )
}

## ========================= METABOLIC INDEX AND EFFICIENCY =========================

# Metabolic polarity is the sum of standardised OXPHOS, FAO and AMPK
# scores minus standardised glycolysis and hypoxia scores.
# Each programme is standardised across the supplied scoring universe.
# Inflammatory efficiency is observed output minus the output fitted
# from metabolic polarity in the pooled eligible observations.
# The biosynthetic-investment and severity programmes are distinct
# descriptive readouts and do not enter this metabolic predictor.
build_energy_metabolic_index <- function(module_scores, zero_sd_to_zero = FALSE) {
  needed <- c("OXPHOS", "FAO", "AMPK", "Glycolysis", "Hypoxia")
  if (is.null(colnames(module_scores)) || !all(needed %in% colnames(module_scores))) {
    stop("The five metabolic programme scores are required.")
  }
  z <- vapply(needed, function(nm) {
    v <- as.numeric(module_scores[, nm])
    sd_v <- stats::sd(v, na.rm = TRUE)
    if (zero_sd_to_zero && is.finite(sd_v) && sd_v == 0) {
      return(numeric(length(v)))
    }
    as.numeric(scale(v))
  }, numeric(nrow(module_scores)))
  index <- z[, "OXPHOS"] + z[, "FAO"] + z[, "AMPK"] -
    z[, "Glycolysis"] - z[, "Hypoxia"]
  stats::setNames(index, rownames(module_scores))
}

classify_energy_niches <- function(residual_eff, lower_quantile = 0.25,
                                   upper_quantile = 0.75) {
  probabilities <- c(lower_quantile, upper_quantile)
  if (length(probabilities) != 2L || any(!is.finite(probabilities)) ||
      lower_quantile <= 0 || upper_quantile >= 1 || lower_quantile >= upper_quantile) {
    stop("Supply two increasing quantile probabilities between zero and one.")
  }
  valid <- is.finite(residual_eff)
  if (!any(valid)) stop("No finite efficiency residuals are available.")
  cutoffs <- stats::quantile(residual_eff[valid], probs = probabilities,
                            names = FALSE, type = 7)
  state <- rep(NA_character_, length(residual_eff))
  state[valid] <- ifelse(
    residual_eff[valid] <= cutoffs[1], "Wasteful",
    ifelse(residual_eff[valid] >= cutoffs[2], "Efficient", "Proportionate")
  )
  state <- factor(state, levels = c("Efficient", "Proportionate", "Wasteful"))
  names(state) <- names(residual_eff)
  list(
    efficiency_class = state,
    thresholds = tibble::tibble(
      lower_quantile = lower_quantile, upper_quantile = upper_quantile,
      lower_residual_cutoff = cutoffs[1], upper_residual_cutoff = cutoffs[2],
      reference_observations = sum(valid)
    )
  )
}

derive_energy_efficiency <- function(module_scores, eligible = NULL,
                                      lower_quantile = 0.25, upper_quantile = 0.75,
                                      zero_sd_to_zero = FALSE) {
  ids <- rownames(module_scores)
  if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) ||
      !"Inflammatory_output" %in% colnames(module_scores)) {
    stop("Supply observation identifiers and the inflammatory-output score.")
  }
  metabolic <- build_energy_metabolic_index(module_scores, zero_sd_to_zero)
  inflam <- as.numeric(module_scores[, "Inflammatory_output"])
  use <- .energy_eligible(eligible, ids) & is.finite(metabolic) & is.finite(inflam)
  if (sum(use) < 3L) {
    stop("At least three eligible observations with finite metabolic and output scores are required.")
  }
  model_data <- data.frame(metabolic = unname(metabolic[use]), inflam = inflam[use],
                           row.names = ids[use])
  model <- stats::lm(inflam ~ metabolic, data = model_data, na.action = stats::na.fail)
  residual_eff <- stats::setNames(rep(NA_real_, length(ids)), ids)
  residual_eff[use] <- stats::residuals(model)
  classification <- classify_energy_niches(residual_eff, lower_quantile, upper_quantile)
  list(
    axes = tibble::tibble(
      observation_id = ids, metabolic = unname(metabolic), inflam = inflam,
      model_eligible = use, residual_eff = unname(residual_eff),
      efficiency_class = unname(classification$efficiency_class)
    ),
    model = model,
    thresholds = classification$thresholds
  )
}

## ========================= PBMC COUNT-BASED SCORING =========================

# Supply prepared CD45+ singlet RNA cells as one gene-by-cell count
# matrix or an ordered list of count-layer matrices. For layer lists,
# each cell is assigned to its first available layer as in the study.
# A gene unavailable in the assigned layer remains NA for that cell.
# This retains feature availability without constructing a dense union.
.energy_pbmc_input <- function(counts) {
  if (is.matrix(counts) || inherits(counts, "Matrix")) counts <- list(counts)
  if (!is.list(counts) || !length(counts)) stop("Supply a count matrix or count-layer list.")
  for (x in counts) .energy_check_matrix(x, allow_na = TRUE)
  cells <- unique(unlist(lapply(counts, colnames), use.names = FALSE))
  features <- unique(unlist(lapply(counts, rownames), use.names = FALSE))
  cell_layer <- match(cells, unlist(lapply(counts, colnames), use.names = FALSE))
  layer_numbers <- rep(seq_along(counts), vapply(counts, ncol, integer(1)))
  cell_layer <- layer_numbers[cell_layer]
  get_gene <- function(gene) {
    out <- stats::setNames(rep(NA_real_, length(cells)), cells)
    for (i in seq_along(counts)) {
      selected <- cells[cell_layer == i]
      if (length(selected) && gene %in% rownames(counts[[i]])) {
        out[selected] <- as.numeric(counts[[i]][gene, selected, drop = FALSE])
      }
    }
    out
  }
  list(cells = cells, features = features, get_gene = get_gene)
}

# Per gene, apply log1p to counts, clip at the 1st/99th percentiles,
# rescale to zero-one and multiply by log(1 + N / detected_cells).
# The module score is the mean of available weighted gene values.
# Genes with no usable range are skipped. A wholly unavailable or
# invariant module has NA scores, preserving the count-based procedure.
.energy_score_pbmc_panel <- function(input, genes) {
  out <- stats::setNames(rep(NA_real_, length(input$cells)), input$cells)
  gene_values <- list()
  weights <- numeric()
  for (gene in genes) {
    counts <- input$get_gene(gene)
    if (all(is.na(counts))) next
    v <- log1p(counts)
    q <- stats::quantile(v, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE)
    if (any(!is.finite(q)) || q[2] <= q[1]) next
    detected <- sum(counts > 0 & !is.na(counts))
    if (detected <= 0) next
    weight <- log(1 + length(input$cells) / detected)
    gene_values[[gene]] <- (pmin(pmax(v, q[1]), q[2]) - q[1]) / (q[2] - q[1]) * weight
    weights[gene] <- weight
  }
  if (length(gene_values)) {
    out[] <- colMeans(do.call(rbind, gene_values), na.rm = TRUE)
  }
  list(score = out, weights = weights, scored_genes = names(gene_values))
}

score_energy_pbmc_modules <- function(counts, modules = energy_core_modules) {
  .energy_check_modules(modules)
  input <- .energy_pbmc_input(counts)
  results <- lapply(modules, function(genes) .energy_score_pbmc_panel(input, genes))
  scores <- vapply(results, function(x) x$score, numeric(length(input$cells)))
  scores <- matrix(scores, nrow = length(input$cells), ncol = length(modules),
                   dimnames = list(input$cells, names(modules)))
  coverage <- .energy_coverage(modules, input$features)
  coverage$scored_genes <- lapply(results, function(x) x$scored_genes)
  coverage$scored_gene_count <- lengths(coverage$scored_genes)
  list(
    module_scores = scores,
    module_coverage = coverage,
    idf_weights = lapply(results, function(x) x$weights)
  )
}

run_energy_pbmc_reference <- function(counts, lower_quantile = 0.25,
                                       upper_quantile = 0.75) {
  scoring <- score_energy_pbmc_modules(counts)
  efficiency <- derive_energy_efficiency(
    scoring$module_scores, lower_quantile = lower_quantile,
    upper_quantile = upper_quantile
  )
  # Fit and thresholds are pooled across eligible CD45+ singlet cells.
  # Lineage and donor annotations can subsequently be joined by cell_id.
  cell_results <- efficiency$axes
  names(cell_results)[names(cell_results) == "observation_id"] <- "cell_id"
  c(scoring, list(
    cell_results = cell_results, model = efficiency$model,
    thresholds = efficiency$thresholds, module_definitions = energy_core_modules
  ))
}

## ========================= EXPRESSION-MEAN REFERENCE =========================

run_energy_expression_mean_reference <- function(expression_matrix,
                                                  lower_quantile = 0.25,
                                                  upper_quantile = 0.75) {
  # Input is already restricted to annotated leukocyte spots from GSE206391.
  scoring <- score_energy_expression_means(expression_matrix)
  efficiency <- derive_energy_efficiency(
    scoring$module_scores, lower_quantile = lower_quantile,
    upper_quantile = upper_quantile, zero_sd_to_zero = TRUE
  )
  spot_results <- efficiency$axes
  names(spot_results)[names(spot_results) == "observation_id"] <- "spot_id"
  c(scoring, list(
    spot_results = spot_results, model = efficiency$model,
    thresholds = efficiency$thresholds, module_definitions = energy_module_definitions
  ))
}

## ========================= GSE202011 SPATIAL REFERENCE =========================

run_energy_spatial_reference <- function(obj, assay = "Spatial",
                                          lower_quantile = 0.25,
                                          upper_quantile = 0.75) {
  if (!inherits(obj, "Seurat") || !assay %in% names(obj@assays)) {
    stop("Supply the prepared Seurat object with its Spatial assay.")
  }
  expression_matrix <- Seurat::GetAssayData(obj, assay = assay, layer = "data")
  .energy_check_matrix(expression_matrix)
  md <- obj[[]]
  required <- c("orig.ident", "status_use", "Region2", "leukocyte_rich")
  if (!all(required %in% names(md))) {
    stop("Required prepared metadata are ", paste(required, collapse = ", "))
  }
  if (!all(colnames(expression_matrix) %in% rownames(md))) {
    stop("Each Spatial observation must have matching metadata.")
  }
  md <- md[colnames(expression_matrix), , drop = FALSE]
  leuko <- md$leukocyte_rich
  if (!is.logical(leuko) && !(is.numeric(leuko) && all(leuko %in% c(0, 1, NA)))) {
    stop("leukocyte_rich must contain logical indicators or zero-one values.")
  }
  leuko <- as.logical(leuko)
  status <- as.character(md$status_use)
  condition <- dplyr::case_when(
    status %in% c("PsO NL", "PsA NL") ~ "Ps NL",
    status %in% c("PsO L", "PsA L") ~ "Ps L",
    status == "HC" ~ "HC",
    TRUE ~ NA_character_
  )
  layer <- as.character(md$Region2)
  mapped <- !is.na(condition) & !is.na(layer) & layer %in% c("dermis", "epidermis")
  eligible <- !is.na(leuko) & leuko & mapped
  samples <- as.character(md$orig.ident)
  if (any(eligible & (is.na(samples) | !nzchar(samples)))) {
    stop("Eligible spots require tissue-section identifiers.")
  }
  scoring <- score_energy_modules(expression_matrix)
  efficiency <- derive_energy_efficiency(
    scoring$module_scores, eligible = eligible,
    lower_quantile = lower_quantile, upper_quantile = upper_quantile
  )
  spot_metadata <- tibble::tibble(
    spot_id = colnames(expression_matrix), sample = samples, status_use = status,
    condition = factor(condition, levels = c("HC", "Ps NL", "Ps L")),
    layer = factor(layer, levels = c("dermis", "epidermis")),
    leukocyte_rich = leuko
  )
  spot_results <- dplyr::bind_cols(
    spot_metadata, tibble::as_tibble(scoring$module_scores),
    dplyr::select(efficiency$axes, -observation_id)
  )
  observed <- dplyr::filter(spot_results, model_eligible)
  denominator <- dplyr::count(observed, sample, condition, layer, name = "total_spots")
  numerator <- dplyr::count(
    observed, sample, condition, layer, efficiency_class, name = "number_of_spots"
  )
  grid <- tidyr::expand_grid(
    dplyr::distinct(observed, sample, condition, layer),
    efficiency_class = factor(
      c("Efficient", "Proportionate", "Wasteful"),
      levels = c("Efficient", "Proportionate", "Wasteful")
    )
  )
  sample_layer_summary <- dplyr::left_join(
    grid, denominator, by = c("sample", "condition", "layer")
  )
  sample_layer_summary <- dplyr::left_join(
    sample_layer_summary, numerator,
    by = c("sample", "condition", "layer", "efficiency_class")
  )
  sample_layer_summary <- dplyr::mutate(
    sample_layer_summary,
    number_of_spots = dplyr::coalesce(number_of_spots, 0L),
    percentage_of_spots = 100 * number_of_spots / total_spots
  )
  list(
    idf_weights = scoring$idf_weights,
    module_scores = scoring$module_scores,
    module_coverage = scoring$module_coverage,
    spot_results = spot_results,
    model = efficiency$model,
    thresholds = efficiency$thresholds,
    sample_layer_summary = sample_layer_summary,
    module_definitions = energy_module_definitions
  )
}

## ========================= EXECUTE THE REFERENCE WORKFLOW =========================

if (isTRUE(getOption("energy.IDF.autorun", TRUE))) {
  if (exists("obj", inherits = TRUE)) {
    energy_results <- run_energy_spatial_reference(obj)
    idf_weights <- energy_results$idf_weights
    module_scores <- energy_results$module_scores
    module_coverage <- energy_results$module_coverage
    idf_spot_results <- energy_results$spot_results
    idf_thresholds <- energy_results$thresholds
    idf_sample_layer_summary <- energy_results$sample_layer_summary
  } else {
    message("Energy functions loaded. Load the prepared GSE202011 object as obj and run energy_results <- run_energy_spatial_reference(obj).")
  }
}

# Principal output objects from the GSE202011 workflow
#   idf_weights                Spatial gene weights
#   module_scores              Spot-by-module score matrix
#   module_coverage            Represented and missing module genes
#   idf_spot_results           Scores, metadata, residuals and niche classes
#   idf_thresholds             Pooled eligible-spot efficiency thresholds
#   idf_sample_layer_summary   Niche percentages by section and compartment
#   energy_results$model       Fitted inflammatory-output regression
#
# Additional prepared-input workflows
#   run_energy_expression_mean_reference(leukocyte_expression_matrix)
#   run_energy_pbmc_reference(cd45_singlet_count_matrix)
# The PBMC workflow also accepts an ordered list of count-layer matrices.
#
# The quantile arguments support alternative cut-offs. The standard
# workflow uses lower_quantile = 0.25 and upper_quantile = 0.75.
