### coded with the help from claude.ai ### 
library("multipointR")
library("SpatialExperiment")
library("dplyr")
library("ggplot2")
library("spatstat")
library("spaSim")
library("sosta")
library("SpatialFeatureExperiment")
library("patchwork")
library("future")
library("future.apply")
library("ggspavis")
library("imcRtools")

set.seed(12345)
# general parameters for all simulations
n_reps <- 200
alpha  <- 0.05
n_cores <- snakemake@threads

### first simulation - density based immune ring ###
snrLs  <- seq(0, 0.5, by = 0.05)

# ── helper: run one replicate for a given SNR ────────────────────────────────
run_one <- function(snr, seed = NULL, make_plot = FALSE) {
  if (!is.null(seed)) set.seed(seed)

  ringImmune       <- snr + 0.1
  backGroundImmnue <- 1 - snr

  bg <- simulate_background_cells(
    n_cells           = 9000,
    width             = 2000,
    height            = 2000,
    method            = "Hardcore",
    min_d             = 10,
    oversampling_rate = 1.6,
    Cell.Type         = "Others",
    plot_image        = FALSE
  )


  mix_bg <- simulate_mixing(
    bg_sample    = bg,
    idents       = c("Immune", "Others"),
    props        = c(0.1, 0.9),
    plot_image   = FALSE,
    plot_colours = c("darkgreen", "lightgray")
  )

  double_ring_properties <- list(
    I1 = list(
      name_of_cluster_cell                 = "Tumour", size = 300, shape = "Circle",
      centre_loc                           = data.frame(x = 1000, y = 1000),
      infiltration_types                   = c("Immune"),
      infiltration_proportions             = c(0.1),
      name_of_ring_cell                    = "p53",    immune_ring_width = 20,
      immune_ring_infiltration_types       = c("Immune"),
      immune_ring_infiltration_proportions = c(0.1),
      name_of_double_ring_cell             = "Others", double_ring_width = 20,
      double_ring_infiltration_types       = c("Immune"),
      double_ring_infiltration_proportions = c(1*ringImmune)
    ),
    I2 = list(
      name_of_cluster_cell                 = "Tumour", size = 300, shape = "Oval",
      centre_loc                           = data.frame(x = 1200, y = 1200),
      infiltration_types                   = c("Immune", "Others"),
      infiltration_proportions             = c(0.1, 0.05),
      name_of_ring_cell                    = "p53",    immune_ring_width = 200,
      immune_ring_infiltration_types       = c("Immune"),
      immune_ring_infiltration_proportions = c(0.1),
      name_of_double_ring_cell             = "Others", double_ring_width = 100,
      double_ring_infiltration_types       = c("Immune"),
      double_ring_infiltration_proportions = c(1 * ringImmune)
    )
  )

  simData <- simulate_double_rings(
    bg_sample       = mix_bg,
    bg_type         = c("Immune", "Others"),
    n_dr            = 2,
    dr_properties   = double_ring_properties,
    plot_image      = FALSE,
    plot_categories = c("Tumour", "p53", "Immune", "Others"),
    plot_colours    = c("red", "darkgreen", "darkblue", "lightgray")
  )

  spe <- SpatialExperiment(
    colData       = DataFrame(simData),
    spatialCoords = as.matrix(simData[, c("Cell.X.Position", "Cell.Y.Position")]),
    sample_id     = as.character(snr)
  )

  coords <- SpatialExperiment::spatialCoords(spe)
  
  colData(spe)$Cell.X.Position <- NULL
  colData(spe)$Cell.Y.Position <- NULL

  p <- if (make_plot) ggspavis::plotCoords(spe, annotate = "Cell.Type",
                                           in_tissue = NULL, point_size = 1.5,
                                           y_reverse = FALSE) else NULL

  mdl <- multipointR::fitModel(
    spe = spe,
    model = "kppm",
    marks = "Cell.Type",
    interaction = "Hardcore",
    standardize = FALSE,
    clusters="LGCP",
    formula = p53 ~ density(Immune)
  )

  s <- coef(summary(mdl, fine = TRUE, adjust = TRUE))
  p_valLRT <- 2 * pnorm(-abs(s["density.Immune.", "Zval"]))

  #### run imcRtools classic and conditional ####
  sqe <- buildSpatialGraph(spe, 
    coords=spatialCoordsNames(spe),
    img_id="sample_id", type="knn", k=10)
  # classic  
  outClassic <- testInteractions(sqe,
                        group_by = "sample_id",
                        label = "Cell.Type",
                        method = "classic",
                        colPairName = "knn_interaction_graph",
                        BPPARAM = BiocParallel::SerialParam(RNGseed = seed))
  sel <- outClassic$from_label == "p53" & outClassic$to_label == "Immune"
  #because the p-values from imcRtools come from two tests while reporting the lower value
  #we have to multiply the vlaues by two to get the correct scale
  pValClassic <- pmin(1, 2 * pmin(outClassic$p_gt[sel], outClassic$p_lt[sel]))

  outConditional <- testInteractions(sqe,
                        group_by = "sample_id",
                        label = "Cell.Type",
                        method = "conditional",
                        colPairName = "knn_interaction_graph",
                        BPPARAM = BiocParallel::SerialParam(RNGseed = seed))

  sel <- outConditional$from_label == "p53" & outConditional$to_label == "Immune"
  #because the p-values from imcRtools come from two tests while reporting the lower value
  #we have to multiply the vlaues by two to get the correct scale
  pValConditional <- pmin(1, 2 * pmin(outConditional$p_gt[sel], outConditional$p_lt[sel]))

  return(list(p_valLRT = p_valLRT, pValClassic = pValClassic, pValConditional = pValConditional, plot = p))
}


plan(multicore, workers = n_cores)   # separate processes, not forks — safe with GEOS/GDAL

# ── outer loop: SNR × replicate (inner loop parallelised) ────────────────────
power_res <- lapply(snrLs, function(snr) {
  message(sprintf("\n=== SNR = %.2f ===", snr))

  res <- future_lapply(
  seq_len(n_reps),
  function(rep_i) run_one(snr = snr, seed = rep_i),
  future.seed = TRUE
)

  data.frame(
    snr      = snr,
    delta    = snr,
    rep          = seq_len(n_reps),
    p_valueLRT      = vapply(res, `[[`, numeric(1), "p_valLRT"),
    pValClassic = vapply(res, `[[`, numeric(1), "pValClassic"),
    pValConditional = vapply(res, `[[`, numeric(1), "pValConditional")
  )
})
plan(sequential)

power_df <- do.call(rbind, power_res)
power_df$rejectedLRT <- power_df$p_valueLRT < alpha
# ── save results ──────────────────────────────────────────────────────────────
saveRDS(power_df,      snakemake@output[["powerRdsImmune"]])

## genearte some plots for the paper of the simulations

snrLs <- c(0.00, 0.30, 0.60)
resLs <- lapply(snrLs, function(snr)run_one(snr, seed = 1, make_plot = TRUE))
saveRDS(resLs,      snakemake@output[["plotRdsImmune"]])

### second simulation - immune infiltration ###
infiltrationLs <- seq(0, 0.05, by = 0.005)

# ── helper: run one replicate for a given infiltration level ─────────────────
run_one <- function(infiltration, seed = NULL, make_plot = FALSE) {
  if (!is.null(seed)) set.seed(seed)

  bg <- simulate_background_cells(
    n_cells           = 9000,
    width             = 2000,
    height            = 2000,
    method            = "Hardcore",
    min_d             = 10,
    oversampling_rate = 1.6,
    Cell.Type         = "Others",
    plot_image        = FALSE
  )

  mix_bg <- simulate_mixing(
    bg_sample    = bg,
    idents       = c("Immune", "Immune2", "Others"),
    props        = c(0.05, 0.05, 0.9),
    plot_image   = FALSE,
    plot_colours = c("darkgreen", "darkblue", "lightgray")
  )

  cluster_properties <- list(
    C1 = list(
      name_of_cluster_cell     = "Tumour",    size = 500, shape = "Oval",
      centre_loc               = data.frame(x = 600,  y = 600),
      infiltration_types       = c("Immune"),
      infiltration_proportions = c(0.05 + infiltration)
    ),
    C2 = list(
      name_of_cluster_cell     = "Carcinoma", size = 600, shape = "Irregular",
      centre_loc               = data.frame(x = 1500, y = 1500),
      infiltration_types       = c("Immune2", "Others"),
      infiltration_proportions = c(0.1, 0.05)
    )
  )

  clusters <- simulate_clusters(
    bg_sample       = mix_bg,
    n_clusters      = 2,
    bg_type         = "Others",
    cluster_properties = cluster_properties,
    plot_image      = FALSE,                          # suppress per-rep plots
    plot_categories = c("Tumour", "Carcinoma", "Immune", "Immune2", "Others"),
    plot_colours    = c("red", "orange", "darkgreen", "darkblue", "lightgray")
  )

  spe <- SpatialExperiment(
    colData       = DataFrame(clusters),
    spatialCoords = as.matrix(clusters[, c("Cell.X.Position", "Cell.Y.Position")]),
    sample_id     = as.character(infiltration)
  )

  colData(spe)$Cell.X.Position <- NULL
  colData(spe)$Cell.Y.Position <- NULL

  p <- if (make_plot) ggspavis::plotCoords(spe, annotate = "Cell.Type",
                                           in_tissue = NULL, point_size = 1.5,
                                           y_reverse = FALSE) else NULL

  sfe <- toSpatialFeatureExperiment(spe)

  struct <- sosta::reconstructShapeDensityImage(
    sfe,
    marks      = "Cell.Type",
    markSelect = c("Tumour")
  )
  annotGeometry(sfe, "tumour_mask") <- struct

  mdl <- multipointR::fitModel(
    spe = sfe,
    model = "kppm",
    marks = "Cell.Type",
    interaction = "Hardcore",
    standardize = FALSE,
    clusters="LGCP",
    formula = Immune ~ tumour_mask
  )
  
  s <- coef(summary(mdl, fine = TRUE, adjust = TRUE))
  p_valLRT <- 2 * pnorm(-abs(s["tumour_mask", "Zval"]))

  #### run imcRtools classic and conditional ####
  sqe <- buildSpatialGraph(sfe, 
    coords=spatialCoordsNames(sfe),
    img_id="sample_id", type="knn", k=10)
  # classic  
  outClassic <- testInteractions(sqe,
                        group_by = "sample_id",
                        label = "Cell.Type",
                        method = "classic",
                        colPairName = "knn_interaction_graph",
                        BPPARAM = BiocParallel::SerialParam(RNGseed = seed))
  sel <- outClassic$from_label == "Immune" & outClassic$to_label == "Tumour"
  #because the p-values from imcRtools come from two tests while reporting the lower value
  #we have to multiply the vlaues by two to get the correct scale
  pValClassic <- pmin(1, 2 * pmin(outClassic$p_gt[sel], outClassic$p_lt[sel]))
  outConditional <- testInteractions(sqe,
                        group_by = "sample_id",
                        label = "Cell.Type",
                        method = "conditional",
                        colPairName = "knn_interaction_graph",
                        BPPARAM = BiocParallel::SerialParam(RNGseed = seed))

  sel <- outConditional$from_label == "Immune" & outConditional$to_label == "Tumour"
  #because the p-values from imcRtools come from two tests while reporting the lower value
  #we have to multiply the vlaues by two to get the correct scale
  pValConditional <- pmin(1, 2 * pmin(outConditional$p_gt[sel], outConditional$p_lt[sel]))

  return(list(p_valLRT = p_valLRT, pValClassic = pValClassic, pValConditional = pValConditional, plot = p))
}

plan(multicore, workers = n_cores)   # separate processes, not forks — safe with GEOS/GDAL

power_res <- lapply(infiltrationLs, function(infiltration) {
  message(sprintf("\n=== infiltration = %.2f ===", infiltration))

  res <- future_lapply(
  seq_len(n_reps),
  function(rep_i) run_one(infiltration = infiltration, seed = rep_i),
  future.seed = TRUE
)

  data.frame(
    infiltration      = infiltration,
    delta    = infiltration,
    rep          = seq_len(n_reps),
    p_valueLRT      = vapply(res, `[[`, numeric(1), "p_valLRT"),
    pValClassic = vapply(res, `[[`, numeric(1), "pValClassic"),
    pValConditional = vapply(res, `[[`, numeric(1), "pValConditional")
  )
})
plan(sequential)

power_df <- do.call(rbind, power_res)
power_df$rejectedLRT <- power_df$p_valueLRT < alpha

# ── save results ──────────────────────────────────────────────────────────────
saveRDS(power_df,     snakemake@output[["powerRdsSosta"]])

## let's plot some results
infiltrationLs <- c(0.00, 0.015, 0.05)
resLs <- lapply(infiltrationLs, function(infiltration)run_one(infiltration, seed = 1, make_plot = TRUE))
saveRDS(resLs,      snakemake@output[["plotRdsSosta"]])
