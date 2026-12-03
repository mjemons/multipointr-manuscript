library("SpatialExperiment")
library("dplyr")
library("multipointR")
library("ggplot2")
library("patchwork")
library("ggh4x")

sce <- readRDS(snakemake@input[["rds"]])
spe <- SpatialExperiment(
    assays = assays(sce),
    rowData = rowData(sce),
    colData = colData(sce),
    spatialCoords = as.matrix( 
      colData(sce)[, c("Center_X", "Center_Y")])
)
rm(sce)
gc()

colData(spe)$Stage_coarse <- dplyr::case_when(
  colData(spe)$Stage %in% c(1, 2) ~ "I",
  colData(spe)$Stage %in% c(3, 4) ~ "II",
  colData(spe)$Stage %in% c(5, 6) ~ "III",
  colData(spe)$Stage == 7 ~ "IV",
  TRUE ~ NA_character_
)

colData(spe)[["Stage_coarse"]] <- factor(colData(spe)[["Stage_coarse"]])
#relevel to have non-diabetic as the reference category
colData(spe)[["Stage_coarse"]] <- relevel(colData(spe)[["Stage_coarse"]],
"I")

colData(spe)$imageId <- paste0(colData(spe)$ImageNumber,"_", colData(spe)$Patient_ID)

## according to Cords et al. let's only consider LUSC and LUAD tumours
spe <- spe[, spe$DX.name %in% c("Adenocarcinoma", "Squamous cell carcinoma")]
spe$Subtype <- ifelse(spe$DX.name == "Adenocarcinoma", "LUAD",
               ifelse(spe$DX.name == "Squamous cell carcinoma", "LUSC", NA))

df <- data.frame(colData(spe))

df$imageId <- paste0(df$ImageNumber,"_", df$Patient_ID, "_", df$Subtype)

dfSub <- df |>
    subset(imageId %in% c("49_88_531_LUAD", "82_88_424_LUAD", "59_86_19_LUSC", "13_176_361_LUSC")) |>
    mutate(cell_cat2 = if_else(cell_category %in% c("Tumour", "Fibroblast"),
                           cell_category, "Others")) |> 
    mutate(stage = factor(imageId,
      levels = c("49_88_531_LUAD", "82_88_424_LUAD", "59_86_19_LUSC", "13_176_361_LUSC"),
      labels = c("LUAD I", " LUAD II", "LUSC I", "LUSC II")))

p <- ggplot(dfSub, aes(x = Center_X, y = Center_Y, color = cell_cat2)) +
    geom_point(size= 0.3) +
    scale_colour_manual(values = c(Tumour = "#D55E00",
                                 Fibroblast = "#0072B2",
                                 Others = "grey80")) +
    facet_wrap(~stage, ncol = 4) +
    xlab("x") +
    ylab("y") +
    labs(color = "cell category")+
    coord_equal() +
    theme_light() +
    theme(legend.position = "bottom") + theme(
      axis.title   = element_text(size = 18),
      axis.text    = element_text(size = 14),
      strip.text   = element_text(size = 16),
      legend.title = element_text(size = 16),
      legend.text  = element_text(size = 14),
      plot.title   = element_text(size = 20)
    ) + guides(colour = guide_legend(
        title = "Cell categories",
        override.aes = list(size = 5)
    ))

# since this dataset contains on average 2 images per patient, we subsample to one

set.seed(1234)
# Randomly select one image per patient
selected_images <- as.data.frame(colData(spe)) |>
  distinct(Patient_ID, imageId) |>
  group_by(Patient_ID) |>
  slice_sample(n = 1) |>
  ungroup()

selected_images

keep <- paste(colData(spe)$Patient_ID, colData(spe)$imageId) %in%
        paste(selected_images$Patient_ID, selected_images$imageId)

spe_one_image <- spe[, keep]

mdlLs <- fitModelAcrossImages(
    spe = spe_one_image,
    imageId = "imageId",
    marks = "cell_category",
    formula = as.formula("Fibroblast ~
        spatstat.geom::distfun(Tumour)"),
    interaction = "Hardcore",
    standardize = FALSE,
    penalised = TRUE,
    ncores = 2,
    threshold = 10
)
subset <- sample(mdlLs, size = length(mdlLs) / 4)
saveRDS(subset, "outs/cordsOutputRaw.rds")

mdlDf <- mdlToDf(
    mdlLs = mdlLs,
    imageCovariates = c(
        "imageId",
        "Subtype"
    )
)
saveRDS(mdlDf, "outs/cordsOutput.rds")

mdlLs <- readRDS("outs/cordsOutputRaw.rds")
mdl1 <- mdlLs[["49_88_531"]]
surfaceMdl1 <- plot(mdl1) + scale_fill_viridis_c()

mdl2 <- mdlLs[["82_88_424"]]
surfaceMdl2 <- plot(mdl2) + scale_fill_viridis_c()

mdl3 <- mdlLs[["59_86_19"]]
surfaceMdl3 <- plot(mdl3) + scale_fill_viridis_c()

mdl4 <- mdlLs[["13_176_361"]]
surfaceMdl4 <- plot(mdl4) + scale_fill_viridis_c()

qqplot <- function(mdl, nsim=200){
  poM <- spatstat.model::as.ppm(mdl)
  #simulate confidence bands under `kppm` model
  sims <- simulate(mdl, nsim = nsim)   
  #plot the QQ
  qq <- spatstat.model::qqplot.ppm(poM,
                  nsim = nsim,
                  expr = sims, 
                  plot.it=FALSE,            
                  type = "pearson")
  df <- data.frame(
    x     = qq$x,
    y     = qq$y,
    lo    = qq$q.025,
    hi    = qq$q.975
  )

  p <- ggplot(df, aes(x = x, y = y)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80", alpha = 0.6) +
    geom_point(size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
    labs(
      x = qq$xlab,
      y = qq$ylab,
      title = paste0("Q-Q plot (", qq$typename, ", nsim = ", qq$nsim, ")")
    ) +
    theme_minimal()
  return(p)
}

qq1 <- qqplot(mdl1)
qq2 <- qqplot(mdl2)
qq3 <- qqplot(mdl3)
qq4 <- qqplot(mdl4)

qqTotal <- qq1 / qq2 / qq3 / qq4 +
  plot_annotation(tag_levels = 'A', theme = theme(plot.title = element_text(size = 20))) & 
  theme(plot.tag     = element_text(size = 20),
        strip.text   = element_text(size = 16),
        legend.title = element_text(size = 16),
        legend.text  = element_text(size = 14),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x  = element_text(size = 12, angle = 0, vjust = 0.5),
        axis.text.y  = element_text(size = 12, angle = 0, vjust = 0.5),
        legend.position = 'right')
ggsave(snakemake@output[["pdfDiagnostic"]], plot = qqTotal,
       width = 11, height = 15, device = cairo_pdf)

mdlDf <- mdlDf |> subset(!is.na(Subtype))
mdlDf <- mdlDf[order(mdlDf$Subtype),]
mdlDfSub <- mdlDf |> dplyr::filter(covariate %in% c("spatstat.geom.distfun.Tumour."))

p_box <- ggplot(mdlDfSub, aes(x = covariate, y = Estimate)) +
    geom_violin(draw_quantiles = c(0.5)) +
    geom_jitter(aes(color = log10(S.E.)),
        position = position_jitter(seed = 123),
        alpha = 0.3
    ) +
    theme_light() +
    facet_wrap(~Subtype) 

mdl_gam <- glm((Estimate) ~ Subtype,
    data = mdlDf,
    weights = 1 / (mdlDf$S.E.)^2,
    subset = covariate == "spatstat.geom.distfun.Tumour.",
    family = quasi()
)

s <- summary(mdl_gam)

capture.output(s, file = snakemake@output[["mdlResult"]])

# code from Opus 5.5
surfs <- list(surfaceMdl1, surfaceMdl2, surfaceMdl3, surfaceMdl4)
stageLabs <- c("LUAD I", " LUAD II", "LUSC I", "LUSC II")

surf_df <- bind_rows(lapply(surfs, `[[`, "data"), .id = "plot") |>
  mutate(stage = factor(plot, levels = 1:4, labels = stageLabs))

pts_df <- bind_rows(lapply(surfs, function(p) p$layers[["geom_point"]]$data), .id = "plot") |>
  mutate(stage = factor(plot, levels = 1:4, labels = stageLabs))

# clone, so surfaceMdl1 itself is not modified
ptsLayer <- ggplot2::ggproto(NULL, surfaceMdl1$layers[["geom_point"]])
ptsLayer$data <- pts_df
ptsLayer$aes_params$alpha <- 0.1   

base <- surfaceMdl1
base$layers[["geom_point"]] <- ptsLayer

surf_facet <- base + surf_df +
  facet_wrap(~ stage, ncol = 4) +
  xlab("x") +
  ylab("y") +
  coord_equal() +
  theme_light() +
  theme(
    legend.position = "bottom",
    axis.title   = element_text(size = 18),
    axis.text    = element_text(size = 14),
    plot.title   = element_text(size = 20)
  ) +
  labs(title = NULL, subtitle = NULL)

pTotal <- p_box/p/surf_facet +
  plot_annotation(tag_levels = 'A', theme = theme(plot.title = element_text(size = 20))) & 
  theme(plot.tag     = element_text(size = 20),
        strip.text   = element_text(size = 16),
        legend.title = element_text(size = 16),
        legend.text  = element_text(size = 14),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x  = element_text(size = 12, angle = 0, vjust = 0.5),
        axis.text.y  = element_text(size = 12, angle = 0, vjust = 0.5),
        legend.position = 'right')

ggsave(snakemake@output[["pdfResult"]], plot = pTotal,
       width = 11, height = 12, device = cairo_pdf)

