library("SpatialExperiment")
library("dplyr")
library("multipointR")
library("ggplot2")
library("patchwork")
library("ggh4x")

spe <- SpatialDatasets::spe_Keren_2018()

# Code source: https://www.bioconductor.org/packages/release/bioc/vignettes/
# Statial/inst/doc/Statial.html
# #kontextual-identifying-discrete-changes-in-cell-state

# Examine all cell types in image
unique(spe$cellType)

# Set up cell populations
tumour <- c("Keratin_Tumour", "Tumour")

bcells <- c("B_cell")
tcells <- c("dn_T_CD3", "CD4_T_cell", "CD8_T_cell", "Tregs")
myeloid <- c("DC_or_Mono", "DC", "Mono_or_Neu", "Macrophages", "Neutrophils")

endothelial <- c("Endothelial")
mesenchymal <- c("Mesenchymal")

tissue <- c(endothelial, mesenchymal)
immune <- c(bcells, tcells, myeloid, "NK", "other immune")

all <- c(tumour, tissue, immune, "Unidentified")

# Lets define a new cell type vector
spe$cellTypeNew <- spe$cellType

# Select for all cells that express higher than baseline level of p53
p53Pos <- assay(spe)["p53", ] > -0.300460

# Find p53+ tumour cells
spe$cellTypeNew[spe$cellType %in% tumour] <- "Tumour"
spe$cellTypeNew[p53Pos & spe$cellType %in% tumour] <- "p53_Tumour"

# Group all immune cells under the name "Immune"

spe$cellTypeNew[spe$cellType %in% immune] <- "Immune"

spe$cellTypeNew <- as.factor(spe$cellTypeNew)
speSub <- subset(spe, , cellTypeNew %in% c("Immune", "Tumour", "p53_Tumour"))
speSub$cellTypeNew <- factor(speSub$cellTypeNew,
    levels = c("Immune", "Tumour", "p53_Tumour")
)

mdlLs <- fitModelAcrossImages(
    spe = spe,
    imageId = "imageID",
    marks = "cellTypeNew",
    formula = as.formula("p53_Tumour ~
        spatstat.geom::distfun(Immune)"),
    method = "palm",
    interaction = "Hardcore",
    threshold = 10
)

mdlDf <- mdlToDf(
    mdlLs = mdlLs,
    imageCovariates = c(
        "imageID",
        "tumour_type"
    )
)

mdl1 <- mdlLs[["22"]]
surfaceMdl1 <- plot(mdl1) + scale_fill_viridis_c()

mdl2 <- mdlLs[["16"]]
surfaceMdl2 <- plot(mdl2) + scale_fill_viridis_c()

mdl3 <- mdlLs[["31"]]
surfaceMdl3 <- plot(mdl3) + scale_fill_viridis_c()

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

qqTotal <- qq1 / qq2 / qq3 +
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

mdlDfSub <- mdlDf %>% filter(covariate %in% c("spatstat.geom.distfun.Immune."))

p_box <- ggplot(mdlDfSub, aes(x = covariate, y = Estimate, label = imageID)) +
    geom_violin(draw_quantiles = c(0.5)) +
    geom_jitter(aes(color = log10(S.E.)),
        position = position_jitter(seed = 123)
    ) +
    geom_text(aes(color = log10(S.E.)),
        hjust = 0,
        vjust = 0, position = position_jitter(seed = 123)
    ) +
    theme_light() +
    facet_wrap(~tumour_type)

df <- data.frame(colData(spe)) |>
    cbind(spatialCoords(spe))

dfSub <- df |>
    subset(imageID %in% c("22", "16", "31")) |>
    mutate(cell_cat2 = if_else(cellTypeNew %in% c("Immune", "Tumour", "p53_Tumour"),
                           cellTypeNew, "Others")) 
    

p <- ggplot(dfSub, aes(x = x, y = y, color = cell_cat2)) +
    geom_point(size= 0.5) +
    scale_colour_manual(values = c(Tumour = "#D55E00",
                                 Immune = "#0072B2",
                                p53_Tumour = "#F5C710",
                                 Others = "grey80")) +
    facet_wrap(~tumour_type) +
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

# code from Opus 5.5
surfs <- list(surfaceMdl1, surfaceMdl2, surfaceMdl3)
stageLabs <- c("cold", "compartmenalised", "mixed")

surf_df <- bind_rows(lapply(surfs, `[[`, "data"), .id = "plot") |>
  mutate(stage = factor(plot, levels = 1:3, labels = stageLabs))

pts_df <- bind_rows(lapply(surfs, function(p) p$layers[["geom_point"]]$data), .id = "plot") |>
  mutate(stage = factor(plot, levels = 1:3, labels = stageLabs))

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
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 14),
    plot.title   = element_text(size = 20)
  ) +
  labs(title = NULL, subtitle = NULL)

fix_panels <- force_panelsizes(cols = unit(7, "cm"), rows = unit(7, "cm"))

pTotal <- (p_box + fix_panels) / (p + fix_panels) / (surf_facet + fix_panels) +
  plot_annotation(tag_levels = 'A',
                  theme = theme(plot.title = element_text(size = 20))) &
  theme(plot.tag     = element_text(size = 20),
        strip.text   = element_text(size = 16),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        legend.title = element_text(size = 16),
        legend.text  = element_text(size = 14),
        axis.text.x  = element_text(size = 12, angle = 0, vjust = 0.5),
        axis.text.y  = element_text(size = 12, angle = 0, vjust = 0.5),
        legend.position = 'right')

ggsave(snakemake@output[["pdfResult"]], plot = pTotal,
       width = 12, height = 12, device = cairo_pdf)

mdl <- glm(Estimate ~ tumour_type,
    data = mdlDf,
    weights = 1 / (mdlDf$S.E.)^2,
    subset = covariate == "spatstat.geom.distfun.Immune.",
    family = quasi()
)

s <- summary(mdl)

capture.output(s, file = snakemake@output[["mdlResult"]])