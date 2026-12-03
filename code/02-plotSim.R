library("dplyr")
library("ggplot2")
library("patchwork")
library("ggh4x")
library("iCOBRA")

plotPowerCurve <- function(power_df, var,
                      method_cols = c(multipointR             = "#E69F00",
                                      imcRtools.classic       = "#009E73",
                                      imcRtools.conditional   = "#CC79A7")){
  null_df <- power_df %>% filter(power_df[[var]] == 0)
  alpha <- 0.05
  snrLs <- unique(power_df[[var]])
  n_reps <- length(unique(power_df$rep))

  long <- rbind(
    data.frame(delta = power_df$delta, method = "multipointR",
              p = power_df$p_valueLRT),
    data.frame(delta = power_df$delta, method = "imcRtools.classic",
              p = power_df$pValClassic),
    data.frame(delta = power_df$delta, method = "imcRtools.conditional",
              p = power_df$pValConditional)
  )
  long$rejected <- long$p < alpha

  agg <- stats::aggregate(cbind(n_rej = rejected, n_val = !is.na(p)) ~ delta + method,
                          data = long, FUN = sum, na.rm = TRUE)
  agg$power <- agg$n_rej / agg$n_val

  agg$FDRMCSE <- sqrt(agg$power  * (1-agg$power )/n_reps)

  agg$fdrhi <- agg$power + 1.96 * agg$FDRMCSE 
  agg$fdrlo <- agg$power - 1.96 * agg$FDRMCSE 


  power_summary <- agg

  cap_w <- 0.05 * diff(range(power_summary$delta))

  p_curve <- ggplot(power_summary, aes(delta, power, colour = method, fill = method)) +
    geom_errorbar(
          mapping     = aes(x = delta,
                            ymin = fdrlo,
                            ymax = fdrhi,
                            colour = method),
          width      = cap_w,
          linewidth   = 0.75,
          inherit.aes = FALSE
          ) +
    geom_hline(yintercept = alpha, colour = "red",  linetype = "dashed") +
    geom_hline(yintercept = 0.80,  colour = "grey40", linetype = "dotted") +
    geom_line(linewidth = 1) + geom_point(size = 2.5) +
    scale_colour_manual(values = method_cols) +
    scale_x_continuous(breaks = snrLs) +
    scale_y_continuous(
                      labels = scales::percent_format(accuracy = 1)) +
    labs(title = "Power curve", x = "Effect size (SNR)", y = "Power",
        colour = NULL, fill = NULL) +
    theme_bw(base_size = 13) + theme(legend.position = "bottom")

  null_long <- long[long$delta == 0, ]

  p_dist <- ggplot(null_long, aes(p, fill = method, colour = method)) +
  geom_histogram(binwidth = 0.05, boundary = 0,
                 position = "identity",   # overlay instead of stacking
                 alpha = 0.35, linewidth = 0.3) +
  geom_hline(yintercept = n_reps * 0.05, colour = "darkgray", linetype = "dotted") +
  geom_vline(xintercept = alpha, colour = "red", linetype = "dashed") +
  scale_fill_manual(values = method_cols) +
  scale_colour_manual(values = method_cols) +
  labs(title = "P-values under H₀", x = "p-value", y = "Count",
       fill = NULL, colour = NULL) +
  theme_bw(base_size = 13) + theme(legend.position = "bottom")

  # ── assemble with patchwork & save ───────────────────────────────────────────
  combined <- (p_curve | p_dist) +
    plot_annotation(
      title    = "Covariate z-test",
      tag_levels = "A",
      theme = theme(
        plot.title    = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(size = 11)
      )
    )

  return(combined)
}

cobraPlot <- function(df, var, tp, alpha = 0.05,
                      method_cols = c(multipointR             = "#E69F00",
                                      imcRtools.classic       = "#009E73",
                                      imcRtools.conditional   = "#CC79A7")) {
  df <- df %>%
    ungroup() %>%
    filter(delta %in% c("0", tp)) %>%
    mutate(ID    = paste(.data[[var]], delta, rep, sep = "_"),
           truth = delta == tp) %>%
    as.data.frame()

  stopifnot(!anyDuplicated(df$ID))  # row names must be unique

  pval <- data.frame(
    multipointR           = df$p_valueLRT,
    imcRtools.classic     = df$pValClassic,
    imcRtools.conditional = df$pValConditional,
    row.names = df$ID
  )
  truth <- data.frame(df[, c(var, "delta", "truth")], row.names = df$ID)

  cobraData <- COBRAData(pval = pval, truth = truth)
  cobraData <- calculate_adjp(cobraData)
  cobraperf <- calculate_performance(cobraData, binary_truth = "truth",
                                     thrs = c(0.01, 0.05, 0.1))
  cobraplot <- prepare_data_for_plot(cobraperf,
                                     keepmethods = colnames(pval),
                                     colorscheme = unname(method_cols[sort(colnames(pval))]))

  n_reps  <- length(unique(df$rep))
  fdr_obs <- fdrtpr(cobraplot) |>
    dplyr::select(method, thr, FDR, TPR, splitval) |>
    mutate(FDRMCSE = sqrt(FDR * (1 - FDR) / n_reps),
           fdrhi   = FDR + 1.96 * FDRMCSE,
           fdrlo   = FDR - 1.96 * FDRMCSE)

  p <- plot_fdrtprcurve(cobraplot) +
    geom_errorbar(
      data        = fdr_obs,
      mapping     = aes(y = TPR, xmin = fdrlo, xmax = fdrhi, colour = method),
      width       = 0.05,
      linewidth   = 0.75,
      inherit.aes = FALSE
    )
  return(p)
}

## power curve and cobra plot immune ring ## 

power_df <- readRDS(snakemake@input[["powerRdsImmune"]])

p_immune <- plotPowerCurve(power_df, "snr")
p_cobra_immune <- cobraPlot(power_df, "snr", tp = "0.3") + 
  ggtitle("Calibration plots") +
  xlim(-0.05,0.6)
p_cobra_immune

power_df <- readRDS(snakemake@input[["powerRdsSosta"]])


## power curve and cobra plot immune infiltration ## 
p_sosta <- plotPowerCurve(power_df, "infiltration")

p_cobra_sosta <- cobraPlot(power_df, "infiltration", tp = "0.015") + 
  ggtitle("Calibration plots") +
  xlim(-0.05,0.6)
p_cobra_sosta

## example plots of simulation realisations ##

resLsRing <- readRDS(snakemake@input[["plotRdsImmune"]])

resLsRing[[1]]$plot$layers[[1]]$aes_params$size <- 0.5
resLsRing[[2]]$plot$layers[[1]]$aes_params$size <- 0.5
resLsRing[[3]]$plot$layers[[1]]$aes_params$size <- 0.5
pLsRing <- (resLsRing[[1]]$plot + ggtitle("effect = 0.0") |
             resLsRing[[2]]$plot + ggtitle("effect = 0.3") |
             resLsRing[[3]]$plot + ggtitle("effect = 0.6")) +
  plot_layout(guides = "collect") &
  labs(x = NULL, y = NULL) &
  guides(x = "none", y = "none")


resLsSosta <- readRDS(snakemake@input[["plotRdsSosta"]])

#change the point sizes
resLsSosta[[1]]$plot$layers[[1]]$aes_params$size <- 0.5
resLsSosta[[2]]$plot$layers[[1]]$aes_params$size <- 0.5
resLsSosta[[3]]$plot$layers[[1]]$aes_params$size <- 0.5
pLsSosta <- (resLsSosta[[1]]$plot + ggtitle("effect = 0.0") |
             resLsSosta[[2]]$plot + ggtitle("effect = 0.015") |
             resLsSosta[[3]]$plot + ggtitle("effect = 0.05")) +
  plot_layout(guides = "collect") &
  labs(x = NULL, y = NULL) &
  guides(x = "none", y = "none")

celltype_cols <- c(Tumour     = "#D55E00",
                   Immune     = "#0072B2",
                   Immune2    = "#56B4E9",
                   Carcinoma  = "#CC79A7",
                   p53 = "#F5C710",
                   Others     = "grey80")

scale_celltype <- scale_colour_manual(values = celltype_cols)

pLsRing  <- pLsRing  & scale_celltype
pLsSosta <- pLsSosta & scale_celltype

## assemble simulation plots ##

p_immune       <- p_immune       & theme(legend.position = "none")
p_cobra_immune <- p_cobra_immune & theme(legend.position = "right")
p_sosta        <- p_sosta        & theme(legend.position = "none")
p_cobra_sosta  <- p_cobra_sosta  & theme(legend.position = "right")

nolegend <- theme(legend.position = "none")

p2 <- wrap_plots(list(
    pLsRing[[1]] + nolegend, pLsRing[[2]] + nolegend, pLsRing[[3]],
    p_immune[[1]], p_immune[[2]], p_cobra_immune,
    pLsSosta[[1]] + nolegend, pLsSosta[[2]] + nolegend, pLsSosta[[3]],
    p_sosta[[1]], p_sosta[[2]], p_cobra_sosta),
  ncol = 3, widths = grid::unit(6, "cm"), heights = grid::unit(6, "cm")) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag     = element_text(size = 20),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x  = element_text(size = 12, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y  = element_text(size = 12, angle = 0,  hjust = 1, vjust = 0.5),
        legend.justification = c(0, 0.5))

        
ggsave(snakemake@output[["pdf"]], plot = p2,
       width = 12.5, height = 15, device = cairo_pdf)