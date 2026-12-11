# Chart for the site guide on campaign 11 part B (pipe spacings on the Korean standard floor), drawn from the hashed run outputs.
# Inputs (read only): warp-fem/results/11B/runs/rank-oat.json (primary and 27 one-at-a-time settings, mesh level 4) and
# rank-joint.json (128 Sobol and 64 corner settings, mesh level 3). Two model inputs (the concrete and screed conductivities)
# come from the IEA EBC Annex 71 construction sheet (Kersken and Strachan, Fordatis /161.2, CC BY-SA 4.0), so the chart is
# shared under CC BY-SA 4.0 with that attribution (Kay, 2026-11-30). Drawn twice on a transparent background: <name>.png for the
# light page and <name>-dark.png for the dark page; gghanji colours; Cairo PNG device, as the floor guide's figures.
# Run: Rscript figures.R <warp-fem results/11B/runs folder> <output folder>
suppressPackageStartupMessages({library(ggplot2); library(gghanji); library(jsonlite)})
a <- commandArgs(TRUE); runs <- a[1]; out <- a[2]; stopifnot(dir.exists(runs), dir.exists(out))
oat <- fromJSON(file.path(runs, "rank-oat.json"), simplifyVector = FALSE)
joint <- fromJSON(file.path(runs, "rank-joint.json"), simplifyVector = FALSE)
stopifnot(isTRUE(oat$holds), length(oat$settings) == 28, length(joint$settings) == 192)
SP <- c("100", "150", "200", "250")
rows <- function(settings, kind) do.call(rbind, lapply(names(settings), function(n) {
  p <- settings[[n]]$pitches
  data.frame(setting = paste(kind, n), kind = if (n == "primary") "primary" else kind, spacing = as.numeric(SP),
             q_up = sapply(SP, function(s) p[[s]]$q_up), dT = sapply(SP, function(s) p[[s]]$dT_floor))
}))
d <- rbind(rows(oat$settings, "oat"), rows(joint$settings, "joint"))
stopifnot(sum(d$kind == "primary") == 4, sum(d$kind == "oat") == 27 * 4, sum(d$kind == "joint") == 192 * 4)
# Every setting keeps both orders: q_up falls and dT_s rises from 100 to 250 mm (the report's 28 of 28 and 192 of 192).
ok <- sapply(split(d, d$setting), function(z) all(diff(z$q_up[order(z$spacing)]) < 0) && all(diff(z$dT[order(z$spacing)]) > 0))
stopifnot(all(ok))
Q <- c("upward heat output, W/m² (larger is better)", "surface temperature spread, maximum minus minimum, K (smaller is better)")
long <- rbind(transform(d, q = Q[1], v = q_up), transform(d, q = Q[2], v = dT))
long$q <- factor(long$q, levels = Q)
KIND <- c(primary = "primary setting", oat = "27 settings, one input at a time", joint = "192 settings, inputs varied together")
long$kind <- factor(KIND[long$kind], levels = KIND)
THEMES <- list(light = theme_hanji_light, dark = theme_hanji_dark)
INK <- c(light = "#1C1C1E", dark = "#DCD8D4")
CAP <- paste0("Model only, not validated. Two inputs (concrete and screed conductivity) from M. Kersken and P. Strachan (2020), Twin House Experiment IEA EBC Annex 71\n",
              "Validation of Building Energy Simulation Tools - Specifications and dataset, Fordatis, https://doi.org/10.24406/fordatis/76.2, CC BY-SA 4.0\n",
              "(creativecommons.org/licenses/by-sa/4.0). Changes: the two values used as inputs of our model of another floor. This chart: CC BY-SA 4.0.")
for (th in names(THEMES)) {
  theme_set(THEMES[[th]](base_size = 12) + theme(plot.title.position = "plot", plot.caption = element_text(size = 8, hjust = 0, colour = INK[[th]]),
                                                 plot.caption.position = "plot"))
  ink <- INK[[th]]; col <- function(k) hanji_color(k, th)
  KC <- setNames(c(ink, col("orange"), col("teal")), unname(KIND))
  p <- ggplot(long, aes(spacing, v, group = setting, colour = kind)) +
    geom_line(data = subset(long, kind == KIND[["joint"]]), linewidth = 0.3) +
    geom_line(data = subset(long, kind == KIND[["oat"]]), linewidth = 0.6) +
    geom_line(data = subset(long, kind == KIND[["primary"]]), linewidth = 1.3) +
    geom_point(data = subset(long, kind == KIND[["primary"]]), size = 2.8) +
    facet_wrap(~q, scales = "free_y") +
    scale_colour_manual(values = KC, breaks = unname(KIND), name = NULL) +
    scale_x_continuous(breaks = c(100, 150, 200, 250)) +
    guides(colour = guide_legend(override.aes = list(linewidth = c(1.3, 0.6, 0.6)))) +
    theme(legend.position = "top", panel.grid.minor = element_blank()) +
    labs(title = "Four pipe spacings on the Korean standard floor, at every tested setting of the uncertain inputs",
         subtitle = "2-D model, 40 °C supply, steady state, equal water flow per m². Each line is one setting; at every tested setting the output falls\nand the spread rises from 100 to 250 mm, so both orders hold, while the values themselves move with the inputs",
         x = "pipe spacing, mm", y = NULL, caption = CAP)
  ggsave(file.path(out, sprintf("spacing-settings%s.png", if (th == "dark") "-dark" else "")), p, device = "png", type = "cairo",
         bg = "transparent", width = 10, height = 6.2, dpi = 110)
}
cat("done\n")
