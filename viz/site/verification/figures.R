# Charts for the site guide "checking-a-warpage-model", drawn from data.json (made by derive.py from the committed results).
# Each chart twice, on a transparent background so it takes the page colour: <name>.png (light page #F3EDDF) and
# <name>-dark.png (dark page #1E1C1A); gghanji colours, every data colour at least 3:1 against its page.
# Run from warp-fem/: Rscript viz/site/verification/figures.R <output folder>
suppressPackageStartupMessages({library(ggplot2); library(gghanji); library(jsonlite)})
out <- commandArgs(TRUE)[1]; stopifnot(dir.exists(out))
d <- fromJSON("viz/site/verification/data.json")
THEMES <- list(light = theme_hanji_light, dark = theme_hanji_dark)
INK <- c(light = "#1C1C1E", dark = "#DCD8D4")
fig <- function(stem, th) file.path(out, sprintf("%s%s.png", stem, if (th == "dark") "-dark" else ""))
lab10 <- function(x) parse(text = sprintf("10^%d", as.integer(round(log10(x)))))

cv <- rbind(cbind(d$convergence$q1_aligned, s = "q1"), cbind(d$convergence$q2_nonaligned, s = "q2n"),
            cbind(d$convergence$q2_aligned, s = "q2a"))
cv$err <- abs(cv$rel_err)
gc <- d$gradient_cost$rows
gcl <- rbind(data.frame(dofs = gc$dofs, t = gc$ad_all9_s, s = "ad"), data.frame(dofs = gc$dofs, t = gc$fd4_s, s = "fd4"),
             data.frame(dofs = gc$dofs, t = gc$fd9_s, s = "fd9"))
last <- gc[nrow(gc), ]
w <- d$chen_wafer
cw <- data.frame(step = rep(1:3, 4), W = c(w$measured, w$linear_05, w$nonlinear_plate_07, w$nonlinear_solid_08),
                 s = factor(rep(c("measured (Chen et al. 2022)", "linear model", "nonlinear plate", "nonlinear 3-D solid"), each = 3),
                            levels = c("measured (Chen et al. 2022)", "linear model", "nonlinear plate", "nonlinear 3-D solid")))
cw$x <- cw$step + c(-0.18, -0.06, 0.06, 0.18)[as.integer(cw$s)]
h <- d$hu_panel
hp <- data.frame(case = c("linear", "nonlinear, free", "nonlinear, flat table, RDL up", "nonlinear, flat table, RDL down",
                          "nonlinear, corner pins, RDL up", "nonlinear, corner pins, RDL down"),
                 D = c(h$linear, h$nonlinear_free, h$flat_table_rdl_up, h$flat_table_rdl_down, h$corner_pins_rdl_up, h$corner_pins_rdl_down),
                 support = c("free", "free", "assumed", "assumed", "assumed", "assumed"))
hp$case <- factor(hp$case, levels = rev(hp$case))

for (th in names(THEMES)) {
  theme_set(THEMES[[th]](base_size = 12) + theme(plot.title.position = "plot"))
  col <- function(k) hanji_color(k, th)
  # 1. mesh convergence against the exact formula
  cvlab <- c(q1 = "Q1 (bilinear), interface on element edges: second order",
             q2n = "Q2 (quadratic), interface cutting elements: about first order",
             q2a = "Q2 (quadratic), interface on element edges: round-off level")
  ggsave(fig("convergence", th), device = "png", type = "cairo", bg = "transparent", width = 10, height = 5.6, dpi = 110, plot =
    ggplot(cv, aes(dofs, err, colour = s)) + geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
    scale_x_log10(labels = lab10, limits = c(120, 1.3e5)) + scale_y_log10(labels = lab10, breaks = 10^seq(-10, 0, 2)) +
    scale_colour_manual(values = c(q1 = col("blue"), q2n = col("orange"), q2a = col("green")), labels = cvlab,
                        breaks = names(cvlab), name = NULL) +
    guides(colour = guide_legend(ncol = 1)) + theme(legend.position = "top", legend.justification = "left") +
    labs(title = "Error of the bilayer curvature against Timoshenko's closed-form solution, by mesh",
         subtitle = "Absolute relative error of the curvature, against the number of unknowns; both axes logarithmic",
         x = "unknowns", y = "absolute relative error of the curvature"))
  # 2. cost of the gradients
  gclab <- c(fd9 = "finite differences (FD), all 9 parameters", fd4 = "finite differences (FD), 4 parameters",
             ad = "adjoint (AD), all 9 parameters")
  ggsave(fig("gradient-cost", th), device = "png", type = "cairo", bg = "transparent", width = 10, height = 5.6, dpi = 110, plot =
    ggplot(gcl, aes(dofs, t, colour = s)) + geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
    annotate("text", x = last$dofs * 1.12, y = sqrt(last$ad_all9_s * last$fd9_s), hjust = 0, size = 3.6, colour = INK[[th]],
             label = sprintf("FD, 4 parameters: %.1f × AD\nFD, all 9: %.0f × AD", last$fd4_s / last$ad_all9_s, last$fd9_s / last$ad_all9_s)) +
    scale_x_log10(labels = lab10, limits = c(400, 6e5)) + scale_y_log10() +
    scale_colour_manual(values = c(ad = col("blue"), fd4 = col("orange"), fd9 = col("red")), labels = gclab,
                        breaks = names(gclab), name = NULL) +
    guides(colour = guide_legend(ncol = 1)) + theme(legend.position = "top", legend.justification = "left") +
    labs(title = "Cost of the curvature's gradients: adjoint against finite differences",
         subtitle = "Seconds for one set of gradients; AD is one forward and one adjoint solve, FD two forward solves per parameter",
         x = "unknowns", y = "seconds"))
  # 3. Chen et al. 2022 wafer
  ggsave(fig("wafer-steps", th), device = "png", type = "cairo", bg = "transparent", width = 10, height = 5.6, dpi = 110, plot =
    ggplot(cw, aes(x, W, colour = s, shape = s)) + geom_point(size = 3.2, stroke = 1.1) +
    scale_colour_manual(values = setNames(c(INK[[th]], col("orange"), col("blue"), col("green")), levels(cw$s)), name = NULL) +
    scale_shape_manual(values = setNames(c(1, 16, 16, 4), levels(cw$s)), name = NULL) +
    scale_x_continuous(breaks = 1:3, labels = c("1: after PI cure and cooling", "2: after moulding and cooling", "3: after grinding"),
                       limits = c(0.6, 3.4)) + scale_y_continuous(limits = c(0, NA)) +
    theme(legend.position = "top") +
    labs(title = "Chen et al. 2022 wafer: warpage at three process steps, viscoelastic",
         subtitle = "The measured wafer and three models of it; the nonlinear plate and the nonlinear 3-D solid agree within 0.4 % at every step",
         x = "process step", y = "warpage W, mm"))
  # 4. Hu et al. 2026 panel
  ggsave(fig("panel-supports", th), device = "png", type = "cairo", bg = "transparent", width = 10, height = 5.2, dpi = 110, plot =
    ggplot(hp, aes(D, case, colour = support)) + geom_segment(aes(x = 0.1, xend = D, yend = case), linewidth = 0.8) +
    geom_point(size = 3) +
    geom_vline(xintercept = h$measured, colour = col("red"), linetype = "dashed", linewidth = 0.6) +
    annotate("text", x = h$measured * 1.08, y = 6.45, hjust = 0, size = 3.6, colour = col("red"), label = sprintf("measured %s", format(h$measured, nsmall = 2))) +
    geom_text(aes(label = ifelse(D == h$corner_pins_rdl_down, sprintf("%s, a near-cancellation", format(D, drop0trailing = TRUE)),
                                 format(D, drop0trailing = TRUE)), x = ifelse(D == h$corner_pins_rdl_down, h$measured * 1.25, D)),
              hjust = -0.25, size = 3.6, show.legend = FALSE) +
    scale_x_log10(limits = c(0.1, 60), breaks = c(0.1, 0.3, 1, 3, 10, 30)) +
    scale_colour_manual(values = c(free = col("blue"), assumed = col("orange")),
                        labels = c(free = "no support", assumed = "support assumed"), breaks = c("free", "assumed"), name = NULL) +
    theme(legend.position = "top", panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank()) +
    labs(title = "Hu et al. 2026 panel: corner warpage after step 5, model cases against the measurement",
         subtitle = "Corner warpage D in mm on a logarithmic axis", x = "D, mm", y = NULL))
}
cat("done\n")
