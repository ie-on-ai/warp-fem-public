# Charts for the site guide on campaign 11, drawn from the git-ignored plot data (derive.py) and the session's site-fig series.
# Data: Kersken and Strachan, IEA EBC Annex 71 Twin House experiment, Fordatis /161.2, CC BY-SA 4.0; the charts are adapted
# material and are shared under CC BY-SA 4.0 (the author, 2026-11-29). Each chart twice on a transparent background: <name>.png for the
# light page (#F3EDDF) and <name>-dark.png for the dark page (#1E1C1A); gghanji colours, each at least 3:1 against its page.
# Run from warp-fem/: Rscript viz/site/annex71/figures.R <output folder>
suppressPackageStartupMessages({library(ggplot2); library(gghanji); library(jsonlite)})
out <- commandArgs(TRUE)[1]; stopifnot(dir.exists(out))
P <- "results/11/private/site-fig/"
d <- fromJSON(paste0(P, "plot-data.json"))
pairs <- read.csv(paste0(P, "p2-pairs.csv")); prof <- read.csv(paste0(P, "step-profiles.csv"))
bfile <- paste0(P, "baseline-days.csv"); base <- if (file.exists(bfile)) read.csv(bfile) else NULL
THEMES <- list(light = theme_hanji_light, dark = theme_hanji_dark)
INK <- c(light = "#1C1C1E", dark = "#DCD8D4")
CAP <- paste0("Adapted from M. Kersken and P. Strachan (2020), Twin House Experiment IEA EBC Annex 71 Validation of Building Energy Simulation Tools -\n",
              "Specifications and dataset, Fordatis, https://doi.org/10.24406/fordatis/76.2, CC BY-SA 4.0 (creativecommons.org/licenses/by-sa/4.0).\n",
              "Changes: 10-minute data aggregated and compared with our model. This chart: CC BY-SA 4.0.")
fig <- function(stem, th) file.path(out, sprintf("%s%s.png", stem, if (th == "dark") "-dark" else ""))
save <- function(stem, th, p, h = 5.6) ggsave(fig(stem, th), p, device = "png", type = "cairo", bg = "transparent", width = 10, height = h, dpi = 110)
invisible(Sys.setlocale("LC_TIME", "C"))
dates <- as.Date(d$days); dlab <- paste(format(dates, "%b"), as.integer(format(dates, "%d")))
LEV <- c("measured", "floor model", "naive baseline")

hd <- data.frame(date = dates, measured = d$heat_measured_kWh, model = d$heat_model_kWh)
fd <- data.frame(date = dates, measured = d$flux_measured, model = d$flux_model, lo = d$flux_model_min, hi = d$flux_model_max)
pairs$who <- factor(ifelse(pairs$setting == "primary", "floor model", "naive baseline"), levels = LEV[2:3])
ps <- do.call(rbind, lapply(names(d$p2), function(s) data.frame(setting = s, median = d$p2[[s]]$median, p90 = d$p2[[s]]$p90)))
# readable names of the settings, from results/11-protocol.md sec. 5 (each input varied alone)
SET <- c(primary = "primary setting", `Rtop-lo` = "room-side surface resistance 0.085 m²K/W", `Rtop-hi` = "room-side surface resistance 0.12 m²K/W",
         `Rbot-lo` = "cellar-side surface resistance 0.13 m²K/W", `zc-hi` = "pipe axis 13 mm above the insulation",
         `Rp-lo` = "pipe wall and water resistance 0.115 mK/W", `Rp-hi` = "pipe wall and water resistance 0.245 mK/W",
         `L-hi` = "heated pipe length 103 m", `lev-lo` = "levelling fill 4 mm", `lev-hi` = "levelling fill 29 mm",
         `lamscr-lo` = "screed conductivity 1.2 W/mK", `lamscr-hi` = "screed conductivity 1.6 W/mK",
         `cell-lo` = "cellar air -0.5 K", `cell-hi` = "cellar air +0.5 K", `room-lo` = "room air reference -0.22 K",
         `room-hi` = "room air reference +0.21 K", delay = "supply transport delay", `fscale-lo` = "flow x 0.95",
         `fscale-hi` = "flow x 1.05", `dTsup-lo` = "supply temperature -0.1 K", `dTsup-hi` = "supply temperature +0.1 K")
stopifnot(setequal(names(SET), ps$setting))
pl <- rbind(data.frame(setting = ps$setting, q = "median of the difference, K (rule: within ±0.5)", v = ps$median, fails = abs(ps$median) > 0.5),
            data.frame(setting = ps$setting, q = "90th percentile of the absolute difference, K (rule: at most 1.0)", v = ps$p90, fails = ps$p90 > 1.0))
pl$q <- factor(pl$q, levels = unique(pl$q)[c(2, 1)])
pl$setting <- factor(SET[pl$setting], levels = SET[ps$setting[order(ps$p90)]])
bands <- data.frame(q = factor(c(rep(levels(pl$q)[2], 2), levels(pl$q)[1]), levels = levels(pl$q)), v = c(-0.5, 0.5, 1.0))
prof$t <- prof$minutes_after_midnight + ifelse(prof$window == "20-02" & prof$minutes_after_midnight <= 120, 1440, 0)
prof$panel <- ifelse(prof$window == "03-09", "06:00 step up, 17 to 21 °C", "23:00 step down, 21 to 17 °C")
pp <- rbind(data.frame(panel = prof$panel, t = prof$t, W = prof$measured_W, who = "measured"),
            data.frame(panel = prof$panel, t = prof$t, W = prof$primary_W, who = "floor model"),
            data.frame(panel = prof$panel, t = prof$t, W = prof$baseline_W, who = "naive baseline"))
pp$who <- factor(pp$who, levels = LEV)
steps <- data.frame(panel = c("06:00 step up, 17 to 21 °C", "23:00 step down, 21 to 17 °C"), t = c(360, 1380))
hhmm <- function(m) sprintf("%02d:%02d", (m %/% 60) %% 24, m %% 60)

for (th in names(THEMES)) {
  theme_set(THEMES[[th]](base_size = 12) + theme(plot.title.position = "plot", plot.caption = element_text(size = 8, hjust = 0, colour = INK[[th]]),
                                                 plot.caption.position = "plot"))
  col <- function(k) hanji_color(k, th); ink <- INK[[th]]
  WHO <- c(measured = ink, `floor model` = col("blue"), `naive baseline` = col("orange"))
  # 1. delivered heat day by day
  p <- ggplot(hd, aes(date)) +
    geom_linerange(aes(ymin = 0.75 * measured, ymax = 1.25 * measured), colour = ink, linewidth = 0.4, alpha = 0.6) +
    geom_point(aes(y = measured, colour = "measured", shape = "measured"), size = 3.2, stroke = 1.1) +
    geom_point(aes(y = model, colour = "floor model", shape = "floor model"), size = 2.6)
  if (!is.null(base)) p <- p + geom_point(data = data.frame(date = as.Date(base$day), y = base$baseline_heat_kWh),
                                          aes(date, y, colour = "naive baseline", shape = "naive baseline"), size = 2.6)
  save("daily-heat", th, p + scale_colour_manual(values = WHO, breaks = LEV, name = NULL) +
    scale_shape_manual(values = c(measured = 1, `floor model` = 16, `naive baseline` = 17), breaks = LEV, name = NULL) +
    scale_x_date(breaks = dates, labels = dlab) + scale_y_continuous(limits = c(0, NA)) +
    theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank()) +
    labs(title = "Heat delivered by the three living-room circuits, day by day",
         subtitle = "14 days of the comparison period; the vertical bar on each measured day spans ±25 %, the rule's daily band",
         x = NULL, y = "heat per day, kWh", caption = CAP))
  # 2. return temperature: the distribution of model minus measured
  st <- do.call(rbind, lapply(split(pairs, pairs$who), function(z) data.frame(who = z$who[1], med = median(z$model_minus_measured_K),
                                                                              p90 = unname(quantile(abs(z$model_minus_measured_K), 0.9)))))
  st$txt <- sprintf("median %+.2f K\n90 %% within %.2f K", st$med, st$p90)
  save("return-temperature", th, ggplot(pairs, aes(model_minus_measured_K, fill = who)) +
    annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = ink, alpha = 0.08) +
    geom_histogram(binwidth = 0.1, boundary = 0) + geom_vline(data = st, aes(xintercept = med), colour = ink, linewidth = 0.4) +
    geom_text(data = st, aes(x = 2.6, y = Inf, label = txt), vjust = 1.3, hjust = 0, size = 3.6, colour = ink, inherit.aes = FALSE) +
    facet_wrap(~who, ncol = 1) + scale_fill_manual(values = WHO[2:3], guide = "none") +
    coord_cartesian(xlim = c(-9.5, 7)) + scale_x_continuous(breaks = seq(-9, 7, 1)) +
    labs(title = "Return temperature: model minus measured, 1,554 ten-minute intervals of steady flow",
         subtitle = "Pooled over the three circuits; the shaded band is ±1 K, the rule's limit for the 90th percentile; vertical line: the median",
         x = "model minus measured, K", y = "intervals", caption = CAP), h = 6.2)
  # 3. return temperature under every setting of the assumed inputs
  save("robustness", th, ggplot(pl, aes(v, setting, colour = fails)) +
    geom_vline(data = bands, aes(xintercept = v), colour = col("red"), linetype = "dashed", linewidth = 0.5) +
    geom_point(aes(size = setting == SET[["primary"]])) + facet_wrap(~q, scales = "free_x") +
    scale_size_manual(values = c(`FALSE` = 2.2, `TRUE` = 3.6), guide = "none") +
    scale_colour_manual(values = c(`FALSE` = col("blue"), `TRUE` = col("orange")), labels = c(`FALSE` = "meets the rule", `TRUE` = "misses the rule"), name = NULL) +
    theme(legend.position = "top") +
    labs(title = "Return temperature at the primary setting and at each of the 20 settings of the assumed inputs",
         subtitle = "Dashed: the rule's limits. The item agrees only if it holds at every setting; the primary is the larger point",
         x = NULL, y = NULL, caption = CAP), h = 7)
  # 4. the setpoint steps
  save("setpoint-steps", th, ggplot(pp, aes(t, W, colour = who)) +
    geom_vline(data = steps, aes(xintercept = t), colour = ink, linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = 0, colour = ink, linewidth = 0.3) + geom_step(direction = "vh", linewidth = 0.7) +
    facet_wrap(~panel, scales = "free_x") + scale_colour_manual(values = WHO, name = NULL) +
    scale_x_continuous(breaks = function(l) seq(ceiling(l[1] / 60) * 60, l[2], 60), labels = hhmm) +
    theme(legend.position = "top") +
    labs(title = "Living-room heating power around the two setpoint steps, mean of the 14 days",
         subtitle = "Ten-minute means by time of day. Before 06:00 the circuits are off; there the published calculated power\nreads about -110 W, while the model and the baseline give 0",
         x = "end of the ten-minute interval", y = "power of C1 + C2 + C3, W", caption = CAP))
  # 5. downward heat flux at the cellar ceiling
  save("downward-flux", th, ggplot(fd, aes(date)) +
    geom_linerange(aes(ymin = lo, ymax = hi), colour = col("blue"), linewidth = 0.5, alpha = 0.7) +
    geom_point(aes(y = measured, colour = "measured", shape = "measured"), size = 3.2, stroke = 1.1) +
    geom_point(aes(y = model, colour = "floor model", shape = "floor model"), size = 2.6) +
    geom_hline(yintercept = 0, colour = ink, linewidth = 0.3) +
    scale_colour_manual(values = WHO[1:2], breaks = LEV[1:2], name = NULL) +
    scale_shape_manual(values = c(measured = 1, `floor model` = 16), breaks = LEV[1:2], name = NULL) +
    scale_x_date(breaks = dates, labels = dlab) + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank()) +
    labs(title = "Downward heat flux at the cellar ceiling under the living room, daily means",
         subtitle = "The thin vertical bar spans the model over the 20 settings of the assumed inputs",
         x = NULL, y = "downward heat flux, W/m²", caption = CAP))
}
cat("done", if (is.null(base)) "(daily-heat without the baseline: baseline-days.csv missing)" else "", "\n")
