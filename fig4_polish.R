# Fig. 4 — Residual CNV polymorphism encodes evolutionary memory
# Manuscript: Evolutionary trade-offs constrain large-scale chromosomal
#             amplification across six species of bacteria
#
# REPLACE mock data sections (marked ### DATA ###) with your actual data frames.
# All other code is production-ready for Nature / Nature Microbiology.

library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)
library(svglite)
library(ragg)
library(grid)

# ── Palette ──────────────────────────────────────────────────────────────────
pal <- c(
  neutral_dark  = "#1A1A1A",
  neutral_mid   = "#888888",
  neutral_light = "#D4D4D4",
  blue_drug     = "#2C6BAC",   # under active selection / re-exposure
  red_baseline  = "#C0392B",   # drug-free baseline
  tet1          = "#3A7DC9",
  tet2          = "#E07B39",
  denovo        = "#767676",
  reexpose      = "#2C6BAC"
)

# ── Theme ─────────────────────────────────────────────────────────────────────
theme_nature <- function(base_size = 6.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line        = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks       = element_line(linewidth = 0.35, colour = "black"),
      axis.title       = element_text(size = base_size),
      axis.text        = element_text(size = base_size - 0.5),
      legend.title     = element_text(size = base_size - 0.5),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(3, "mm"),
      strip.text       = element_text(size = base_size - 0.3, face = "bold"),
      plot.title       = element_text(size = base_size, face = "bold",
                                      margin = margin(b = 2)),
      plot.tag         = element_text(size = 8, face = "bold"),
      panel.grid       = element_blank(),
      legend.background = element_blank(),
      legend.box.background = element_blank()
    )
}
theme_set(theme_nature())

# ── Save helper ───────────────────────────────────────────────────────────────
save_pub_r <- function(plot, filename,
                       width_mm = 183, height_mm = 200, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite(paste0(filename, ".svg"), width = w, height = h)
  print(plot); dev.off()
  grDevices::cairo_pdf(paste0(filename, ".pdf"), width = w, height = h)
  print(plot); dev.off()
  agg_tiff(paste0(filename, ".tiff"),
           width = w, height = h, units = "in", res = dpi)
  print(plot); dev.off()
  message("Saved: ", filename, ".{svg,pdf,tiff}")
}

# ═══════════════════════════════════════════════════════════════════════════════
# ### DATA ###  Panels c–d  CNV under active tetracycline (20 colonies each)
# Replace with: data.frame(population, colony_id, cnv)
# ═══════════════════════════════════════════════════════════════════════════════
set.seed(42)
df_active <- bind_rows(
  data.frame(
    population = "TET1",
    colony_id  = 1:20,
    cnv        = c(8.03, 9.1, 10.5, 11.2, 12.0, 12.8, 13.5, 14.2, 14.9, 15.4,
                   15.8, 16.3, 16.9, 17.5, 18.1, 18.7, 19.2, 19.8, 20.3, 20.97)
  ),
  data.frame(
    population = "TET2",
    colony_id  = 1:20,
    cnv        = c(32.32, 36.1, 40.5, 45.2, 50.0, 54.8, 59.3, 63.7, 67.9, 72.1,
                   75.4, 79.2, 83.5, 87.8, 91.2, 94.6, 97.3, 100.1, 102.4, 103.52)
  )
)

# ═══════════════════════════════════════════════════════════════════════════════
# ### DATA ###  Panels e–f  CNV after 15 d drug withdrawal
# ═══════════════════════════════════════════════════════════════════════════════
df_withdrawal <- bind_rows(
  data.frame(
    population = "TET1",
    colony_id  = 1:20,
    cnv        = c(0.80, 0.92, 1.08, 1.21, 1.45, 1.62, 1.83, 2.05, 2.24, 2.41,
                   2.63, 2.88, 3.12, 3.38, 3.65, 3.94, 4.21, 4.58, 4.89, 5.59)
  ),
  data.frame(
    population = "TET2",
    colony_id  = 1:20,
    cnv        = c(1.54, 1.78, 2.05, 2.31, 2.68, 3.02, 3.41, 3.85, 4.32, 4.80,
                   5.35, 5.96, 6.58, 7.21, 7.89, 8.60, 9.41, 10.3, 11.2, 12.56)
  )
)

# ═══════════════════════════════════════════════════════════════════════════════
# ### DATA ###  Panels g–h  DNA copy number during re-exposure passages
# columns: population, passage, condition (baseline / conc_A / conc_B / conc_C),
#          mean_cnv, sd_cnv
# ═══════════════════════════════════════════════════════════════════════════════
passage_levels <- c("baseline", "P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9", "P10")

df_reexpose_cnv <- bind_rows(
  data.frame(
    population = "TET1",
    passage    = factor(passage_levels, levels = passage_levels),
    condition  = c("baseline", rep("re-exposure", 10)),
    mean_cnv   = c(2.1, 4.8, 7.2, 10.5, 14.2, 17.8, 21.3, 24.9, 27.6, 29.8, 31.2),
    sd_cnv     = c(0.4, 0.8, 1.1, 1.6, 2.0, 2.3, 2.8, 3.1, 3.4, 3.6, 3.8)
  ),
  data.frame(
    population = "TET2",
    passage    = factor(passage_levels, levels = passage_levels),
    condition  = c("baseline", rep("re-exposure", 10)),
    mean_cnv   = c(6.3, 12.1, 19.5, 28.4, 37.9, 47.2, 56.8, 65.3, 72.1, 79.4, 85.6),
    sd_cnv     = c(1.2, 2.0, 2.9, 3.8, 4.6, 5.3, 6.1, 6.8, 7.3, 7.8, 8.2)
  )
)

# ═══════════════════════════════════════════════════════════════════════════════
# ### DATA ###  Panels i–j  Transcript levels during re-exposure (RT-qPCR)
# ═══════════════════════════════════════════════════════════════════════════════
df_reexpose_expr <- df_reexpose_cnv |>
  mutate(
    mean_expr = mean_cnv * runif(n(), 0.85, 1.15),
    sd_expr   = sd_cnv   * runif(n(), 0.85, 1.15)
  )

# ═══════════════════════════════════════════════════════════════════════════════
# ### DATA ###  Panel k  Kinetics: de novo amplification vs re-exposure
# columns: day (1–10), group ("de_novo" / "re_exposure"), mean_cnv, sd_cnv
# ═══════════════════════════════════════════════════════════════════════════════
df_kinetics <- bind_rows(
  data.frame(
    day      = 1:10,
    group    = "De novo (original evolution)",
    mean_cnv = c(1.1, 1.2, 1.4, 1.6, 4.2, 9.8, 17.3, 24.6, 31.2, 38.7),
    sd_cnv   = c(0.2, 0.2, 0.3, 0.3, 0.8, 1.4, 2.1, 2.8, 3.4, 4.0)
  ),
  data.frame(
    day      = 1:10,
    group    = "Re-exposure (evolved populations)",
    mean_cnv = c(4.8, 8.9, 14.2, 20.1, 26.3, 31.8, 36.4, 40.1, 43.2, 45.8),
    sd_cnv   = c(0.7, 1.2, 1.8, 2.3, 2.9, 3.3, 3.7, 4.0, 4.2, 4.4)
  )
)

# ═══════════════════════════════════════════════════════════════════════════════
# ── Panel builder helpers ─────────────────────────────────────────────────────
# ═══════════════════════════════════════════════════════════════════════════════

# Violin + dot (panels c–f)
make_violin <- function(df, pop, fill_col, ymax, ytitle,
                        show_xlab = TRUE, wgs_mean = NULL) {
  d <- filter(df, population == pop)
  p <- ggplot(d, aes(x = population, y = cnv)) +
    geom_violin(fill = fill_col, colour = NA, alpha = 0.45,
                trim = TRUE, scale = "width", width = 0.6) +
    geom_jitter(width = 0.08, size = 0.8, colour = pal["neutral_dark"],
                alpha = 0.75) +
    stat_summary(fun = mean, geom = "crossbar",
                 width = 0.35, linewidth = 0.4, colour = pal["neutral_dark"]) +
    scale_y_continuous(limits = c(0, ymax),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = ytitle) +
    theme(axis.text.x = if (show_xlab) element_text() else element_blank(),
          axis.ticks.x = if (show_xlab) element_line() else element_blank())
  if (!is.null(wgs_mean)) {
    p <- p + geom_hline(yintercept = wgs_mean, linetype = "dashed",
                        linewidth = 0.4, colour = pal["neutral_mid"])
  }
  p
}

# Grouped bar with error bars (panels g–j)
make_bar <- function(df, pop, y_col, sd_col, ytitle, ymax) {
  d <- filter(df, population == pop) |>
    mutate(
      fill_col = if_else(condition == "baseline",
                         pal["red_baseline"], pal["blue_drug"])
    )
  ggplot(d, aes(x = passage, y = .data[[y_col]], fill = condition)) +
    geom_col(width = 0.7, colour = NA) +
    geom_errorbar(aes(ymin = .data[[y_col]] - .data[[sd_col]],
                      ymax = .data[[y_col]] + .data[[sd_col]]),
                  width = 0.25, linewidth = 0.3) +
    scale_fill_manual(
      values = c("baseline" = pal["red_baseline"],
                 "re-exposure" = pal["blue_drug"]),
      labels = c("baseline" = "Drug-free baseline",
                 "re-exposure" = "Re-exposure"),
      name = NULL
    ) +
    scale_y_continuous(limits = c(0, ymax),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Passage", y = ytitle) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1, size = 5.5),
      legend.position = "none"
    )
}

# ═══════════════════════════════════════════════════════════════════════════════
# ── Build individual panels ───────────────────────────────────────────────────
# ═══════════════════════════════════════════════════════════════════════════════

# ── Panels a–b: schematics (text-only placeholders) ──────────────────────────
make_schematic <- function(label_top, label_bottom, fill_hi, fill_lo) {
  ggplot() +
    annotate("rect", xmin = 0.1, xmax = 0.9, ymin = 0.1, ymax = 0.9,
             fill = "white", colour = pal["neutral_light"], linewidth = 0.4) +
    annotate("text", x = 0.5, y = 0.7, label = label_top,
             size = 2.2, colour = pal["neutral_dark"],
             hjust = 0.5, fontface = "bold") +
    annotate("text", x = 0.5, y = 0.35, label = label_bottom,
             size = 2.0, colour = pal["neutral_mid"], hjust = 0.5) +
    # Mini CNV distribution bars
    annotate("rect", xmin = 0.20, xmax = 0.23, ymin = 0.1, ymax = 0.55,
             fill = fill_hi, colour = NA) +
    annotate("rect", xmin = 0.27, xmax = 0.30, ymin = 0.1, ymax = 0.75,
             fill = fill_hi, colour = NA) +
    annotate("rect", xmin = 0.34, xmax = 0.37, ymin = 0.1, ymax = 0.85,
             fill = fill_hi, colour = NA) +
    annotate("rect", xmin = 0.62, xmax = 0.65, ymin = 0.1, ymax = 0.35,
             fill = fill_lo, colour = NA) +
    annotate("rect", xmin = 0.69, xmax = 0.72, ymin = 0.1, ymax = 0.20,
             fill = fill_lo, colour = NA) +
    annotate("rect", xmin = 0.76, xmax = 0.79, ymin = 0.1, ymax = 0.15,
             fill = fill_lo, colour = NA) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void()
}

p_a <- make_schematic(
  "Under antibiotic selection",
  "CNV distribution shifts up\nHigh-copy subpopulations expand",
  fill_hi = pal["blue_drug"], fill_lo = pal["neutral_light"]
) + labs(title = NULL)

p_b <- make_schematic(
  "After drug withdrawal",
  "CNV distribution contracts\nResidual high-copy tail persists",
  fill_hi = pal["neutral_light"], fill_lo = pal["neutral_mid"]
) + labs(title = NULL)

# ── Panels c–d: active selection violin ──────────────────────────────────────
p_c <- make_violin(df_active, "TET1", pal["tet1"], ymax = 30,
                   ytitle = "Relative copy number",
                   wgs_mean = 30.74)

p_d <- make_violin(df_active, "TET2", pal["tet2"], ymax = 115,
                   ytitle = "Relative copy number",
                   wgs_mean = 75.96)

# ── Panels e–f: withdrawal violin ────────────────────────────────────────────
p_e <- make_violin(df_withdrawal, "TET1", pal["tet1"], ymax = 8,
                   ytitle = "Relative copy number (withdrawal)")

p_f <- make_violin(df_withdrawal, "TET2", pal["tet2"], ymax = 15,
                   ytitle = "Relative copy number (withdrawal)")

# ── Panels g–h: DNA CNV re-exposure bars ─────────────────────────────────────
p_g <- make_bar(df_reexpose_cnv, "TET1", "mean_cnv", "sd_cnv",
                "Relative copy number", ymax = 40)

p_h <- make_bar(df_reexpose_cnv, "TET2", "mean_cnv", "sd_cnv",
                "Relative copy number", ymax = 100)

# ── Panels i–j: transcript re-exposure bars ───────────────────────────────────
p_i <- make_bar(df_reexpose_expr, "TET1", "mean_expr", "sd_expr",
                "Relative expression", ymax = 40) +
  theme(legend.position = c(0.28, 0.88),
        legend.key.size = unit(2.5, "mm"))

p_j <- make_bar(df_reexpose_expr, "TET2", "mean_expr", "sd_expr",
                "Relative expression", ymax = 100)

# ── Panel k: kinetics hero ───────────────────────────────────────────────────
p_k <- ggplot(df_kinetics,
              aes(x = day, y = mean_cnv,
                  colour = group, fill = group)) +
  annotate("rect", xmin = 1, xmax = 4.5,
           ymin = -Inf, ymax = Inf,
           fill = pal["neutral_light"], alpha = 0.35) +
  annotate("text", x = 2.75, y = 43,
           label = "Rate-limiting\nphase", size = 2.0,
           colour = pal["neutral_mid"], hjust = 0.5) +
  geom_ribbon(aes(ymin = mean_cnv - sd_cnv,
                  ymax = mean_cnv + sd_cnv),
              alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.4, shape = 21, stroke = 0.4,
             fill = "white") +
  scale_colour_manual(values = c(
    "De novo (original evolution)"      = pal["denovo"],
    "Re-exposure (evolved populations)" = pal["reexpose"]
  )) +
  scale_fill_manual(values = c(
    "De novo (original evolution)"      = pal["denovo"],
    "Re-exposure (evolved populations)" = pal["reexpose"]
  )) +
  scale_x_continuous(breaks = 1:10, expand = expansion(mult = 0.02)) +
  scale_y_continuous(limits = c(0, 50),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Exposure cycle (day)", y = "Mean copy number",
       colour = NULL, fill = NULL) +
  theme(
    legend.position  = c(0.32, 0.85),
    legend.key.size  = unit(3, "mm"),
    legend.spacing.y = unit(1, "mm")
  )

# ═══════════════════════════════════════════════════════════════════════════════
# ── Assemble Fig. 4 ───────────────────────────────────────────────────────────
# Layout (183 mm wide):
#  Row 1: a | b | c | d        schematics + active-selection violins
#  Row 2: e | f | g | h        withdrawal violins + CNV re-exposure bars
#  Row 3: i | j | k (hero, 2×) transcript bars + kinetics
# ═══════════════════════════════════════════════════════════════════════════════
design <- "
AABBCCDD
EEFFGGHH
IIJJKKKK
"

fig4 <- p_a + p_b + p_c + p_d +
        p_e + p_f + p_g + p_h +
        p_i + p_j + p_k +
  plot_layout(design = design) +
  plot_annotation(
    tag_levels = "a",
    caption    = paste0(
      "Violin plots show kernel density; dots represent biologically ",
      "independent colonies (n = 20). Bars show mean ± s.d. (n ≥ 3 ",
      "biological replicates). Dashed lines in c–d indicate population-",
      "average CNV by WGS. Shaded band in k marks the rate-limiting phase ",
      "(cycles 1–4) of de novo amplification."
    ),
    theme = theme(
      plot.caption = element_text(size = 5.5, colour = pal["neutral_mid"],
                                  margin = margin(t = 4)),
      plot.tag     = element_text(size = 8, face = "bold")
    )
  ) &
  theme(plot.margin = margin(2, 2, 2, 2))

# ── Export ────────────────────────────────────────────────────────────────────
out <- "/home/user/XinyuUva/fig4_polished"

save_pub_r(fig4, out, width_mm = 183, height_mm = 200)
message("Done. Replace ### DATA ### blocks with your actual measurements.")
