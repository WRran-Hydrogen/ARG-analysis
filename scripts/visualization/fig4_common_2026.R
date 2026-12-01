# ==============================================================================
# Shared helpers for Fig. 4 and FigS_Structure_Tests; source() after sbl_palette_2026.R.
# Text sizes are set for a 183 mm wide figure: nothing below 6 pt.
# ==============================================================================

theme_fig4 <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
        panel.border = element_rect(linewidth = 0.4, colour = "grey40"),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 6.2, colour = "grey15"),
        axis.title = element_text(size = 6.8),
        strip.background = element_rect(fill = "grey92", colour = "grey50", linewidth = 0.35),
        strip.text = element_text(size = 6.3, face = "bold", margin = margin(1.5, 2, 1.5, 2)),
        legend.key.size = unit(2.6, "mm"),
        legend.text = element_text(size = 6.2),
        legend.title = element_text(size = 6.4, face = "bold"),
        plot.title = element_text(size = 7.4, face = "bold", margin = margin(b = 1)),
        plot.subtitle = element_text(size = 6.2, colour = "grey28", margin = margin(b = 2), lineheight = 0.95),
        plot.tag = element_text(size = 11, face = "bold"))

load_png_panel <- function(path, title = NULL, subtitle = NULL, pad_frac = 0.02) {
  img <- png::readPNG(path)
  rgb_sum <- img[, , 1] + img[, , 2] + img[, , 3]
  non_white <- which(rgb_sum < 2.97, arr.ind = TRUE)
  if (nrow(non_white) > 0) {
    h <- nrow(img); w <- ncol(img)
    r0 <- max(1, min(non_white[, 1]) - round(h * pad_frac)); r1 <- min(h, max(non_white[, 1]) + round(h * pad_frac))
    c0 <- max(1, min(non_white[, 2]) - round(w * pad_frac)); c1 <- min(w, max(non_white[, 2]) + round(w * pad_frac))
    img <- img[r0:r1, c0:c1, , drop = FALSE]
  }
  grob <- grid::rasterGrob(img, interpolate = TRUE, width = unit(1, "npc"), height = unit(1, "npc"))
  p <- ggplot() +
    annotation_custom(grob, xmin = 0, xmax = 1, ymin = 0, ymax = 1) +
    coord_fixed(ratio = nrow(img) / ncol(img), xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(panel.background = element_rect(fill = "white", colour = "grey75", linewidth = 0.35),
          plot.title = element_text(size = 6.8, face = "bold", hjust = 0.5, margin = margin(b = 1)),
          plot.subtitle = element_text(size = 6.2, colour = "grey30", hjust = 0.5, margin = margin(b = 1.5),
                                       lineheight = 0.95),
          plot.margin = margin(2, 3, 2, 3))
  if (!is.null(title))    p <- p + labs(title = title)
  if (!is.null(subtitle)) p <- p + labs(subtitle = subtitle)
  p
}

wrap_tagged <- function(inner_plot, tag_label) {
  wrap_elements(full = inner_plot) +
    labs(tag = tag_label) +
    theme(plot.tag = element_text(size = 11, face = "bold", hjust = 0, vjust = 1),
          plot.tag.position = c(0.002, 0.995),
          plot.margin = margin(1, 2, 1, 2))
}

save_fig <- function(fig, stem, h, w = 183) {
  ggsave(paste0(stem, ".pdf"), fig, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), fig, width = w, height = h, units = "mm", dpi = 300)
  ggsave(paste0(stem, ".tiff"), fig, width = w, height = h, units = "mm", dpi = 300, compression = "lzw")
  cat("Written:", stem, "{.pdf,.png,.tiff}\n")
}

# ---- residue composition bars (Fig. 4B) ----------------------------------------
CHEM_COLS <- c("Basic" = "#2166AC", "Hydroxyl" = "#4DAF4A", "Glycine" = "#7CCBDD", "Hydrophobic" = "#C26A1B",
               "Acidic" = "#B2182B", "Amide" = "#762A83", "Proline" = "#E6AB02", "Other" = "#969696",
               "Gap" = "#E3E3E3")

parse_comp <- function(comp) {
  parts <- strsplit(comp, ";")[[1]]
  setNames(as.integer(sub(".*:", "", parts)), sub(":.*", "", parts))
}

top2_label <- function(comp) {
  v <- parse_comp(comp)
  v <- sort(v, decreasing = TRUE)
  names(v)[names(v) == "-"] <- "gap"
  lab <- paste(sprintf("%s%d", names(v), v)[seq_len(min(2, length(v)))], collapse = "/")
  if (nchar(lab) > 7) lab <- sprintf("%s%d", names(v)[1], v[1])  # large groups: top residue only
  lab
}

# pool tip states into groups: per group x column, summed residue counts and chemistry proportions
pool_composition <- function(df, grp) {
  grp <- rlang::enquo(grp)
  comp <- df %>%
    distinct(!!grp, state, hmm_col, n_tips, composition) %>%
    group_by(!!grp, hmm_col) %>%
    summarise(n_tips = sum(n_tips),
              composition = {
                v <- unlist(lapply(composition, parse_comp))
                v <- tapply(v, names(v), sum)
                v <- sort(v, decreasing = TRUE)
                paste(sprintf("%s:%d", names(v), v), collapse = ";")
              }, .groups = "drop")
  chem <- df %>%
    group_by(!!grp, hmm_col, chem_class) %>%
    summarise(count = sum(count), .groups = "drop_last") %>%
    mutate(proportion = count / sum(count)) %>%
    ungroup()
  inner_join(chem, comp, by = c(rlang::as_name(grp), "hmm_col"))
}

composition_plot <- function(d, row_levels, col_labels, title, subtitle) {
  d <- d %>%
    mutate(row_lab = factor(row_lab, levels = row_levels),
           col_lab = factor(col_labels[as.character(hmm_col)], levels = col_labels),
           chem_class = factor(chem_class, levels = names(CHEM_COLS)))
  lbl <- d %>% distinct(row_lab, col_lab, composition) %>%
    mutate(lbl = vapply(composition, top2_label, ""))
  ggplot(d, aes(proportion, row_lab, fill = chem_class)) +
    geom_col(width = 0.74, colour = "white", linewidth = 0.15, show.legend = TRUE) +
    geom_label(data = lbl, aes(x = 0.5, y = row_lab, label = lbl), inherit.aes = FALSE,
               size = 2.05, colour = "grey5", fill = alpha("white", 0.72), linewidth = 0,
               label.padding = unit(0.35, "mm"), label.r = unit(0.3, "mm")) +
    facet_grid(. ~ col_lab) +
    scale_fill_manual(values = CHEM_COLS, name = "Residue class", drop = FALSE) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", ".5", "1"), expand = c(0, 0)) +
    labs(x = "Proportion of tips", y = NULL, title = title, subtitle = subtitle) +
    guides(fill = guide_legend(nrow = 1)) +
    theme_fig4 +
    theme(panel.grid.major = element_blank(), panel.spacing.x = unit(2.6, "mm"))
}
