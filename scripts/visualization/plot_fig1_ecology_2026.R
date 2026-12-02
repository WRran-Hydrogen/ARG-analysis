#!/usr/bin/env Rscript
# ==============================================================================
# Figure 1 - global distribution, viral-lineage stratification, habitat
# associations and verified hydrolytic ARG repertoire (main-text families
# PF00144, PF00905, PF13354; PF00768 is reported in the supplement).
#
#   A  Global sampling sites of SBL-carrying UViGs (IMG/VR v4.1 + MOSAiC),
#      shape = Pfam family, colour = grouped habitat (HABG_COL), size = sample
#      count; black outline marks sites with a verified hydrolytic SBL.
#   B  Climate-zone site prevalence (positive / total sites, Wilson 95% CI,
#      BH-adjusted Fisher exact tests).
#   C  Two-step classification of curated viral SBLs. Step 1 (function screen, bottom bar):
#        verified hydrolytic = CARD identity >= 40 %, coverage >= 70 % and an intact catalytic
#        triad; no verified hydrolytic SBL carries a non-SBL co-domain, so the steps do not overlap.
#        Step 2: architecture classes of the non-hydrolytic SBLs (bracketed rows), stratified by
#        viral phylum where testable. "Tier" is reserved for viral-origin confidence.
#        row labels  "seqs / UViGs (HC)": curated sequences, all UViGs carrying them, and the HC UViGs
#               among those (Architecture_Viral_Lineage_Stratification_2026.tsv). Class rows (hydrolytic,
#               virion, envelope-binding, complete PBP) count the whole class across viral phyla
#               (<class>__All strata), matching the class table; All SBL / SBL-only rows are per phylum.
#        left   bubbles = curated sequences per Pfam family (all IMG/VR confidence levels);
#               100%-stacked viral lineage of the HC UViGs
#               (Caudoviricetes free/provirus, Megaviricetes, Hofneiviricota/other)
#        middle log2 habitat enrichment of HC UViGs against phylum background;
#               stars require BH q < 0.05 at both UViG and metagenome levels;
#               'x' marks significant zero-observation depletion (both levels)
#        right  representative domain architectures to scale; "(family, n)" = sequences with that exact
#               architecture; single-domain tracks show the title only. Verified hydrolytic SBLs of
#               families without a track are noted ("+1 PF00144 Class C, not shown"). The
#               Nucleocytoviricota note is computed from the HC UViGs of the Nucleocytoviricota strata.
#        bottom function screen (Step 1) over all curated sequences.
#   D  Habitat -> Viral lineage -> Predicted host flows (n = 3,345 main UViGs).
#   E  Verified hydrolytic SBL repertoire (n = rows of Hydrolytic_SBL_Profile_2026.tsv, 154) by CARD
#      enzyme family (YRC shown as Class C; the rest pooled as "Other Class A (k families)"),
#      grouped habitat and primary host phylum.
#
# Output: figures/main_2026/Fig1_Global_Distribution_and_Habitat.{pdf,png,tiff}
# Usage:  Rscript scripts/visualization/plot_fig1_ecology_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(sf)
  library(maps); library(ggforce); library(patchwork); library(scales)
})
sf_use_s2(FALSE)

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
ECO <- file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology")
OUT <- file.path(BASE, "figures", "main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(script_dir, "sbl_palette_2026.R"))  # STATE_COL, HAB_GROUP, HABG_COL, VLIN_COL, ENR_HIGH, ENR_LOW

HOST_COL <- c(
  "Bacillota" = "#5C6BC0", "Actinobacteriota" = "#C0CA33", "Bacteroidota" = "#E57373",
  "Pseudomonadota" = "#00897B", "Cyanobacteriota" = "#00E676", "Other bacteria" = "#8E24AA",
  "Eukaryotic (unassigned)" = "#F6E0A0", "Unassigned host" = "#CFD8DC"
)
FAM_LAB <- c("PF00144" = "PF00144 (β-lactamase)", "PF00905" = "PF00905 (Transpeptidase)",
             "PF13354" = "PF13354 (β-lactamase2)")
FAM_SHORT <- c("PF00144" = "PF00144", "PF00905" = "PF00905", "PF13354" = "PF13354")
FAM_SHAPE_FILL <- c("PF00144" = 24, "PF00905" = 21, "PF13354" = 22)
ZONES <- c("Tropical", "Temperate", "Polar")

theme_fig <- theme_bw(base_size = 8.5) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = "grey50", linewidth = 0.35),
        strip.text = element_text(size = 6.8, face = "bold", margin = margin(2, 3, 2, 3)),
        legend.key.size = unit(2.8, "mm"),
        legend.text = element_text(size = 6.0),
        legend.title = element_text(size = 6.6, face = "bold"),
        plot.tag = element_text(size = 12, face = "bold"))

# ---- A: Global map with grouped habitats and unified bottom legend ----------------------------------------
geo <- read_tsv(file.path(ECO, "Sample_Geography_2026.tsv"), col_types = cols(.default = "c"), progress = FALSE) %>%
  mutate(across(c(latitude, longitude), as.numeric), across(starts_with("n_"), as.integer))
pos <- geo %>% filter(!is.na(latitude)) %>%
  pivot_longer(c(n_PF00144, n_PF00905, n_PF13354), names_to = "family", values_to = "n", names_prefix = "n_") %>%
  filter(n > 0) %>%
  mutate(n_hyd = case_when(family == "PF00144" ~ n_hyd_PF00144, family == "PF00905" ~ n_hyd_PF00905,
                           TRUE ~ n_hyd_PF13354))
site_pts <- pos %>%
  mutate(hab_grp = unname(HAB_GROUP[habitat])) %>%
  mutate(hab_grp = ifelse(is.na(hab_grp), "Unclassified", hab_grp)) %>%
  group_by(site_id, family) %>%
  summarise(latitude = mean(latitude), longitude = mean(longitude), n_samples = n(),
            hydrolytic = any(n_hyd > 0),
            hab_grp = names(sort(table(hab_grp), decreasing = TRUE))[1], .groups = "drop") %>%
  mutate(hab_grp = factor(hab_grp, levels = names(HABG_COL)),
         family = factor(family, levels = names(FAM_LAB)),
         outline = factor(ifelse(hydrolytic, "Verified hydrolytic SBL", "Homologs only"),
                          levels = c("Verified hydrolytic SBL", "Homologs only"))) %>%
  arrange(hydrolytic)

robin <- "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"
world <- st_as_sf(maps::map("world", fill = TRUE, plot = FALSE, wrap = c(-180, 180))) %>%
  st_make_valid() %>% st_transform(robin)
edge <- seq(-180, 180, 1)
outline <- st_sfc(st_polygon(list(cbind(
  c(rep(-180, 181), edge, rep(180, 181), rev(edge)),
  c(seq(-90, 90), rep(90, length(edge)), seq(90, -90), rep(-90, length(edge)))))), crs = 4326) %>%
  st_transform(robin)
lat_lines <- lapply(c(23.44, -23.44, 66.56, -66.56), function(l)
  st_linestring(cbind(seq(-180, 180, 1), l))) %>% st_sfc(crs = 4326) %>% st_transform(robin)
pts <- st_as_sf(site_pts, coords = c("longitude", "latitude"), crs = 4326) %>% st_transform(robin)

pA <- ggplot() +
  geom_sf(data = outline, fill = "white", colour = "grey35", linewidth = 0.3) +
  geom_sf(data = world, fill = "grey74", colour = NA) +
  geom_sf(data = lat_lines, linetype = "dashed", linewidth = 0.22, colour = "grey35") +
  geom_sf(data = filter(pts, !hydrolytic), aes(shape = family, fill = hab_grp, size = n_samples),
          colour = "grey30", stroke = 0.14, alpha = 0.85) +
  geom_sf(data = filter(pts, hydrolytic), aes(shape = family, fill = hab_grp, size = n_samples, colour = outline),
          stroke = 0.65, alpha = 0.96) +
  scale_shape_manual(values = FAM_SHAPE_FILL, labels = FAM_SHORT, name = "Pfam family") +
  scale_fill_manual(values = HABG_COL, drop = TRUE, name = "Habitat (grouped)",
                    labels = function(x) sub("Other environmental", "Other env.", sub("Other host-associated", "Other host-assoc.", x))) +
  scale_colour_manual(values = c("Verified hydrolytic SBL" = "black"), name = "Outline",
                      labels = c("Verified hydrolytic SBL" = "Hydrolytic SBL")) +
  scale_size(range = c(1.15, 3.6), breaks = c(1, 5, 15), name = "Samples") +
  coord_sf(crs = robin, xlim = st_bbox(outline)[c(1, 3)] * 1.005, ylim = st_bbox(outline)[c(2, 4)] * 1.01,
           expand = FALSE, datum = NA) +
  guides(
    shape = guide_legend(override.aes = list(size = 2.2, fill = "grey45", colour = "grey25", stroke = 0.3),
                         ncol = 1, order = 1),
    colour = guide_legend(override.aes = list(shape = 22, size = 2.2, fill = "grey85", stroke = 0.7),
                          ncol = 1, order = 2),
    size = guide_legend(override.aes = list(shape = 21, fill = "grey55", colour = "grey25", stroke = 0.25),
                        ncol = 1, order = 3),
    fill = guide_legend(override.aes = list(shape = 22, size = 2.2, colour = "grey30", stroke = 0.2),
                        nrow = 4, order = 4)
  ) +
  theme_void(base_size = 8.5) +
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.title.position = "top",
        legend.key.size = unit(2.5, "mm"),
        legend.text = element_text(size = 5.6),
        legend.title = element_text(size = 6.2, face = "bold"),
        legend.box.spacing = unit(0.8, "mm"),
        legend.spacing.x = unit(1.0, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 12, face = "bold"),
        plot.margin = margin(2, 2, 1, 2))

# ---- B: Climate-zone site prevalence (stacked vertically beside the map) ----------------------------------
prev <- read_tsv(file.path(ECO, "Climate_Zone_Prevalence_2026.tsv"), show_col_types = FALSE) %>%
  filter(scope == "IMGVR_plus_MOSAiC", unit == "site", family %in% names(FAM_LAB)) %>%
  mutate(family = factor(family, levels = names(FAM_LAB), labels = FAM_LAB),
         cnt_lab = sprintf("%d/%d", positive, total),
         climate_zone = factor(climate_zone, levels = ZONES))
stars_fn <- function(q) ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", "ns")))
brk <- prev %>% group_by(family) %>% summarise(top = max(ci95_high), .groups = "drop") %>%
  left_join(prev %>% filter(climate_zone == "Tropical") %>%
              transmute(family, q_TT = BH_q_vs_Temperate, q_TP = BH_q_vs_Polar), by = "family") %>%
  left_join(prev %>% filter(climate_zone == "Temperate") %>% transmute(family, q_MP = BH_q_vs_Polar), by = "family")
brk_long <- bind_rows(
  brk %>% transmute(family, x1 = 1, x2 = 2, y = top * 1.24, lab = stars_fn(q_TT)),
  brk %>% transmute(family, x1 = 2, x2 = 3, y = top * 1.24, lab = stars_fn(q_MP)),
  brk %>% transmute(family, x1 = 1, x2 = 3, y = top * 1.44, lab = stars_fn(q_TP))
)

pB <- ggplot(prev, aes(climate_zone, prevalence)) +
  geom_errorbar(aes(ymin = ci95_low, ymax = ci95_high), width = 0.16, linewidth = 0.38, colour = "grey25") +
  geom_point(size = 1.8, colour = "#1F3B5C") +
  geom_text(aes(y = ci95_high, label = cnt_lab), vjust = -0.35, size = 1.85, colour = "grey25") +
  geom_segment(data = brk_long, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.28) +
  geom_text(data = brk_long, aes(x = (x1 + x2) / 2, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.22, size = 2.15, fontface = ifelse(brk_long$lab == "ns", "plain", "bold")) +
  facet_wrap(~family, ncol = 1, scales = "free_y") +
  scale_y_continuous(labels = label_percent(accuracy = 0.1), limits = c(0, NA),
                     expand = expansion(mult = c(0.03, 0.24))) +
  labs(x = NULL, y = "Positive site prevalence (Wilson 95% CI)") +
  theme_fig +
  theme(axis.text.x = element_text(size = 6.6, face = "bold"),
        axis.text.y = element_text(size = 6.0),
        axis.title.y = element_text(size = 6.8),
        panel.spacing.y = unit(2.2, "mm"),
        plot.margin = margin(2, 3, 2, 2))

# ---- C: Viral-lineage-stratified architecture enrichment + domain architectures ---------------------------
strat <- read_tsv(file.path(ECO, "Architecture_Viral_Lineage_Stratification_2026.tsv"), show_col_types = FALSE)

# 8 focal rows: Uroviricota + Nucleocytoviricota strata where testable
ROW_SPEC <- tribble(
  ~row_id,                           ~state_group,           ~heat_phylum,        ~state_key,             ~label_main,                                  ~hc_expected, ~detail,
  "All_SBL__Uroviricota",            "All_SBL",              "Uroviricota",       "All_SBL",              "All SBL — Uroviricota",                      1383L, "",
  "All_SBL__Nucleocytoviricota",     "All_SBL",              "Nucleocytoviricota","All_SBL_Nuc",          "All SBL — Nucleocytoviricota",               46L,   "Megaviricetes",
  "Hydrolytic__All",                 "Hydrolytic",           "Uroviricota",       "Hydrolytic",           "Verified hydrolytic (CARD-anchored)",        129L,  "127 Uro. + 2 Hof.",
  "Virion_fusion__Uroviricota",      "Virion_fusion",        "Uroviricota",       "Virion_fusion",        "Virion fusion",                              632L,  "100% Uro.",
  "Surface_lysis_fusion__Uroviricota","Surface_lysis_fusion","Uroviricota",       "Surface_lysis_fusion", "Envelope-binding / lytic fusion",            70L,   "100% Uro.",
  "Complete_PBP__All",               "Complete_PBP",         "Uroviricota",       "Complete_PBP",         "Complete PBP",                               106L,  "102 Uro. + 4 Hof.",
  "SBL_only__Uroviricota",           "SBL_only",             "Uroviricota",       "SBL_only",             "Single-domain, unverified — Uroviricota",    437L,  "",
  "SBL_only__Nucleocytoviricota",    "SBL_only",             "Nucleocytoviricota","SBL_only_Nuc",         "Single-domain, unverified — Nucleocytoviricota", 44L,   "Megaviricetes"
)
NR <- nrow(ROW_SPEC)
# counts: phylum-specific rows (All SBL, single-domain) use their phylum stratum; class rows count every sequence of
# the class whatever its viral phylum (__All stratum), so they match the class table (Fig. 2D); the heatmap stays on
# heat_phylum
ROW_SPEC <- ROW_SPEC %>% mutate(y = NR + 1 - row_number(),
                                count_id = ifelse(state_group %in% c("All_SBL", "SBL_only"), row_id,
                                                  paste0(state_group, "__All"))) %>%
  left_join(strat %>% rename(count_id = row_id), by = "count_id")
stopifnot(!anyNA(ROW_SPEC$n_seq_total))
# lineage detail of class rows from the HC UViG composition
hc_detail <- with(ROW_SPEC, {
  uro <- n_hc_free + n_hc_provirus; oth <- n_uvig_hc - uro
  ifelse(oth == 0, "100% Uro.",
         sprintf("%s Uro. + %s %s", comma(uro), comma(oth), ifelse(n_hc_hofneiviricota == oth, "Hof.", "other")))
})
old_detail <- ROW_SPEC$detail
ROW_SPEC$detail <- ifelse(ROW_SPEC$count_id == ROW_SPEC$row_id & ROW_SPEC$state_group %in% c("All_SBL", "SBL_only"),
                          ROW_SPEC$detail, hc_detail)
stopifnot(identical(ROW_SPEC$detail, old_detail))
# row labels: curated sequences (all IMG/VR confidence levels, = bubbles) / their UViGs (HC UViGs = heatmap and
# lineage bars); HC counts checked against the values the figure was built with
stopifnot(identical(as.integer(ROW_SPEC$n_uvig_hc), ROW_SPEC$hc_expected),
          all(ROW_SPEC$n_seq_total == ROW_SPEC$n_seq_PF00144 + ROW_SPEC$n_seq_PF00905 + ROW_SPEC$n_seq_PF13354))
ROW_SPEC <- ROW_SPEC %>%
  mutate(label_sub = sprintf("%s seqs / %s UViGs (%s HC%s)", comma(n_seq_total), comma(n_uvig_all), comma(n_uvig_hc),
                             ifelse(detail == "", "", paste0("; ", detail))))

ROW_COL <- c(
  "All_SBL" = "grey35", "All_SBL_Nuc" = "#E6AB02",
  "Hydrolytic" = STATE_COL[["Hydrolytic"]],
  "Virion_fusion" = STATE_COL[["Virion_fusion"]],
  "Surface_lysis_fusion" = STATE_COL[["Surface_lysis_fusion"]],
  "Complete_PBP" = STATE_COL[["Complete_PBP"]],
  "SBL_only" = STATE_COL[["SBL_only"]],
  "SBL_only_Nuc" = "#E6AB02"
)

# Representative domain architectures (including OXA PF00905 and Uroviricota vs Nucleocytoviricota SBL_only)
COLLAPSE <- c("Verified hydrolytic SBL" = "Hydrolytic", "Virion structure" = "Virion_fusion",
              "Lysis / peptidoglycan hydrolysis" = "Surface_lysis_fusion", "Cell-surface binding" = "Surface_lysis_fusion",
              "Cell-wall synthesis (PBP)" = "Complete_PBP", "SBL domain only" = "SBL_only",
              "Signalling / sensor" = "Other", "Other fusion" = "Other")

flows_phylum <- read_tsv(file.path(ECO, "Habitat_ViralPhylum_Host_Flows_2026.tsv"), show_col_types = FALSE)
info_cat <- read_tsv(file.path(BASE, "results", "reanalysis_2026", "01_curation_and_context", "Final_Viral_SBL_Catalog.tsv"),
                     show_col_types = FALSE, col_select = c(uid, seq_len, card_pident)) %>% distinct(uid, .keep_all = TRUE)
vt_map <- read_tsv(file.path(ECO, "asr_architecture", "Viral_Tip_Annotation_2026.tsv"), show_col_types = FALSE) %>%
  select(tip, virus_type) %>% distinct()

# Map every curated sequence's UViG to viral_phylum via Final_Viral_SBL_Catalog + Phase2/information via habitat_enrichment output
# Use the same Viral_Tip / Sample_Geography / Neighborhoods lookup via Python-exported Viral_SBL_Architecture_Classes_2026.tsv
# plus simple Megaviricetes detection (GVMAG or information in Phase2)
vlin_map <- read_tsv(file.path(ECO, "UViG_Viral_Lineage_Map_2026.tsv"), show_col_types = FALSE) %>%
  distinct(uvig, .keep_all = TRUE)

arch_seq <- read_tsv(file.path(ECO, "Viral_SBL_Architecture_Classes_2026.tsv"), show_col_types = FALSE) %>%
  filter(main_text) %>%
  mutate(uvig = sub("\\|.*", "", uid)) %>%
  left_join(info_cat, by = "uid") %>%
  left_join(vlin_map, by = "uvig") %>%
  mutate(is_mega = viral_phylum == "Nucleocytoviricota",
         is_uro = viral_phylum == "Uroviricota",
         sig = vapply(strsplit(domain_architecture, "+", fixed = TRUE), function(p)
           paste(sub("\\(.*", "", sub("^PF\\d+:", "", p)), collapse = "+"), ""))

# Step 1 function screen across all curated main-text SBLs
screen <- arch_seq %>%
  mutate(cat = case_when(architecture_class == "Verified hydrolytic SBL" ~ "verified",
                         coalesce(card_pident, 0) > 0 ~ "card_similar", TRUE ~ "no_card")) %>%
  count(cat) %>% { setNames(.$n, .$cat) }
screen <- screen[c("verified", "card_similar", "no_card")]; screen[is.na(screen)] <- 0L
stopifnot(sum(screen) == nrow(arch_seq),
          !any(arch_seq$architecture_class == "Verified hydrolytic SBL" & !is.na(arch_seq$co_domains)))

REPS <- tribble(
  ~row_id,                           ~family,   ~class,                             ~sig,                                        ~phylum_filter, ~title,
  "Hydrolytic__All",                 "PF13354", "Verified hydrolytic SBL",          "Beta-lactamase2",                           "all",        "Free-standing Class A SBL",
  "Hydrolytic__All",                 "PF00905", "Verified hydrolytic SBL",          "Transpeptidase",                            "all",        "OXA Class D SBL",
  "Virion_fusion__Uroviricota",      "PF00144", "Virion structure",                 "Phage_spike_CBM+Gly_rich_2+Beta-lactamase", "all",        "Tail spike",
  "Virion_fusion__Uroviricota",      "PF00144", "Virion structure",                 "Beta-lactamase+Phage_tail_CBM",             "all",        "Tail fibre",
  "Virion_fusion__Uroviricota",      "PF13354", "Virion structure",                 "TMP_3+Endolysin+Beta-lactamase2",           "all",        "Tape measure",
  "Surface_lysis_fusion__Uroviricota","PF00144","Cell-surface binding",             "SLH+Beta-lactamase",                        "all",        "S-layer anchored",
  "Surface_lysis_fusion__Uroviricota","PF13354","Lysis / peptidoglycan hydrolysis", "VanY+Beta-lactamase2",                      "all",        "VanY fusion",
  "Complete_PBP__All",               "PF00905", "Cell-wall synthesis (PBP)",        "Transgly+Transpeptidase",                   "all",        "Class A PBP",
  "Complete_PBP__All",               "PF00905", "Cell-wall synthesis (PBP)",        "Transgly+Transpeptidase+PASTA",             "all",        "Class A PBP + PASTA",
  "SBL_only__Uroviricota",           "PF00144", "SBL domain only",                  "Beta-lactamase",                            "uro",        "Phage SBL alone",
  "SBL_only__Nucleocytoviricota",    "PF00144", "SBL domain only",                  "Beta-lactamase",                            "mega",       "Giant-virus SBL alone"
)
DOM_LAB <- c("Beta-lactamase" = "SBL", "Beta-lactamase2" = "SBL", "Transpeptidase" = "SBL",
             "Phage_spike_CBM" = "CBM", "Gly_rich_2" = "G", "Phage_tail_CBM" = "CBM", "TMP_3" = "TMP",
             "Endolysin" = "Lys", "SLH" = "SLH", "VanY" = "VanY", "Transgly" = "TG", "PASTA" = "P")

rep_dom <- bind_rows(lapply(seq_len(nrow(REPS)), function(i) {
  r <- REPS[i, ]
  s <- filter(arch_seq, family == r$family, architecture_class == r$class, sig == r$sig)
  if (r$phylum_filter == "mega") s <- filter(s, is_mega)
  if (r$phylum_filter == "uro") s <- filter(s, is_uro)
  stopifnot(nrow(s) > 0)
  parts <- strsplit(s$domain_architecture, "+", fixed = TRUE)
  co <- lapply(seq_along(parts[[1]]), function(j) {
    pj <- vapply(parts, `[`, "", j)
    m <- regmatches(pj, regexec("^PF\\d+:([^()]+)\\((\\d+)-(\\d+)\\)", pj))
    tibble(dom = m[[1]][2], start = median(as.numeric(vapply(m, `[`, "", 3))),
           end = median(as.numeric(vapply(m, `[`, "", 4))))
  })
  bind_rows(co) %>%
    mutate(row = i, row_id = r$row_id, len = median(s$seq_len), n = nrow(s),
           family = r$family, class = r$class, title = r$title)
})) %>%
  mutate(state = COLLAPSE[class],
         role = case_when(dom %in% c("Beta-lactamase", "Beta-lactamase2", "Transpeptidase") ~ "sbl",
                          dom == "Gly_rich_2" ~ "linker", TRUE ~ "partner"),
         fill = case_when(role == "sbl" & state == "Hydrolytic" ~ STATE_COL[["Hydrolytic"]],
                          role == "sbl" & row_id == "SBL_only__Nucleocytoviricota" ~ "#E6AB02",
                          role == "sbl" ~ "#525252",
                          role == "linker" ~ "#E6E6E6",
                          TRUE ~ STATE_COL[[state[1]]]),
         txt = ifelse(role == "linker" | (role == "sbl" & row_id == "SBL_only__Nucleocytoviricota"), "grey15", "white"),
         lab = DOM_LAB[dom])

# Correct per-row fill for partner vs sbl
rep_dom <- rep_dom %>%
  mutate(fill = case_when(role == "sbl" & state == "Hydrolytic" ~ STATE_COL["Hydrolytic"],
                          role == "sbl" & row_id == "SBL_only__Nucleocytoviricota" ~ "#E6AB02",
                          role == "sbl" ~ "#525252",
                          role == "linker" ~ "#E6E6E6",
                          TRUE ~ unname(STATE_COL[state])))
stopifnot(!anyNA(rep_dom$lab))

rep_dom <- rep_dom %>% group_by(row) %>% arrange(start, .by_group = TRUE) %>%
  mutate(end = pmin(end, lead(start, default = Inf) - 1)) %>% ungroup()

GAP_MAX <- 240
squeeze <- function(d) {
  len <- d$len[1]
  knots <- sort(unique(c(1, d$start, d$end, len)))
  in_dom <- vapply(seq_len(length(knots) - 1), function(i)
    any(d$start <= knots[i] & d$end >= knots[i + 1]), logical(1))
  w <- diff(knots); w_disp <- ifelse(!in_dom & w > GAP_MAX, GAP_MAX, w)
  disp <- c(0, cumsum(w_disp))
  brk <- (knots[-1] + knots[-length(knots)]) / 2
  list(map = function(x) approx(knots, disp, xout = x)$y, len_disp = max(disp),
       breaks = approx(knots, disp, xout = brk[!in_dom & w > GAP_MAX])$y)
}
sq <- lapply(split(rep_dom, rep_dom$row), squeeze)
rep_dom <- rep_dom %>% group_by(row) %>%
  mutate(xs = sq[[as.character(row[1])]]$map(start), xe = sq[[as.character(row[1])]]$map(end)) %>% ungroup()

SHOWN <- c("Digestive", "Respiratory", "Other host-associated", "Plants", "Microbial", "Freshwater", "Marine",
           "Thermal", "Soil", "Bioreactor", "Wastewater", "Solid waste")
FX <- c(0.78, 1.78, 2.78)       # family bubble columns
VX <- 4.02; VW <- 1.10          # viral lineage stacked bar center & width
HX0 <- 5.32                     # first heatmap column
X0 <- HX0 + length(SHOWN) + 0.16
X_W <- 5.2

senr <- read_tsv(file.path(ECO, "Habitat_Enrichment_By_Architecture_State_2026.tsv"), show_col_types = FALSE) %>%
  filter(comparison == "vs_background", habitat %in% SHOWN)

enr <- ROW_SPEC %>% select(row_id, group = state_group, viral_phylum = heat_phylum, y) %>%
  inner_join(senr %>% filter(unit == "UViG"), by = c("group", "viral_phylum")) %>%
  left_join(senr %>% filter(unit == "metagenome") %>%
              select(group, viral_phylum, habitat, q_mg = BH_q),
            by = c("group", "viral_phylum", "habitat")) %>%
  mutate(
    q = pmax(BH_q, q_mg, na.rm = FALSE),
    stars = case_when(is.na(q) ~ "", q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ ""),
    zero_obs = sbl_uvig_in_habitat == 0 & background_uvig_in_habitat > 0,
    sig_zero = zero_obs & !is.na(q) & q < 0.05,
    # Haldane-Anscombe corrected log2 ratio when a=0 so minor 0/2 expectations are pale, not -6!
    ha_log2 = ifelse(zero_obs, log2(0.5 / (expected_sbl_uvig_in_habitat + 0.5)), log2_enrichment),
    val = case_when(background_uvig_in_habitat == 0 ~ NA_real_,
                    TRUE ~ pmax(pmin(ha_log2, 6), -6)),
    x = HX0 + match(habitat, SHOWN) - 1,
    txt_col = ifelse(!is.na(val) & abs(val) > 3.2, "white", "grey15")
  )

row_key <- ROW_SPEC %>%
  mutate(lab = sprintf("%s\n%s", label_main, label_sub), col = ROW_COL[state_key])

# Bubbles for PF00144, PF00905, PF13354
bub <- ROW_SPEC %>%
  select(row_id, y, state_key, PF00144 = n_seq_PF00144, PF00905 = n_seq_PF00905, PF13354 = n_seq_PF13354) %>%
  pivot_longer(c(PF00144, PF00905, PF13354), names_to = "family", values_to = "n") %>%
  filter(n > 0) %>%
  mutate(x = FX[match(family, names(FAM_LAB))],
         col = ROW_COL[state_key],
         pt_sz = pmax(1.75, sqrt(n / max(n)) * 5.8),
         big = n >= 250,
         txt = ifelse(state_key %in% c("SBL_only", "SBL_only_Nuc", "All_SBL_Nuc"), "grey10", "white"))

# 100%-stacked viral lineage bars per row (HC UViGs)
vbar <- ROW_SPEC %>%
  select(row_id, y,
         `Caudoviricetes, free` = n_hc_free,
         `Caudoviricetes, provirus` = n_hc_provirus,
         `Megaviricetes` = n_hc_megaviricetes,
         `Hofneiviricota / other` = n_hc_hofneiviricota) %>%
  pivot_longer(-c(row_id, y), names_to = "lineage", values_to = "n") %>%
  mutate(lineage = factor(lineage, levels = names(VLIN_COL))) %>%
  group_by(row_id, y) %>%
  arrange(lineage, .by_group = TRUE) %>%
  mutate(tot = sum(n), share = n / pmax(tot, 1),
         x1 = VX - VW / 2 + (cumsum(share) - share) * VW,
         x2 = VX - VW / 2 + cumsum(share) * VW) %>%
  ungroup() %>% filter(n > 0)

# Domain schematic tracks
f_aa <- X_W / max(vapply(sq, `[[`, numeric(1), "len_disp"))
TRACK_SP <- 0.25; BOX_H <- 0.088
track <- rep_dom %>% distinct(row, row_id, title, family, n, len) %>%
  left_join(ROW_SPEC %>% select(row_id, y_row = y), by = "row_id") %>%
  mutate(len_disp = vapply(as.character(row), function(r) sq[[r]]$len_disp, numeric(1))) %>%
  group_by(row_id) %>% mutate(k = row_number(), nk = n()) %>% ungroup() %>%
  mutate(y = y_row + ((nk - 1) / 2 - (k - 1)) * TRACK_SP, x_end = X0 + len_disp * f_aa,
         # single-domain tracks: one SBL domain is the same architecture in every family, so no (family, n)
         lab = ifelse(row_id %in% c("SBL_only__Uroviricota", "SBL_only__Nucleocytoviricota"), title,
                      sprintf("%s (%s, %s)", title, family, comma(n))))
stopifnot(!anyNA(track$y))
# a track counts sequences with that exact architecture, so it can never exceed the row's bubble for the family
trk_chk <- track %>% left_join(ROW_SPEC %>% select(row_id, n_seq_PF00144, n_seq_PF00905, n_seq_PF13354), by = "row_id") %>%
  mutate(bubble = case_when(family == "PF00144" ~ n_seq_PF00144, family == "PF00905" ~ n_seq_PF00905,
                            TRUE ~ n_seq_PF13354))
print(as.data.frame(trk_chk %>% select(row_id, title, family, n, bubble)))
stopifnot(all(trk_chk$n <= trk_chk$bubble))
# Nucleocytoviricota note, in HC UViGs (the heatmap unit): how many carry the SBL domain alone, what the rest carry
nuc_hc <- function(id) { v <- strat$n_uvig_hc[strat$row_id == id]; stopifnot(length(v) <= 1); if (length(v)) v else 0 }
nuc_rest <- c("other fusions" = nuc_hc("Other__Nucleocytoviricota"),
              "complete PBPs" = nuc_hc("Complete_PBP__Nucleocytoviricota"))
stopifnot(nuc_hc("SBL_only__Nucleocytoviricota") + sum(nuc_rest) == nuc_hc("All_SBL__Nucleocytoviricota"))
nuc_rest <- nuc_rest[nuc_rest > 0]
nuc_note <- sprintf("Nucleocytoviricota HC UViGs: %s of %s carry\nSBL domain alone%s",
                    comma(nuc_hc("SBL_only__Nucleocytoviricota")), comma(nuc_hc("All_SBL__Nucleocytoviricota")),
                    if (length(nuc_rest)) paste0(" (", paste(nuc_rest, names(nuc_rest), collapse = ", "), ")") else "")
# verified hydrolytic SBLs of families without a track in the hydrolytic row (PF00144: AmpC-type Class C)
AMBLER <- c(PF00144 = "Class C", PF13354 = "Class A", PF00905 = "Class D")
hyd_note <- arch_seq %>%
  filter(architecture_class == "Verified hydrolytic SBL",
         !family %in% REPS$family[REPS$row_id == "Hydrolytic__All"]) %>%
  count(family) %>%
  summarise(lab = paste(sprintf("+%s %s %s", comma(n), family, AMBLER[family]), collapse = ", ")) %>%
  pull(lab)
hyd_note <- if (nzchar(hyd_note)) tibble(
  x = X0, y = min(track$y[track$row_id == "Hydrolytic__All"]) - 0.21,
  lab = paste0("(", hyd_note, ", not shown)")) else tibble(x = numeric(0), y = numeric(0), lab = character(0))
seg_dom <- rep_dom %>% left_join(track %>% select(row, y), by = "row") %>%
  mutate(x1 = X0 + xs * f_aa, x2 = X0 + xe * f_aa,
         inside = x2 - x1 >= 0.11 * nchar(lab) + 0.05 | role == "sbl")
seg_brk <- bind_rows(lapply(names(sq), function(r) if (length(sq[[r]]$breaks))
  tibble(row = as.integer(r), xb = sq[[r]]$breaks))) %>%
  left_join(track %>% select(row, y), by = "row") %>% mutate(x = X0 + xb * f_aa)

# bottom keys, one row across the full panel width (the left part sits under the row labels):
#   lineage swatches (left) | log2 colour bar + explanation (middle) | 200 aa scale (right); function screen below
KEY_Y <- -0.22                        # key row
CB_X0 <- 2.3; CB_W <- 3.5
CB_X <- CB_X0 + seq(0, CB_W, length.out = 49); CB_V <- seq(-6, 6, length.out = 49)
cbar <- tibble(x = CB_X, val = CB_V)
SCR_Y <- -0.92; SCR_H <- 0.11; SCR_X0 <- -6.2; SCR_X1 <- X0 - 0.3
scr <- tibble(cat = names(screen), n = as.numeric(screen)) %>%
  mutate(x2 = SCR_X0 + cumsum(n) / sum(n) * (SCR_X1 - SCR_X0), x1 = lag(x2, default = SCR_X0),
         fill = c(STATE_COL[["Hydrolytic"]], "grey55", "grey86"), txt = c("white", "white", "grey15"),
         lab = c(comma(n[1]), sprintf("CARD-similar, not verified: %s", comma(n[2])),
                 sprintf("No CARD hit: %s", comma(n[3]))))
vlin_sw <- tibble(
  lineage = names(VLIN_COL), col = unname(VLIN_COL),
  lab = c("Caudov., free", "Caudov., provirus", "Megaviricetes", "Hofneivir. / other"),
  x = c(-10.4, -7.6, -4.05, -1.25),
  y = KEY_Y
)

pC <- ggplot() +
  # subtle background band for reference All_SBL rows and Nucleocytoviricota rows
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = NR - 1.5, ymax = NR + 0.5, fill = "grey96") +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 2.5, fill = "#FDF8E8") +
  annotate("segment", x = -Inf, xend = Inf, y = c(NR - 1.5, 2.5), yend = c(NR - 1.5, 2.5),
           colour = "grey75", linewidth = 0.35) +
  # step 1 / step 2 separation: hydrolytic reference row above, non-hydrolytic architecture classes bracketed below
  annotate("segment", x = -Inf, xend = Inf, y = NR - 2.5, yend = NR - 2.5, colour = "grey35", linewidth = 0.45) +
  annotate("segment", x = -0.43, xend = -0.43, y = 0.62, yend = NR - 2.62, colour = "grey30", linewidth = 0.3) +
  annotate("segment", x = -0.43, xend = -0.36, y = c(0.62, NR - 2.62), yend = c(0.62, NR - 2.62),
           colour = "grey30", linewidth = 0.3) +
  annotate("text", x = -0.27, y = (0.62 + NR - 2.62) / 2, angle = 90, size = 1.55, fontface = "italic",
           colour = "grey20", label = "Non-hydrolytic: architecture classes") +
  # step 1 function screen bar
  annotate("text", x = -10.4, y = SCR_Y, hjust = 0, size = 1.6, lineheight = 0.9, fontface = "bold", colour = "grey15",
           label = sprintf("Function screen\n(%s curated SBLs)", comma(sum(screen)))) +
  geom_rect(data = scr, aes(xmin = x1, xmax = x2, ymin = SCR_Y - SCR_H, ymax = SCR_Y + SCR_H),
            fill = scr$fill, colour = "white", linewidth = 0.2) +
  geom_text(data = scr, aes(x = (x1 + x2) / 2, y = SCR_Y, label = lab), colour = scr$txt, size = 1.45,
            fontface = "bold", vjust = 0.4) +
  annotate("text", x = SCR_X1 + 0.15, y = SCR_Y, hjust = 0, size = 1.5, lineheight = 0.9, colour = "grey20",
           label = sprintf("%s verified hydrolytic: CARD \u2265 40%% identity,\n\u2265 70%% coverage, intact catalytic triad;\nno co-domain, so steps 1 and 2 do not overlap", comma(screen[["verified"]]))) +
  geom_point(data = row_key, aes(x = 0.15, y = y), shape = 22, size = 2.5, stroke = 0.3,
             fill = row_key$col, colour = "grey30") +
  # family sequence bubbles
  geom_point(data = bub, aes(x, y, size = pt_sz), shape = 21, fill = bub$col, colour = "grey25", stroke = 0.2) +
  geom_text(data = filter(bub, big), aes(x, y, label = comma(n)), colour = filter(bub, big)$txt,
            size = 1.6, fontface = "bold") +
  geom_text(data = filter(bub, !big), aes(x, y - 0.28, label = comma(n)), size = 1.6, colour = "grey15") +
  scale_size_identity() +
  # viral lineage stacked bar
  geom_rect(data = vbar, aes(xmin = x1, xmax = x2, ymin = y - 0.24, ymax = y + 0.24),
            fill = unname(VLIN_COL[as.character(vbar$lineage)]), colour = "white", linewidth = 0.18) +
  geom_rect(data = ROW_SPEC, aes(xmin = VX - VW / 2, xmax = VX + VW / 2, ymin = y - 0.24, ymax = y + 0.24),
            fill = NA, colour = "grey35", linewidth = 0.25) +
  # enrichment heatmap
  geom_tile(data = enr, aes(x, y, fill = val), colour = "white", linewidth = 0.5, height = 0.92, width = 0.96) +
  geom_text(data = filter(enr, !zero_obs, stars != ""), aes(x, y, label = stars, colour = txt_col),
            size = 2.05, vjust = 0.75, fontface = "bold") +
  geom_text(data = filter(enr, sig_zero), aes(x, y, label = paste0("×", stars), colour = txt_col),
            size = 2.0, vjust = 0.6) +
  scale_colour_identity() +
  # domain architectures
  geom_segment(data = track, aes(x = X0, xend = x_end, y = y, yend = y), linewidth = 0.38, colour = "grey50") +
  geom_text(data = seg_brk, aes(x = x, y = y), label = "//", size = 1.5, colour = "grey30", fontface = "bold") +
  geom_rect(data = seg_dom, aes(xmin = x1, xmax = x2, ymin = y - BOX_H, ymax = y + BOX_H), fill = seg_dom$fill,
            colour = "grey15", linewidth = 0.15) +
  geom_text(data = filter(seg_dom, inside), aes(x = (x1 + x2) / 2, y = y, label = lab),
            colour = filter(seg_dom, inside)$txt, size = 1.45, fontface = "bold") +
  geom_text(data = filter(seg_dom, !inside), aes(x = (x1 + x2) / 2, y = y + BOX_H + 0.01, label = lab),
            vjust = 0, size = 1.35, colour = "grey20") +
  geom_text(data = track, aes(x = x_end + 0.1, y = y, label = lab), hjust = 0, size = 1.65, colour = "grey15") +
  geom_text(data = hyd_note, aes(x = x, y = y, label = lab), hjust = 0, size = 1.45, colour = "grey45") +
  # group headers inside top band
  annotate("text", x = X0, y = NR + 0.16, hjust = 0, size = 1.95, fontface = "bold", colour = "grey15",
           label = "Representative domain architectures") +
  annotate("text", x = X0, y = NR - 0.07, hjust = 0, vjust = 1, size = 1.65, colour = "grey30", lineheight = 0.9,
           label = "to scale; // shortened linker;
(family, sequences with this architecture)") +
  annotate("text", x = X0, y = NR - 1.02, hjust = 0, size = 1.6, colour = "grey35", lineheight = 0.9,
           label = nuc_note) +
  # bottom keys (one row across the panel; function screen below)
  geom_tile(data = vlin_sw, aes(x = x, y = y), fill = vlin_sw$col, width = 0.24, height = 0.18, colour = "grey35", linewidth = 0.15) +
  geom_text(data = vlin_sw, aes(x = x + 0.2, y = y, label = lab), hjust = 0, size = 1.58, colour = "grey15") +
  geom_tile(data = cbar, aes(x = x, y = KEY_Y + 0.06, fill = val), height = 0.18, width = CB_W / 48 + 0.005) +
  annotate("text", x = CB_X0 + c(0, CB_W / 2, CB_W), y = KEY_Y - 0.17, label = c("≤ -6", "0", "≥ 6"),
           size = 1.6, vjust = 0.5) +
  annotate("text", x = CB_X0 + CB_W + 0.65, y = KEY_Y, hjust = 0, size = 1.55, lineheight = 0.95,
           label = "log2 enrichment (UViG & metagenome BH q: * <0.05, ** <0.01, *** <0.001)\n× significant zero-count depletion; grey = 0 background UViGs") +
  annotate("segment", x = X0 + 1.5, xend = X0 + 1.5 + 200 * f_aa, y = KEY_Y, yend = KEY_Y, linewidth = 0.4) +
  annotate("text", x = X0 + 1.5 + 200 * f_aa + 0.1, y = KEY_Y, label = "200 aa", hjust = 0, size = 1.65) +
  scale_fill_gradient2(low = ENR_LOW, mid = "white", high = ENR_HIGH, midpoint = 0, limits = c(-6, 6),
                       na.value = "grey92", guide = "none") +
  scale_x_continuous(breaks = c(FX, VX, HX0 + seq_along(SHOWN) - 1),
                     labels = c(names(FAM_LAB) %>% sub(" .*", "", .), "Viral lineage",
                                sub("Other host-associated", "Other host-assoc.", SHOWN)),
                     position = "top", expand = expansion(add = 0)) +
  scale_y_continuous(breaks = row_key$y, labels = row_key$lab, expand = expansion(add = 0)) +
  coord_cartesian(xlim = c(-0.45, X0 + X_W + 4.55), ylim = c(-1.22, NR + 0.55), clip = "off") +
  labs(x = NULL, y = NULL) + theme_void(base_size = 8.5) +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 6.2, margin = margin(b = 1)),
        axis.text.y = element_text(size = 6.0, hjust = 1, lineheight = 0.88, margin = margin(r = 1.5)),
        plot.tag = element_text(size = 12, face = "bold"),
        plot.margin = margin(2, 3, 2, 2))

# ---- D: Habitat -> Viral lineage (free vs provirus vs Megaviricetes) -> Host flows ------------------------
D_HAB <- HABG_COL[c("Digestive", "Respiratory", "Other host-associated", "Plants", "Freshwater", "Marine",
                    "Soil", "Other environmental", "Engineered", "Unclassified")]
D_VIR <- VLIN_COL
D_HOST <- HOST_COL
flows <- read_tsv(file.path(ECO, "Habitat_ViralPhylum_Host_Flows_2026.tsv"), show_col_types = FALSE) %>%
  filter(carries_main_family) %>%
  mutate(habitat = unname(HAB_GROUP[habitat]),
         habitat = ifelse(is.na(habitat), "Unclassified", habitat),
         host_cat = case_when(
           viral_lineage == "Megaviricetes" & host_phylum == "Unknown" ~ "Eukaryotic (unassigned)",
           host_phylum == "Unknown" ~ "Unassigned host",
           host_phylum %in% c("Bacillota", "Actinobacteriota", "Bacteroidota", "Pseudomonadota", "Cyanobacteriota") ~ host_phylum,
           TRUE ~ "Other bacteria"
         )) %>%
  group_by(habitat, viral_lineage, host_cat) %>%
  summarise(n = sum(n_uvig), .groups = "drop") %>%
  rename(Habitat = habitat, `Viral lineage` = viral_lineage, `Predicted host` = host_cat)

SEP <- 0.015
ps <- gather_set_data(flows, 1:3) %>%
  mutate(x = factor(x, levels = c("Habitat", "Viral lineage", "Predicted host")),
         y = factor(y, levels = c(names(D_HAB), names(D_VIR), names(D_HOST))),
         Habitat = factor(Habitat, levels = names(D_HAB)))
tot_flow <- sum(flows$n)

base_D <- ggplot(ps, aes(x, id = id, split = y, value = n)) +
  geom_parallel_sets(aes(fill = Habitat), alpha = 0.52, axis.width = 0.11, sep = SEP, colour = NA) +
  geom_parallel_sets_axes(aes(fill = after_stat(label)), axis.width = 0.11, sep = SEP, colour = "white", linewidth = 0.2)

nodes <- layer_data(base_D, 2) %>%
  mutate(xn = round((xmin + xmax) / 2), y = as.character(label)) %>%
  group_by(xn, y) %>% summarise(ymid = (min(ymin) + max(ymax)) / 2, .groups = "drop") %>%
  left_join(ps %>% group_by(x, y) %>% summarise(n = sum(n), .groups = "drop") %>%
              transmute(xn = as.numeric(x), y = as.character(y), n), by = c("xn", "y")) %>%
  mutate(lab = sprintf("%s (%s)", sub("Other host-associated", "Other host-assoc.", y), comma(n)))

spread <- function(y, gap) {
  if (length(y) <= 1) return(y)
  o <- order(y); v <- y[o]
  for (k in seq_along(v)[-1]) v[k] <- max(v[k], v[k - 1] + gap)
  shift <- mean(v - y[o]); v <- v - pmax(0, shift)
  for (k in rev(seq_along(v))[-1]) v[k] <- min(v[k], v[k + 1] - gap)
  out <- numeric(length(y)); out[o] <- v; out
}
hab_lab <- filter(nodes, xn == 1) %>% mutate(ylab = spread(ymid, 0.046 * tot_flow))
vir_lab <- filter(nodes, xn == 2) %>% mutate(ylab = spread(ymid, 0.07 * tot_flow))
host_lab <- filter(nodes, xn == 3) %>% mutate(ylab = spread(ymid, 0.048 * tot_flow))

pD <- base_D +
  geom_segment(data = hab_lab, aes(x = 0.945, xend = 0.90, y = ymid, yend = ylab), inherit.aes = FALSE,
               linewidth = 0.18, colour = "grey45") +
  geom_text(data = hab_lab, aes(x = 0.89, y = ylab, label = lab), inherit.aes = FALSE, hjust = 1, size = 1.85) +
  geom_label(data = vir_lab, aes(x = 2.0, y = ylab, label = lab), inherit.aes = FALSE,
             hjust = 0.5, size = 1.8, linewidth = 0.15, label.padding = unit(0.5, "mm"), label.r = unit(0.4, "mm"),
             fill = alpha("white", 0.95), border.colour = "grey60") +
  geom_segment(data = host_lab, aes(x = 3.055, xend = 3.10, y = ymid, yend = ylab), inherit.aes = FALSE,
               linewidth = 0.18, colour = "grey45") +
  geom_text(data = host_lab, aes(x = 3.11, y = ylab, label = lab), inherit.aes = FALSE, hjust = 0, size = 1.85) +
  scale_fill_manual(values = c(D_HAB, D_VIR, D_HOST), guide = "none") +
  scale_x_discrete(position = "top", expand = expansion(add = c(1.10, 1.50))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL, subtitle = sprintf("Main-family SBL-carrying UViGs (n = %s)", comma(tot_flow))) +
  theme_void(base_size = 8.5) +
  theme(axis.text.x = element_text(face = "bold", size = 7.0, margin = margin(b = 1)),
        plot.subtitle = element_text(size = 6.2, colour = "grey30", hjust = 0.5, margin = margin(b = 2)),
        plot.tag = element_text(size = 12, face = "bold"),
        plot.margin = margin(2, 2, 2, 2))

# ---- E: Clinical ARG repertoire of the 154 verified hydrolytic SBLs ----------------------------------------
hyd_prof <- read_tsv(file.path(ECO, "Hydrolytic_SBL_Profile_2026.tsv"), show_col_types = FALSE) %>%
  mutate(
    hab_grp = unname(HAB_GROUP[habitat]),
    hab_grp = ifelse(is.na(hab_grp), "Unclassified", hab_grp),
    enz_grp = case_when(
      card_enzyme == "OXA" ~ "OXA (Class D)",
      card_enzyme %in% c("KPC", "SHV") ~ "KPC / SHV",
      card_enzyme %in% c("ACI", "CfxA", "TEM", "CTX-M", "BlaZ", "CBP", "MUN") ~ card_enzyme,
      card_enzyme == "YRC" ~ "YRC (Class C)",
      TRUE ~ "Other Class A"
    )
  )
# remaining enzymes are pooled; all are PF13354 (Class A) and the label carries how many CARD families are pooled
stopifnot(all(hyd_prof$family[hyd_prof$enz_grp == "Other Class A"] == "PF13354"))
OTHER_A <- sprintf("Other Class A (%d families)",
                   n_distinct(hyd_prof$card_enzyme[hyd_prof$enz_grp == "Other Class A"]))
hyd_prof$enz_grp[hyd_prof$enz_grp == "Other Class A"] <- OTHER_A
enz_ord <- hyd_prof %>% count(enz_grp, sort = TRUE) %>%
  mutate(is_other = enz_grp == OTHER_A) %>%
  arrange(is_other, desc(n)) %>% pull(enz_grp)

enz_host <- hyd_prof %>%
  filter(host_phylum != "Unknown") %>%
  count(enz_grp, host_phylum) %>%
  group_by(enz_grp) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(enz_grp, dom_host = host_phylum)
enz_tot <- hyd_prof %>% count(enz_grp, name = "tot") %>%
  left_join(enz_host, by = "enz_grp") %>%
  mutate(enz_grp = factor(enz_grp, levels = rev(enz_ord)),
         lab = ifelse(is.na(dom_host), as.character(tot), sprintf("%d (%s)", tot, dom_host)))

hyd_bar <- hyd_prof %>%
  count(enz_grp, hab_grp) %>%
  mutate(enz_grp = factor(enz_grp, levels = rev(enz_ord)),
         hab_grp = factor(hab_grp, levels = names(HABG_COL)))

pE <- ggplot(hyd_bar, aes(n, enz_grp, fill = hab_grp)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
  geom_text(data = enz_tot, aes(x = tot + 1.0, y = enz_grp, label = lab),
            inherit.aes = FALSE, hjust = 0, size = 1.9, colour = "grey20") +
  scale_fill_manual(values = HABG_COL, drop = TRUE, name = NULL) +
  scale_x_continuous(limits = c(0, max(enz_tot$tot) * 1.56), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Verified hydrolytic viral SBL sequences", y = NULL,
       title = sprintf("Verified hydrolytic SBL repertoire (n = %s)", comma(nrow(hyd_prof))),
       subtitle = "CARD family, grouped habitat & primary host") +
  theme_fig +
  theme(legend.position = "none",
        plot.title = element_text(size = 7.2, face = "bold", margin = margin(b = 1)),
        plot.subtitle = element_text(size = 6.0, colour = "grey30", margin = margin(b = 3)),
        axis.text.y = element_text(size = 6.2, face = "bold"),
        axis.text.x = element_text(size = 6.0),
        axis.title.x = element_text(size = 6.5),
        panel.grid.major.y = element_blank(),
        plot.margin = margin(2, 6, 2, 2))

# ---- Assemble full-page Fig 1 (A+B top, C middle, D+E bottom) ----------------------------------------------
save_fig <- function(fig, stem, h) {
  ggsave(paste0(stem, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), fig, width = 183, height = h, units = "mm", dpi = 300)
  ggsave(paste0(stem, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300,
         device = grDevices::tiff, compression = "lzw")
  cat("Written:", stem, "{.pdf,.png,.tiff}\n")
}

top_row <- wrap_plots(
  wrap_elements(full = pA + labs(tag = "A")),
  wrap_elements(full = pB + labs(tag = "B")),
  nrow = 1, widths = c(1.88, 1.0)
)
mid_row <- wrap_elements(full = pC + labs(tag = "C"))
bot_row <- wrap_plots(
  wrap_elements(full = pD + labs(tag = "D")),
  wrap_elements(full = pE + labs(tag = "E")),
  nrow = 1, widths = c(1.22, 1.0)
)

fig1 <- wrap_plots(top_row, mid_row, bot_row, ncol = 1, heights = c(1.12, 1.08, 0.96))
save_fig(fig1, file.path(OUT, "Fig1_Global_Distribution_and_Habitat"), 244)
