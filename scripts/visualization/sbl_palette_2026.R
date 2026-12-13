# ==============================================================================
# Shared colour palettes for the 2026 main figures (Fig. 1 and Fig. 2); source() this file.
#
# Architecture classes carry the main message and keep the saturated hues (crimson, blue, green, purple, greys).
# Habitat colours avoid those hues so the two can sit side by side (Fig. 2 rings, Fig. 1 map and heat map):
# Marine is teal instead of navy, Plants olive instead of leaf green, Thermal and the engineered classes no longer
# use burgundy / purples, and Unclassified is lighter than "Single-domain SBL". Minimum OKLab distance between a focal
# architecture class (predicted β-lactamase, tail-protein fusion, SLH/lysin-domain fusion, multidomain PBP) and any
# grouped habitat: 14 (was 5). Viral branches are charcoal so that red means predicted β-lactamase only.
# data/metadata/Color_Mapping_Guide.txt lists the same habitat values.
# ==============================================================================

# Display names of the architecture classes (2026-12-06). The state keys (left) and the class names stored in the
# result tables (Hydrolytic SBL, Virion fusion, Envelope-binding / lytic fusion, Complete PBP, SBL domain only) are
# unchanged; figures and text use the names on the right:
#   Predicted β-lactamase   similarity to CARD β-lactamases (sequence-based, not assayed)
#   Tail-protein fusion     co-domains: tail-spike / tail-protein CBMs, tape measure protein
#   SLH/lysin-domain fusion co-domains: S-layer homology domain (most), endolysin / VanY / amidase domains
#   Multidomain PBP         complete penicillin-binding protein
#   Single-domain SBL       no co-domain
STATE_LAB <- c("Hydrolytic" = "Predicted \u03b2-lactamase", "Virion_fusion" = "Tail-protein fusion",
               "Surface_lysis_fusion" = "SLH/lysin-domain fusion", "Complete_PBP" = "Multidomain PBP",
               "Other" = "Other fusion", "SBL_only" = "Single-domain SBL")
STATE_COL <- c("Hydrolytic" = "#B2182B", "Virion_fusion" = "#2166AC", "Surface_lysis_fusion" = "#4DAF4A",
               "Complete_PBP" = "#762A83", "Other" = "#969696", "SBL_only" = "#DDDDDD")

# IMG/VR ecosystem classes (Fig. 1 map) and the pooled classes used in Fig. 1B / Fig. 2
HAB_COL <- c(
  "Digestive" = "#F16913", "Respiratory" = "#F768A1", "Other host-associated" = "#FDBE85", "Plants" = "#C2B04A",
  "Microbial" = "#C98B4E", "Freshwater" = "#7CCBDD", "Marine" = "#2A8C82", "Thermal" = "#C3B1D6", "Soil" = "#A6611A",
  "Other environmental" = "#CDDAC0", "Bioreactor" = "#6E6259", "Wastewater" = "#94877B",
  "Solid waste" = "#B9AC9D", "Other engineered" = "#D6CDC2", "Unclassified" = "#F2F2F2")
HAB_GROUP <- c("Digestive" = "Digestive", "Respiratory" = "Respiratory", "Other host-associated" = "Other host-associated",
               "Plants" = "Plants", "Microbial" = "Other host-associated", "Freshwater" = "Freshwater", "Marine" = "Marine",
               "Soil" = "Soil", "Thermal" = "Other environmental", "Other environmental" = "Other environmental",
               "Bioreactor" = "Engineered", "Wastewater" = "Engineered", "Solid waste" = "Engineered",
               "Other engineered" = "Engineered", "Unclassified" = "Unclassified")
HABG_COL <- c(HAB_COL[c("Digestive", "Respiratory", "Other host-associated", "Plants", "Freshwater", "Marine", "Soil",
                        "Other environmental")], "Engineered" = "#7E7066", "Unclassified" = "#F2F2F2")

# virus type of viral tips (geNomad class and IMG/VR topology): neutral greys plus amber for giant viruses
VT_COL <- c("Caudoviricetes, free genome" = "#4A4A4A", "Caudoviricetes, provirus" = "#B5B5B5",
            "Megaviricetes" = "#E6AB02", "Other / unassigned" = "#ECECEC")

# 4-category viral lineage stratification shared between Fig. 1C and Fig. 1D
VLIN_COL <- c("Caudoviricetes, free" = "#4A4A4A", "Caudoviricetes, provirus" = "#B5B5B5",
              "Megaviricetes" = "#E6AB02", "Hofneiviricota / other" = "#7BAFD4")

# tree branches: all tips below viral or not
BR_COL <- c("Viral" = "#3A3A3A", "Bacterial" = "#C4C4C4")

# diverging scale for log2 habitat enrichment (Fig. 1B): burnt orange (enriched) - teal (depleted), kept away from
# the architecture crimson and blue that sit next to the heat map
ENR_HIGH <- "#C26A1B"; ENR_LOW <- "#01665E"
