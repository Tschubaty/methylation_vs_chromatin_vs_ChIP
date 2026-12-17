# Four plots from the existing all_methylation_results_raw_2 variable.
# Run AFTER creating that dataframe. No input files are read.
# Install once if needed:
# install.packages(c("dplyr", "tidyr", "stringr", "ggplot2", "ComplexUpset"))

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ComplexUpset)

# ----------------------------- Settings ----------------------------------
# Coverage/overlap mean a nonmissing record, including Hu no-hit and Grau
# not-testable records. These plots do NOT mean "significant in this study".
heatmap_batyrev_only <- TRUE   # FALSE: show the full protein union
max_upset_intersections <- 30  # Largest exact membership combinations shown
save_plots <- TRUE
plot_folder <- file.path(
  if (exists("this.dir")) this.dir else getwd(),
  "literature_plots"
)

study_names <- c(
  Batyrev_methylation_call = "Batyrev",
  Yin2017_call = "Yin2017",
  JAMS2022_call = "JAMS2022",
  Miodownik2025_methylation_direction = "Miodownik2025",
  Luo2021_peak_methylation_label = "Luo2021",
  Hu2013_mCpG_screen = "Hu2013",
  Grau2023_methylation_model = "Grau2023",
  Song2021_mC_call = "Song2021",
  Kaluscha2022_Fig5b_call = "Kaluscha2022"
)
study_order <- unname(study_names)
stopifnot(all(c("protein", names(study_names)) %in%
                names(all_methylation_results_raw_2)))

# Work on a separate long table; never change the input dataframe.
# Empty strings are treated as missing. Native literal labels remain intact.
plot_long <- all_methylation_results_raw_2 %>%
  select(protein, all_of(names(study_names))) %>%
  mutate(protein = str_trim(as.character(protein))) %>%
  filter(!is.na(protein), protein != "") %>%
  pivot_longer(-protein, names_to = "column", values_to = "label") %>%
  mutate(
    study = factor(unname(study_names[column]), levels = study_order),
    label = na_if(str_trim(as.character(label)), "")
  ) %>%
  distinct(protein, study, label)

# remove "not_testable_single_cell_type"
plot_long <- plot_long %>%
  mutate(
    label = if_else(
      study == "Grau2023" & label %in% "not_testable_single_cell_type",
      NA_character_,
      label
    )
  )

# ------------------- 1. Study coverage: horizontal bars ------------------
coverage_counts <- plot_long %>%
  group_by(study, .drop = FALSE) %>%
  summarise(n_proteins = n_distinct(protein[!is.na(label)]), .groups = "drop")

p_coverage <- ggplot(
  coverage_counts, aes(x = n_proteins, y = reorder(study, n_proteins))
) +
  geom_col(fill = "#377EB8", width = 0.7) +
  geom_text(aes(label = n_proteins), hjust = -0.15, size = 4) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Proteins represented in each study",
    subtitle = "Nonmissing study records; includes no-hit and not-testable labels",
    x = "Number of distinct proteins", y = NULL
  ) +
  theme_bw(base_size = 12)

# ---------------------- 2. Overlap: UpSet plot ----------------------------
# Collapse duplicate protein rows by ANY nonmissing record for each study.
study_presence <- plot_long %>%
  group_by(protein, study) %>%
  summarise(present = any(!is.na(label)), .groups = "drop") %>%
  pivot_wider(names_from = study, values_from = present, values_fill = FALSE) %>%
  filter(if_any(all_of(study_order), ~ .x)) %>%
  as.data.frame()

if (!nrow(study_presence)) stop("There are no nonmissing study records to plot.")

# mode='distinct': each bar counts proteins present in EXACTLY the studies
# connected by dots, and absent from all other studies. Only the largest
# max_upset_intersections combinations are displayed, not necessarily all.
p_upset <- ComplexUpset::upset(
  study_presence,
  intersect = study_order,
  name = "Study record",
  mode = "distinct",
  n_intersections = max_upset_intersections,
  min_size = 1,
  sort_sets = FALSE,
  keep_empty_groups = TRUE,
  width_ratio = 0.2
)

# ---------------- Display labels for plots 3 and 4 ------------------------
# Mechanical simplification ONLY for the display:
# Hu: separate positive hits from no-hit, rather than one color per hit count.
# Miodownik: summarize whether its reported counts contain either/both signs.
# All other source labels remain as imported; no cross-study sign harmonizing.
# Do not interpret Hu no-hit as methyl-minus or Grau improvement as methyl-plus.
display_long <- plot_long %>%
  mutate(
    display_label = case_when(
      study == "Hu2013" & str_detect(label, "^mCpG_preferential_hit") ~
        "mCpG-preferential hit",
      study == "Hu2013" & str_detect(label, "^assayed_no") ~
        "Assayed: no detectable mCpG-preferential hit",
      TRUE ~ label
    )
  )
miod_counts <- str_match(display_long$label, "^positive_([0-9]+)__negative_([0-9]+)$")
miod_rows <- which(display_long$study == "Miodownik2025" & !is.na(miod_counts[, 1]))
if (length(miod_rows)) {
  positive <- as.integer(miod_counts[miod_rows, 2])
  negative <- as.integer(miod_counts[miod_rows, 3])
  display_long$display_label[miod_rows] <- case_when(
    positive > 0 & negative > 0 ~ "Positive and negative binding effects",
    positive > 0 ~ "Positive binding effects only",
    negative > 0 ~ "Negative binding effects only",
    TRUE ~ "No directional records in count label"
  )
}

# ------------------ 3. Protein-by-study classification heatmap ------------
# Repeated proteins with different calls retain every distinct display label
# in the same cell (joined by ' | '), rather than choosing one arbitrarily.
heatmap_data <- display_long %>%
  group_by(protein, study) %>%
  summarise(
    display_label = {
      calls <- sort(unique(display_label[!is.na(display_label)]))
      if (length(calls)) paste(calls, collapse = " | ") else NA_character_
    },
    .groups = "drop"
  )

if (heatmap_batyrev_only) {
  selected_proteins <- study_presence$protein[study_presence$Batyrev]
} else {
  selected_proteins <- study_presence$protein
}
if (!length(selected_proteins)) {
  stop("No proteins with Batyrev records. Set heatmap_batyrev_only <- FALSE.")
}

# Proteins represented in more studies appear toward the top; alphabetical ties.
protein_order <- heatmap_data %>%
  filter(protein %in% selected_proteins) %>%
  group_by(protein) %>%
  summarise(n_studies = sum(!is.na(display_label)), .groups = "drop") %>%
  arrange(desc(n_studies), protein) %>%
  pull(protein)

heatmap_data <- heatmap_data %>%
  filter(protein %in% protein_order) %>%
  mutate(
    protein = factor(protein, levels = rev(protein_order)),
    # Prefix source so identical words from different assays do not imply
    # interchangeable biological measurements or a common signed statistic.
    legend_label = if_else(
      is.na(display_label), "No record",
      paste(study, display_label, sep = ": ")
    )
  )

#legend_levels <- sort(setdiff(unique(heatmap_data$legend_label), "No record"))
legend_levels <- heatmap_data %>%
  filter(legend_label != "No record") %>%
  distinct(study, legend_label) %>%
  arrange(study, legend_label) %>%
  pull(legend_label)

label_colours <- c(
  
  # RED: higher methylation association / enhanced binding
  "significant_higher_methylation" = "#B2182B",
  "MethylPlus" = "#B2182B",
  "methylation_enhances_binding" = "#B2182B",
  "Positive binding effects only" = "#B2182B",
  "mCpG-preferential hit" = "#B2182B",
  
  # BLUE: lower methylation association / suppressed binding
  "significant_lower_methylation" = "#2166AC",
  "MethylMinus" = "#2166AC",
  "methylation_suppresses_binding" = "#2166AC",
  "Negative binding effects only" = "#2166AC",
  
  # PURPLE: both directions / mixed effects
  "mixed_or_conflicting_directions" = "#762A83",
  "significant_both_directions" = "#762A83",
  "MixedEffects" = "#762A83",
  "MixedEffect" = "#762A83",
  "MethylMinus and MethylPlus" = "#762A83",
  "MethylPlus and MethylMinus" = "#762A83",
  "MehylMinus and MethylPlus" = "#762A83",
  "Positive and negative binding effects" = "#762A83",
  "methylation_bimodal_context_dependent" = "#762A83",
  
  # LIGHT RED / BLUE: directional calls combined with little effect
  "MethylPlus and Little effect" = "#EF8A62",
  "Little effect and MethylPlus" = "#EF8A62",
  "MethylMinus and Little effect" = "#67A9CF",
  "Little effect and MethylMinus" = "#67A9CF",
  
  # GREY: no significant effect or preference detected
  "not_significant" = "#AAAAAA",
  "NoEffect" = "#AAAAAA",
  "Little effect" = "#AAAAAA",
  "no_detectable_methylation_preference" = "#AAAAAA",
  
  # Unresolved / uninformative categories
  "inconclusive" = "#CCB974",
  "NoCpG" = "#D9D2C3",
  "Assayed: no detectable mCpG-preferential hit" = "#C7A27C",
  
  # GRAU: prediction improvement; direction unavailable in these labels
  "methylation_improves_prediction" = "#D8B365",
  "no_methylation_prediction_improvement" = "#BDBDBD",
  "inconsistent_methylation_prediction_result" = "#969696",
  "not_testable_single_cell_type" = "#FFFFFF",
  
  # LUO: regional methylation patterns, using lighter directional colors
  "high_methylation_peaks" = "#F4A582",
  "low_methylation_peaks" = "#92C5DE",
  "intermediate_only" = "#D9D9D9",
  "intermediate_methylation_peaks" = "#D9D9D9",
  "conflicting_across_cell_lines" = "#9970AB",
  
  # KALUSCHA: indirect candidates consistent with methylation restriction
  "candidate_enriched_motif_in_DNMT_TKO_specific_ATAC_peaks" = "#BDD7E7"
)

# Shades distinguish evidence types, not p-values or effect sizes.
# Match the label part of existing "Study: label" legend entries.
cell_labels <- sub("^[^:]+: ", "", legend_levels)

heatmap_colors <- setNames(
  unname(label_colours[cell_labels]),
  legend_levels
)

# Unmatched labels remain visible in dark grey.
heatmap_colors[is.na(heatmap_colors)] <- "#666666"
heatmap_colors <- c(heatmap_colors, "No record" = "#EEEEEE")

p_heatmap <- ggplot(heatmap_data, aes(x = study, y = protein, fill = legend_label)) +
  geom_tile(color = "white", linewidth = 0.15) +
  # scale_fill_manual(
  #   values = heatmap_colors,
  #   labels = function(x) str_wrap(x, width = 45), name = "Study: result"
  # ) +
  scale_fill_manual(
    values = heatmap_colors,
    breaks = c(legend_levels, "No record"),
    labels = function(x) str_wrap(x, width = 45),
    name = "Study: result"
  ) +
  scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  #guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(
    title = "Protein classifications across studies",
    subtitle = if (heatmap_batyrev_only) "Proteins with a Batyrev record" else "All represented proteins",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 6),
    legend.text = element_text(size = 7)
  )

# ------------------ 4. Category counts, separately by study ---------------
# One protein can contribute to more than one category within a study if its
# source records contain several distinct calls. This is reported, not hidden.
category_counts <- display_long %>%
  filter(!is.na(display_label)) %>%
  distinct(protein, study, display_label) %>%
  count(study, display_label, name = "n_proteins")

p_categories <- ggplot(category_counts, aes(x = n_proteins, y = display_label)) +
  geom_col(fill = "#4D9221", width = 0.7) +
  geom_text(aes(label = n_proteins), hjust = -0.15, size = 3) +
  facet_grid(study ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 55)) +
  labs(
    title = "Result categories within each study",
    subtitle = "Distinct proteins per category; proteins with several calls can occur in several bars",
    x = "Number of distinct proteins", y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(strip.text.y = element_text(angle = 0), panel.grid.major.y = element_blank())

# --------------------------- Display and save ----------------------------
print(p_coverage)
print(p_upset)
print(p_heatmap)
print(p_categories)

if (save_plots) {
  dir.create(plot_folder, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(plot_folder, "01_study_coverage.pdf"),
         plot = p_coverage, width = 9, height = 5)
  ggsave(file.path(plot_folder, "02_study_overlap_upset.pdf"),
         plot = p_upset, width = 14, height = 7)
  # Cap at 45 inches to stay within ggsave's normal size limit. Use the
  # Batyrev-only view for readable labels; all-protein unions can be very tall.
  ggsave(file.path(plot_folder, "03_protein_classifications.pdf"),
         plot = p_heatmap, width = 20,
         height = min(45, max(12, length(protein_order) * 0.14)))
  ggsave(file.path(plot_folder, "04_categories_by_study.pdf"),
         plot = p_categories, width = 13,
         height = min(45, max(12, nrow(category_counts) * 0.35 + 3)))
  message("Plots saved in: ", plot_folder)
}

# Useful tables for inspecting what the plots count:
print(coverage_counts)
# View(category_counts)
# View(heatmap_data)
