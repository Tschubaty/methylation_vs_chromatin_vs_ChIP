# Literature imports: original working code, with source documentation
# =======================================================================
# Save in Encode3 and Source in RStudio. The literature/ folder must contain
# the same local workbooks and CSVs as in your previous script.
#
# The eight import/processing blocks below are copied VERBATIM from your
# supplied Pasted text(5).txt. Their labels, filtering and aggregation are
# preserved. The additions are package setup, documentation, two-column
# aliases, source metadata, descriptive counts and RDS exports.
#
# No new label dictionary, validation rules, category merging or recoding
# has been added to the imported results. Existing recodes remain as written.
# Multiple rows per protein remain where the old code produced them.
#
# Variables such as yin2017_calls and hu2013_simple retain their old names.
# New *_results aliases have exactly two columns: protein, label.
# paper_summary counts entries, distinct proteins and distinct label VALUES.
# Hu count-containing labels and JAMS cell-line-containing labels can yield
# more distinct strings than broad biological categories. Nothing is merged
# to force a smaller category count.
#
# Source links and method descriptions below are documentation, not tests
# that these studies measure the same outcome. Direct binding preference,
# regional peak methylation, prediction improvement and ATAC motif enrichment
# must be interpreted according to their different assays.

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(readr)
library(tibble)

# Folder setup only. Set an explicit path here if needed, or use:
# options(literature.project_dir = "C:/.../methylation_vs_chromatin_vs_ChIP/Encode3")
this.dir <- getOption("literature.project_dir", NULL)
if (is.null(this.dir)) {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    this.dir <- dirname(rstudioapi::getSourceEditorContext()$path)
  } else {
    this.dir <- getwd()
  }
}
this.dir <- normalizePath(this.dir, winslash = "/", mustWork = TRUE)
output_folder <- file.path(this.dir, "literature_only")
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)


# =======================================================================
# Kaluscha et al. (2022), Nature Genetics
# Paper: Evidence that direct inhibition of transcription factor binding is
# the prevailing mode of gene and repeat repression by DNA methylation
# Link: https://doi.org/10.1038/s41588-022-01241-6
# Input: literature/41588_2022_1241_MOESM3_ESM.xlsx (workbook inspection).
# Table source: the ORIGINAL manual Extended Data Fig. 5b name list below.
# The original download and sheet-inspection commands are retained as well.
# Measured: ATAC-seq accessibility after DNMT loss versus wild type, followed
# by motif enrichment in DNMT-TKO-specific neuronal accessible regions.
# Label: candidate_enriched_motif_in_DNMT_TKO_specific_ATAC_peaks means
# membership in this extracted motif list. It is not individual validation
# of methylation-sensitive binding for every named TF. Related TFs can share
# motifs, and the biological system/species differs from human ChIP/WGBS.
# The 45 transcribed names are retained exactly; they are not automatically
# equated with the paper's number of enriched motif matrices.
# Interpretation: indirect candidate evidence, without a per-protein sign.
# =======================================================================

library(readxl)

kaluscha_file <- file.path(
  this.dir,
  "literature",
  "41588_2022_1241_MOESM3_ESM.xlsx"
)

download.file(
  url = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01241-6/MediaObjects/41588_2022_1241_MOESM3_ESM.xlsx",
  destfile = kaluscha_file,
  mode = "wb"
)

excel_sheets(kaluscha_file)

# Then inspect the antibody sheets/tables
lapply(excel_sheets(kaluscha_file), function(sheet) {
  message("SHEET: ", sheet)
  print(read_excel(kaluscha_file, sheet = sheet, n_max = 10))
})

# -------------------------------------------------------------------------
# Kaluscha et al. 2022 / Nature Genetics
# DOI: 10.1038/s41588-022-01241-6
#
# Extended Data Fig. 5b visual extraction.
# These are candidate enriched TF motifs in DNMT-TKO-specific ATAC-seq peaks.
# They are NOT all individually validated methylation-sensitive proteins.
# -------------------------------------------------------------------------

kaluscha2022_fig5b_motif_labels <- c(
  "EGR3",
  "NRF1",
  "ELK1",
  "ETS1",
  "ERG",
  "PAX1",
  "GMEB1",
  "ATF4",
  "JUN",
  "CREB1",
  "JUNB",
  "JUND",
  "FOSL2",
  "FOSB",
  "FOSL1",
  "CREB5",
  "ATF7",
  "ATF1",
  "CREM",
  "CREB3",
  "MLX",
  "CTCF",
  "E2F2",
  "YY1",
  "YY2",
  "NEUROG2",
  "TGIF2",
  "MYF6",
  "SRY",
  "FOXF2",
  "FOXP1",
  "FOXP2",
  "FOXK1",
  "FOXD1",
  "FOXO3",
  "FOXP3",
  "FOXG1",
  "FOXJ2",
  "ONECUT1",
  "ONECUT2",
  "CUX1",
  "CUX2",
  "DUX",
  "NFYB",
  "NFYA"
)

length(kaluscha2022_fig5b_motif_labels)
# -------------------------------------------------------------------------
# Short protein-level call table for appending to the big comparison table
# -------------------------------------------------------------------------

kaluscha2022_fig5b_results_raw <- tibble::tibble(
  protein = kaluscha2022_fig5b_motif_labels
) %>%
  dplyr::mutate(
    protein = stringr::str_to_upper(stringr::str_trim(protein)),
    
    Kaluscha2022_Fig5b_call =
      "candidate_enriched_motif_in_DNMT_TKO_specific_ATAC_peaks") %>%
  dplyr::distinct(protein, .keep_all = TRUE) %>%
  dplyr::arrange(protein)

kaluscha2022_fig5b_results_raw




# =======================================================================
# Yin et al. (2017), Science
# Paper: Impact of cytosine methylation on DNA binding specificities of human
# transcription factors
# Link: https://doi.org/10.1126/science.aaj2239
# Input: literature/aaj2239_yin_sm_tables_s1-s6.xlsx; sheet 3, skip 20.
# Measured: in vitro sequence recognition using methyl-/bisulfite-SELEX.
# Labels: MethylPlus = preference for methylated sequences; MethylMinus =
# preference for unmethylated sequences; Little effect = limited detected
# effect; combined calls preserve the source's multiple classifications;
# inconclusive = no conclusive classification. Native spelling and ordering
# are retained, including combined labels. Missing calls follow the original
# filter and are not automatically interpreted as no-CpG or no-effect.
# The old extraction can retain repeated header strings if present in the
# sheet: this script preserves that behavior instead of silently cleaning it.
# Interpretation: biochemical specificity, not a genomic methylation-change
# measurement or proof of a causal explanation for a cellular association.
# =======================================================================

library(readxl)

yin2017_file <- file.path(
  this.dir,
  "literature",
  "aaj2239_yin_sm_tables_s1-s6.xlsx"
)

yin2017_df <- read_excel(
  path = yin2017_file,
  sheet = 3,
  skip = 20,   # row 21 becomes the column-name row; data starts at row 22
  na = c("", "NA")
)

yin2017_calls <- yin2017_df %>%
  dplyr::transmute(
    protein = stringr::str_to_upper(stringr::str_trim(`TF name`)),
    Yin2017_call = stringr::str_trim(Call)
  ) %>%
  dplyr::filter(
    !is.na(protein),
    !is.na(Yin2017_call),
    Yin2017_call != ""
  ) %>%
  dplyr::distinct()

yin2017_calls


# =======================================================================
# Hernandez-Corchado and Najafabadi (2022), Genome Biology / JAMS
# Paper: Toward a base-resolution panorama of the in vivo impact of cytosine
# methylation on transcription factor binding
# Link: https://doi.org/10.1186/s13059-022-02713-y
# Input: literature/13059_2022_2713_MOESM4_ESM.xlsx; sheet 1, skip 2.
# Measured: ChIP occupancy modeled jointly with DNA sequence, accessibility,
# regional methylation and base-resolution intra-motif CpG methylation.
# Labels: methyl-plus/minus = inferred positive/negative methylation effects;
# mixed-effect = both signs; no-effect = no significant effect detected with
# current data; no-CpG = no prominent CpG in the modeled motif.
# Original aggregation below preserves differing calls with cell-line names
# joined by double underscores. These combined strings are not new biological
# categories. Labels here describe model coefficients/associations, not direct
# binding-affinity measurements. They adjust different variables from a
# chromatin-state-matched, between-biosample methylation contrast.
# =======================================================================

jams2022_file <- file.path(
  this.dir,
  "literature",
  "13059_2022_2713_MOESM4_ESM.xlsx"
)

jams2022_df <- readxl::read_excel(
  path = jams2022_file,
  sheet = 1,
  skip = 2,   # row 3 contains column names
  na = c("", "NA")
)

jams2022_calls <- jams2022_df %>%
  dplyr::transmute(
    protein = TF %>%
      stringr::str_trim() %>%
      stringr::str_remove("_HUMAN$"),
    call = stringr::str_trim(Call),
    cell_line = dplyr::coalesce(
      stringr::str_trim(`Cell line`),
      "unknown_cell_line"
    )
  ) %>%
  dplyr::filter(
    !is.na(protein),
    !is.na(call),
    call != ""
  ) %>%
  dplyr::distinct() %>%
  dplyr::group_by(protein) %>%
  dplyr::summarise(
    JAMS2022_call = {
      unique_calls <- sort(unique(call))
      
      if (length(unique_calls) == 1) {
        unique_calls
      } else {
        purrr::map_chr(unique_calls, function(current_call) {
          call_cell_lines <- sort(unique(
            cell_line[call == current_call]
          ))
          
          paste0(
            current_call,
            "__",
            paste(call_cell_lines, collapse = "_")
          )
        }) %>%
          paste(collapse = "__")
      }
    },
    .groups = "drop"
  )


# =======================================================================
# Miodownik et al. (2025), PNAS
# Paper: DNA methylation shapes transcription factor binding beyond canonical
# CpG contexts
# Link: https://doi.org/10.1073/pnas.2520814122
# Input: literature/pnas.2520814122.sd01.xlsx; S1B, skip 1.
# Measured: protein binding to position-/strand-specific methylated DNA using
# protein-binding microarrays, including CpG, non-CpG and hemimethylation.
# Labels: positive_N__negative_M counts source S1B records in which methylation
# enhances (positive) or reduces (negative) binding. These are counts of the
# retained records, not numbers of independent proteins or a universal net
# preference. The exact original counts/filters are retained.
# Original filtering to positive/negative removes non-directional rows, also
# excluding a repeated 'meth. Effect' header. No strict label mapper is added.
# Interpretation: direct binding evidence, but effects depend on position,
# sequence and strand; ordinary CpG WGBS does not validate non-CpG/hemi effects.
# =======================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)

miodownik_file <- file.path(
  this.dir,
  "literature",
  "pnas.2520814122.sd01.xlsx"
)

miodownik2025_sites <- read_excel(
  path = miodownik_file,
  sheet = "S1B",
  skip = 1
) %>%
  fill(protein, .direction = "down") %>%
  mutate(
    protein = str_to_upper(protein),
    direction = str_trim(`meth. Effect`),
    position_change = str_trim(`position/s`),
    reference_motif = `reference DNA`
  ) %>%
  filter(!is.na(direction)) %>%
  select(
    protein,
    direction,
    position_change,
    reference_motif,
    comments
  )

miodownik2025_simple <- miodownik2025_sites %>%
  dplyr::transmute(
    protein = stringr::str_to_upper(stringr::str_trim(protein)),
    direction = stringr::str_to_lower(stringr::str_trim(direction))
  ) %>%
  dplyr::filter(
    !is.na(protein),
    direction %in% c("positive", "negative")
  ) %>%
  dplyr::group_by(protein) %>%
  dplyr::summarise(
    Miodownik2025_methylation_direction = paste0(
      "positive_", sum(direction == "positive"),
      "__negative_", sum(direction == "negative")
    ),
    .groups = "drop"
  )

miodownik2025_simple



# =======================================================================
# Luo et al. (2021), Frontiers in Genetics
# Paper: Effects of DNA Methylation on TFs in Human Embryonic Stem Cells
# Link: https://doi.org/10.3389/fgene.2021.639461
# Input: literature/luo2021_figure1B_color_labels.csv; local figure extraction.
# Measured: methylation of ChIP peak regions. Figure 1B depicts the fraction
# of peaks whose average methylation exceeds 0.6 across different cell lines.
# Labels: high/low/intermediate_methylation_peaks and conflicting_across_cell_lines
# are the original extraction's descriptions. Existing recodes are retained;
# an unmatched string such as intermediate_only remains unchanged under the
# original dplyr::recode behavior. No extra cutoff is invented here.
# Interpretation: occupancy in regions with a given methylation pattern does
# not demonstrate preference caused by methylation. Peak-wide averages also
# differ from intra-motif CpGs and matched differential-binding comparisons.
# =======================================================================

library(readr)
library(dplyr)
library(stringr)

luo2021_df <- read_csv(
  file.path(
    this.dir,
    "literature",
    "luo2021_figure1B_color_labels.csv"
  ),
  show_col_types = FALSE
)

luo2021_simple <- luo2021_df %>%
  dplyr::transmute(
    protein = stringr::str_to_upper(stringr::str_trim(TF)),
    
    Luo2021_peak_methylation_label = dplyr::recode(
      Luo2021_color_label,
      "high_methylation" = "high_methylation_peaks",
      "low_methylation" = "low_methylation_peaks",
      "intermediate" = "intermediate_methylation_peaks",
      "conflicting" = "conflicting_across_cell_lines"
    )
  )

str(luo2021_simple)


# =======================================================================
# Hu et al. (2013), eLife
# Paper: DNA methylation presents distinct binding sites for human transcription
# factors
# Link: https://doi.org/10.7554/eLife.00726
# Inputs: literature/Hu2013_S1B.xlsx = original assayed protein/cofactor roster;
# literature/Hu2013_S1C.xlsx = methylated-motif hits (skip 1).
# Measured: binding of purified proteins to methylated probes, in competition
# with excess unmethylated counterparts, using a protein microarray.
# Labels: mCpG_preferential_hit__N_motifs = N distinct recorded methylated-motif
# hits; assayed_no_detectable_mCpG_preferential_hit__0_motifs = no recorded hit
# in this assay. The motif count remains in the label, exactly as before.
# No-hit does not mean methylation inhibition, preference for unmethylated DNA,
# or general insensitivity. Direct biochemical recognition is different from
# a cellular binding-associated methylation contrast.
# All roster flattening, joins and appended-zero code are copied unchanged.
# Positive identifiers absent from the roster therefore follow the old join's
# behavior. The detailed source objects remain available for later inspection.
# =======================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)

# ---------------- Hu et al. 2013: Supplementary file 1B ----------------
# All proteins/cofactors present on the protein microarray

hu2013_s1b_file <- file.path(
  this.dir,
  "literature",
  "Hu2013_S1B.xlsx"
)

hu2013_tested_proteins <- read_excel(
  hu2013_s1b_file,
  col_names = FALSE
) %>%
  unlist(use.names = FALSE) %>%
  as.character() %>%
  str_trim() %>%
  .[!is.na(.) & . != ""] %>%
  str_to_upper() %>%
  unique() %>%
  tibble(protein = .)

# ---------------- Hu et al. 2013: Supplementary file 1C ----------------
# Proteins with at least one methylated-CpG motif hit

hu2013_s1c_file <- file.path(
  this.dir,
  "literature",
  "Hu2013_S1C.xlsx"
)

hu2013_s1c <- read_excel(
  hu2013_s1c_file,
  skip = 1,
  na = c("", "NA")
) %>%
  transmute(
    protein = str_to_upper(str_trim(`TF hit`)),
    Hu2013_motif_ids_raw = `Binding motif(s)`,
    Hu2013_subfamily = Subfamily
  ) %>%
  filter(!is.na(protein))

# One row per protein–methylated-motif hit
hu2013_methylated_motif_hits <- hu2013_s1c %>%
  mutate(
    motif_id = str_extract_all(Hu2013_motif_ids_raw, "M\\d+")
  ) %>%
  select(protein, Hu2013_subfamily, motif_id) %>%
  unnest_longer(motif_id) %>%
  distinct(protein, motif_id, .keep_all = TRUE)

# One row per assayed protein/cofactor
hu2013_protein_summary <- hu2013_tested_proteins %>%
  left_join(
    hu2013_methylated_motif_hits %>%
      group_by(protein) %>%
      summarise(
        Hu2013_n_mCpG_motif_hits = n_distinct(motif_id),
        Hu2013_mCpG_motif_ids = paste(sort(unique(motif_id)), collapse = ";"),
        Hu2013_subfamily = first(Hu2013_subfamily),
        .groups = "drop"
      ),
    by = "protein"
  ) %>%
  mutate(
    Hu2013_n_mCpG_motif_hits = coalesce(Hu2013_n_mCpG_motif_hits, 0L),
    
    Hu2013_no_mCpG_motif_hit =
      Hu2013_n_mCpG_motif_hits == 0,
    
    Hu2013_screen_status = case_when(
      Hu2013_n_mCpG_motif_hits > 0 ~ "mCpG_preferential_hit",
      Hu2013_n_mCpG_motif_hits == 0 ~ "assayed_no_mCpG_hit"
    )
  ) %>%
  arrange(desc(Hu2013_n_mCpG_motif_hits), protein)

# Counts of proteins with versus without methylated-motif hits
hu2013_overall_counts <- hu2013_protein_summary %>%
  count(Hu2013_screen_status, name = "n_proteins")

hu2013_overall_counts

# Inspect strongest methylated-motif hit proteins
hu2013_protein_summary %>%
  filter(Hu2013_n_mCpG_motif_hits > 0) %>%
  select(
    protein,
    Hu2013_n_mCpG_motif_hits,
    Hu2013_mCpG_motif_ids,
    Hu2013_subfamily
  ) %>%
  print(n = 50)


# Read every protein name from Hu2013 Supplementary file 1B,
# ignoring its original row/column layout
hu2013_s1b_all_proteins <- readxl::read_excel(
  hu2013_s1b_file,
  col_names = FALSE
) %>%
  unlist(use.names = FALSE) %>%
  as.character() %>%
  stringr::str_trim()

hu2013_s1b_all_proteins <- hu2013_s1b_all_proteins[
  !is.na(hu2013_s1b_all_proteins) &
    hu2013_s1b_all_proteins != ""
]

hu2013_s1b_all_proteins <- tibble::tibble(
  protein = stringr::str_to_upper(hu2013_s1b_all_proteins)
) %>%
  dplyr::distinct(protein)

# Only proteins not already present as positive 1C hits
hu2013_zero_hit_proteins <- hu2013_s1b_all_proteins %>%
  dplyr::anti_join(
    hu2013_protein_summary %>% dplyr::distinct(protein),
    by = "protein"
  ) %>%
  dplyr::mutate(
    Hu2013_n_mCpG_motif_hits = 0L,
    Hu2013_mCpG_motif_ids = NA_character_,
    Hu2013_subfamily = NA_character_,
    Hu2013_no_mCpG_motif_hit = TRUE,
    Hu2013_screen_status =
      "assayed_no_detectable_mCpG_preferential_hit"
  )

# Append the assay-negative S1B proteins to the existing positive-hit summary
hu2013_protein_summary <- dplyr::bind_rows(
  hu2013_protein_summary,
  hu2013_zero_hit_proteins
) %>%
  dplyr::arrange(
    dplyr::desc(Hu2013_n_mCpG_motif_hits),
    protein
  )

# Check the final counts
hu2013_protein_summary %>%
  dplyr::count(Hu2013_screen_status)

hu2013_simple <- hu2013_protein_summary %>%
  dplyr::transmute(
    protein = stringr::str_to_upper(stringr::str_trim(protein)),
    
    Hu2013_mCpG_screen = dplyr::case_when(
      Hu2013_n_mCpG_motif_hits > 0 ~ paste0(
        "mCpG_preferential_hit__",
        Hu2013_n_mCpG_motif_hits,
        "_motifs"
      ),
      
      Hu2013_n_mCpG_motif_hits == 0 ~
        "assayed_no_detectable_mCpG_preferential_hit__0_motifs",
      
      TRUE ~ NA_character_
    )
  )

str(hu2013_simple)



# =======================================================================
# Grau et al. (2023), Nucleic Acids Research / MeDeMo
# Paper: Widespread effects of DNA methylation and intra-motif dependencies
# revealed by novel transcription factor binding models
# Link: https://doi.org/10.1093/nar/gkad693
# Input: literature/Grau2023_Supplementary_Table_S3.xlsx; Table_S3_clean.
# Measured: predictive performance of binding models with/without methylation
# information and intra-motif dependencies. This local cleaned sheet uses the
# project's y/n/i/NA codes; the original mapping is retained below.
# Labels: y = methylation_improves_prediction; n = no_methylation_prediction_
# improvement; i = inconsistent_methylation_prediction_result; literal NA =
# not_testable_single_cell_type. A literal NA code and a blank Excel cell are
# different; the original na="" setting is retained.
# Interpretation: improved prediction is evidence that methylation is useful
# information, not a positive binding effect. No improvement is not a negative
# binding effect. These labels cannot supply a methyl-plus/minus direction.
# =======================================================================

grau2023_s3 <- readxl::read_excel(
  file.path(
    this.dir,
    "literature",
    "Grau2023_Supplementary_Table_S3.xlsx"
  ),
  sheet = "Table_S3_clean",
  na = ""
)

str(grau2023_s3)


grau2023_s3_simple <- grau2023_s3 %>%
  dplyr::transmute(
    protein = stringr::str_to_upper(stringr::str_trim(protein)),
    
    Grau2023_methylation_model = dplyr::recode(
      Grau2023_methylation_model_code,
      "y"  = "methylation_improves_prediction",
      "n"  = "no_methylation_prediction_improvement",
      "i"  = "inconsistent_methylation_prediction_result",
      "NA" = "not_testable_single_cell_type"
    )
  )



# =======================================================================
# Song et al. (2021), Nature Communications
# Paper: An all-to-all approach to the identification of sequence-specific
# readers for epigenetic DNA modifications on cytosine
# Link: https://doi.org/10.1038/s41467-021-20950-w
# Input: literature/song2021_symmetric_mC_calls.csv; local symmetric-mC subset.
# Measured: DAPPL (digital affinity profiling via proximity ligation) of TF
# binding to DNA libraries carrying cytosine modifications.
# Labels are read UNCHANGED: methylation_enhances_binding and methylation_
# suppresses_binding describe enhanced/reduced binding; methylation_bimodal_
# context_dependent indicates opposing sequence-context effects;
# no_detectable_methylation_preference means no detected preference in the
# assayed contexts, NOT missing data or proof of universal insensitivity.
# Interpretation: biochemical symmetric-mC recognition; other modifications
# and hemi-modified measurements are not pooled into this CSV extraction.
# This is different from an in vivo state-matched methylation association.
# =======================================================================

song2021_calls <- readr::read_csv(
  file.path(
    this.dir,
    "literature",
    "song2021_symmetric_mC_calls.csv"
  ),
  show_col_types = FALSE
)

song2021_calls_short <- song2021_calls %>%
  dplyr::transmute(
    TF = Song2021_TF_raw,
    Call = Song2021_mC_call
  ) %>%
  dplyr::distinct()


# =======================================================================
# Two-column aliases: ONLY rename/select the existing imported result.
# Existing source objects above are also retained with their original names.
# =======================================================================
kaluscha2022_results <- kaluscha2022_fig5b_results_raw %>%
  dplyr::transmute(protein, label = Kaluscha2022_Fig5b_call)
yin2017_results <- yin2017_calls %>%
  dplyr::transmute(protein, label = Yin2017_call)
jams2022_results <- jams2022_calls %>%
  dplyr::transmute(protein, label = JAMS2022_call)
miodownik2025_results <- miodownik2025_simple %>%
  dplyr::transmute(protein, label = Miodownik2025_methylation_direction)
luo2021_results <- luo2021_simple %>%
  dplyr::transmute(protein, label = Luo2021_peak_methylation_label)
hu2013_results <- hu2013_simple %>%
  dplyr::transmute(protein, label = Hu2013_mCpG_screen)
grau2023_results <- grau2023_s3_simple %>%
  dplyr::transmute(protein, label = Grau2023_methylation_model)
song2021_results <- song2021_calls %>%
  dplyr::transmute(protein, label = Song2021_mC_call)

literature_tables <- list(
  Kaluscha2022 = kaluscha2022_results,
  Yin2017 = yin2017_results,
  JAMS2022 = jams2022_results,
  Miodownik2025 = miodownik2025_results,
  Luo2021 = luo2021_results,
  Hu2013 = hu2013_results,
  Grau2023 = grau2023_results,
  Song2021 = song2021_results
)

# Paper/file metadata is kept separately: the per-paper results still have
# ONLY protein and label columns.
paper_sources <- tibble::tribble(
  ~source, ~paper_link, ~input_file, ~file_description,
  "Kaluscha2022", "https://doi.org/10.1038/s41588-022-01241-6",
  "41588_2022_1241_MOESM3_ESM.xlsx + manual Fig5b list",
  "Workbook inspection plus the original manually transcribed ATAC motif candidates.",
  "Yin2017", "https://doi.org/10.1126/science.aaj2239",
  "aaj2239_yin_sm_tables_s1-s6.xlsx",
  "Sheet 3, skip 20: native SELEX classifications; combined/inconclusive strings retained.",
  "JAMS2022", "https://doi.org/10.1186/s13059-022-02713-y",
  "13059_2022_2713_MOESM4_ESM.xlsx",
  "Sheet 1, skip 2: JAMS calls, with the original cell-line aggregation.",
  "Miodownik2025", "https://doi.org/10.1073/pnas.2520814122",
  "pnas.2520814122.sd01.xlsx",
  "S1B, skip 1: directional position/context records, counted per protein.",
  "Luo2021", "https://doi.org/10.3389/fgene.2021.639461",
  "luo2021_figure1B_color_labels.csv",
  "Local figure-color extraction of ChIP peak methylation patterns.",
  "Hu2013", "https://doi.org/10.7554/eLife.00726",
  "Hu2013_S1B.xlsx; Hu2013_S1C.xlsx",
  "Assayed roster and methylated-motif hits; original joins and count-bearing labels.",
  "Grau2023", "https://doi.org/10.1093/nar/gkad693",
  "Grau2023_Supplementary_Table_S3.xlsx",
  "Table_S3_clean: local y/n/i/NA prediction-improvement codes.",
  "Song2021", "https://doi.org/10.1038/s41467-021-20950-w",
  "song2021_symmetric_mC_calls.csv",
  "Local symmetric-mC extraction; original descriptive calls retained."
)

# Entries are rows, not necessarily distinct proteins. Multiple native calls
# per protein are preserved. Distinct label strings are counted as they are;
# this is not an invented harmonized biological category scheme.
paper_summary <- purrr::imap_dfr(literature_tables, function(x, source_name) {
  tibble::tibble(
    source = source_name,
    n_entries = nrow(x),
    n_proteins = dplyr::n_distinct(x$protein, na.rm = TRUE),
    n_label_values = dplyr::n_distinct(
      x$label[!is.na(x$label) & x$label != ""]
    ),
    n_missing_labels = sum(is.na(x$label) | x$label == "")
  )
}) %>%
  dplyr::left_join(paper_sources, by = "source")

all_literature_results <- dplyr::bind_rows(literature_tables, .id = "source")
label_counts <- all_literature_results %>%
  dplyr::group_by(source, label) %>%
  dplyr::summarise(
    n_entries = dplyr::n(),
    n_proteins = dplyr::n_distinct(protein, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(source, label)

# Save only literature results and documentation in Encode3/literature_only/.
for (paper in names(literature_tables)) {
  saveRDS(
    literature_tables[[paper]],
    file = file.path(output_folder, paste0(paper, "_results.rds"))
  )
}
saveRDS(literature_tables, file = file.path(output_folder, "literature_tables.rds"))
saveRDS(paper_sources, file = file.path(output_folder, "paper_sources.rds"))
saveRDS(paper_summary, file = file.path(output_folder, "paper_summary.rds"))
saveRDS(label_counts, file = file.path(output_folder, "label_counts.rds"))
saveRDS(all_literature_results, file = file.path(output_folder, "all_literature_results.rds"))

print(
  paper_summary %>%
    dplyr::select(source, n_entries, n_proteins, n_label_values, n_missing_labels),
  n = Inf
)
message("Literature RDS files saved in: ", output_folder)
