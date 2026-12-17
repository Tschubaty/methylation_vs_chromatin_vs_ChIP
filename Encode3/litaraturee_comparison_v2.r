#' Build documented, protein-level literature comparison tables
#'
#' Save this script in your project's Encode3 folder and Source it in RStudio.
#' Or run: Rscript literature_comparison_clean.R
#' Only external package: install.packages("readxl")
#'
#' Each named *_results object has EXACTLY TWO columns: protein, label.
#' One row per normalized identifier. Different studies keep different labels:
#' biochemical preference, genomic association, model utility and ATAC motif
#' enrichment are different outcomes and must not be treated as interchangeable.
#'
#' Also creates paper_summary, label_counts, label_dictionary, paper_metadata,
#' all_paper_results, comparison_wide, source_records, source_details,
#' import_status and input_manifest. These are saved as RDS (tables also CSV).
#'
#' Exact counts come from YOUR input files. Previous-run counts in metadata
#' are reference values from an earlier console export, not current results.
#' Missing/error inputs receive NA counts, never a misleading zero.
#'
#' Batyrev: creates BOTH state-1 and all-state protein summaries. Uses the
#' saved QC q-values, without a new usable-percentage filter or FDR correction.
#' Default batyrev_results points to state 1; change PRIMARY_BATYREV_SCOPE below
#' if your primary comparison should instead summarize all retained states.
#'
#' Labels are workflow-level summaries of the specified extraction. They do
#' not claim to reproduce every classification/assay in the complete paper.
#' Raw input rows and their native labels remain available in source_records.
#'
#' Provenance: original project litaraturee_comparison.r and QC/permutation v4,
#' plus the primary papers linked in each section. Reviewed 2026-10-28.

# --------------------------- Configuration -------------------------------
PROJECT_DIR <- getOption("literature.project_dir", NULL)
PRIMARY_BATYREV_SCOPE <- getOption("literature.primary_scope", "state1")
ALLOW_PARTIAL_INPUTS <- getOption("literature.allow_partial", TRUE)
WRITE_OUTPUTS <- getOption("literature.write_outputs", TRUE)

# Hu S1B: NULL retains the original script's assumption: a headerless matrix
# containing ONLY protein identifiers. If your workbook is an annotated table,
# set this to its actual protein-column name, e.g. "Gene symbol".
HU_S1B_PROTEIN_COLUMN <- getOption("literature.hu_s1b_column", NULL)

#' Locate Encode3 without changing the user's working directory.
locate_project <- function() {
  frames <- sys.frames()
  paths <- unlist(lapply(frames, function(f) {
    if (!is.null(f$ofile)) as.character(f$ofile) else character()
  }), use.names = FALSE)
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(args)) paths <- c(paths, sub("^--file=", "", args))
  if (!length(paths) && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    paths <- rstudioapi::getSourceEditorContext()$path
  }
  paths <- paths[nzchar(paths)]
  base <- if (length(paths)) dirname(tail(paths, 1)) else getwd()
  base <- normalizePath(base, winslash = "/", mustWork = TRUE)
  if (dir.exists(file.path(base, "Encode3"))) base <- file.path(base, "Encode3")
  base
}
if (is.null(PROJECT_DIR)) PROJECT_DIR <- locate_project()
PROJECT_DIR <- normalizePath(PROJECT_DIR, winslash = "/", mustWork = TRUE)
stopifnot(PRIMARY_BATYREV_SCOPE %in% c("state1", "all_states"))
LITERATURE_DIR <- file.path(PROJECT_DIR, "literature")
QC_DIR <- file.path(PROJECT_DIR, "QC_permutation_test")
OUTPUT_DIR <- file.path(PROJECT_DIR, "literature_comparison_clean")
message("Reading project inputs from: ", PROJECT_DIR)

# --------------------------- Import helpers ------------------------------
empty_result <- function() data.frame(protein = character(), label = character())

#' Conservative string cleanup, NOT a gene/ortholog conversion service.
#' No fuzzy aliases, complex splitting or automatic DUX/DUX4 replacement.
#' Species, isoforms, family names and obsolete identifiers require review.
clean_protein <- function(x, strip_human = FALSE) {
  x <- toupper(trimws(as.character(x)))
  if (strip_human) x <- sub("_HUMAN$", "", x)
  x[x == ""] <- NA_character_
  x
}
require_columns <- function(x, columns, source) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(source, ": missing columns: ", paste(missing, collapse = ", "),
                            ". Actual columns: ", paste(names(x), collapse = ", "))
  invisible(x)
}
read_excel_input <- function(path, ...) {
  if (!file.exists(path)) stop("Missing input: ", path)
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Excel inputs require install.packages('readxl').")
  }
  # Preserve literal "NA" strings: in Grau this is an explicit extraction code.
  as.data.frame(readxl::read_excel(path, ..., na = "", .name_repair = "unique"),
                stringsAsFactors = FALSE)
}
read_csv_input <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
           na.strings = "", fileEncoding = "UTF-8-BOM")
}
label_key <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("+", "plus", x, fixed = TRUE)
  gsub("[^a-z0-9]", "", x)
}

#' Map only explicit known labels. Unknown spellings stop that source instead
#' of silently becoming no-effect, being discarded, or being guessed by sign.
map_labels <- function(x, mapping, source) {
  key <- label_key(x)
  out <- unname(mapping[key])
  bad <- !is.na(x) & nzchar(trimws(x)) & is.na(out)
  if (any(bad)) stop(source, ": unrecognized labels: ",
                     paste(unique(x[bad]), collapse = "; "),
                     ". Check the input and extend its explicit label map.")
  out
}

#' Collapse repeated native records to one protein. Multiple DIFFERENT labels
#' become context_dependent, a WORKFLOW category (not an author category).
#' This includes changes between no-effect and an effect, not only sign flips.
#' Native records, cell lines and the label set remain in source_records/details.
collapse_records <- function(records) {
  require_columns(records, c("protein", "label"), "records")
  keep <- !is.na(records$protein) & !is.na(records$label) & nzchar(records$label)
  pairs <- unique(records[keep, c("protein", "label"), drop = FALSE])
  if (!nrow(pairs)) return(empty_result())
  groups <- split(pairs$label, pairs$protein)
  out <- data.frame(protein = names(groups), label = vapply(groups, function(x) {
    if (length(unique(x)) == 1L) unique(x) else "context_dependent"
  }, character(1)), row.names = NULL)
  out[order(out$protein), , drop = FALSE]
}
package_source <- function(records, detail = records) {
  list(table = collapse_records(records), records = records, detail = detail)
}

# ----------------------- Documentation registries ------------------------
paper_metadata <- data.frame()
label_dictionary <- data.frame()
register_source <- function(source, title, doi, experiment, comparison,
                            category_definitions, previous_n = NA_integer_,
                            previous_scope = "not available", external = TRUE,
                            add_context = TRUE) {
  paper_metadata <<- rbind(paper_metadata, data.frame(
    source = source, title = title, doi = doi, experiment = experiment,
    comparison_to_batyrev = comparison, external_paper = external,
    previous_run_n_proteins = previous_n, previous_run_scope = previous_scope,
    n_base_categories_documented = length(category_definitions),
    stringsAsFactors = FALSE
  ))
  dictionary <- data.frame(
    source = source, label = names(category_definitions),
    meaning = unname(category_definitions), workflow_category = FALSE,
    stringsAsFactors = FALSE
  )
  if (add_context) dictionary <- rbind(dictionary, data.frame(
    source = source, label = "context_dependent",
    meaning = "Different retained records have different labels; inspect native contexts. Not necessarily opposite effects.",
    workflow_category = TRUE
  ))
  label_dictionary <<- rbind(label_dictionary, dictionary)
}

input_files <- list(
  Yin2017 = file.path(LITERATURE_DIR, "aaj2239_yin_sm_tables_s1-s6.xlsx"),
  JAMS2022 = file.path(LITERATURE_DIR, "13059_2022_2713_MOESM4_ESM.xlsx"),
  Miodownik2025 = file.path(LITERATURE_DIR, "pnas.2520814122.sd01.xlsx"),
  Luo2021 = file.path(LITERATURE_DIR, "luo2021_figure1B_color_labels.csv"),
  Hu2013 = file.path(LITERATURE_DIR, c("Hu2013_S1B.xlsx", "Hu2013_S1C.xlsx")),
  Grau2023 = file.path(LITERATURE_DIR, "Grau2023_Supplementary_Table_S3.xlsx"),
  Song2021 = file.path(LITERATURE_DIR, "song2021_symmetric_mC_calls.csv"),
  Kaluscha2022 = character()
)
loaders <- list()

# ----------------------------- Yin 2017 ----------------------------------
#' DOI: 10.1126/science.aaj2239
#' In vitro methyl-SELEX / bisulfite-SELEX: sequence enrichment after TF binding
#' with methylated/unmethylated DNA. This probes biochemical recognition.
#' Methyl-plus/minus describe preference, not changes in genomic methylation.
#' Multiple effects can reflect motif positions or alternative motifs. No-CpG
#' is lack of an informative CpG in the motif, NOT proof of methylation immunity.
#' Compared with Batyrev, signs can be discussed as directional compatibility,
#' but a purified-protein preference is not the same as an in vivo association.
#' Input layout is inherited from the existing project extraction: sheet 3,
#' skip 20. Counts refer to retained local calls, not all TFs screened in paper.
register_source("Yin2017", "Impact of cytosine methylation on DNA binding specificities of human transcription factors",
  "https://doi.org/10.1126/science.aaj2239",
  "In vitro methyl-/bisulfite-SELEX DNA-binding specificity",
  "Biochemical preference versus cellular binding-associated methylation; direction is comparable only cautiously.",
  c(methyl_plus = "Preferential recognition of CpG-methylated sequences.",
    methyl_minus = "Preference for unmethylated CpG-containing sequences.",
    mixed_effect = "Different effects across motif positions or motifs.",
    little_effect = "Little effect detected in the assayed contexts; not universal insensitivity.",
    no_CpG = "No informative CpG in the classified motif; not a negative test."),
  previous_n = 374L, previous_scope = "earlier imported calls")
loaders$Yin2017 <- function() {
  
  d <- read_excel_input(
    input_files$Yin2017,
    sheet = 3,
    skip = 20
  )
  
  require_columns(d, c("TF name", "Call"), "Yin2017")
  
  d$protein <- clean_protein(d[["TF name"]])
  
  # A repeated column-header row is not a biological observation.
  # Keep it in the audit records, but exclude it from classification.
  header_row <- !is.na(d$Call) & trimws(d$Call) == "Call"
  
  d$record_type <- ifelse(
    header_row,
    "repeated_header",
    "data"
  )
  
  d$protein[header_row] <- NA_character_
  d$label <- NA_character_
  
  # Preserve the original Call column.
  # Normalize spelling/order only in the derived label.
  d$label[!header_row] <- map_labels(
    d$Call[!header_row],
    c(
      methylplus = "methyl_plus",
      methylminus = "methyl_minus",
      littleeffect = "little_effect",
      
      littleeffectandmethylminus =
        "methyl_minus_and_little_effect",
      
      methylminusandlittleeffect =
        "methyl_minus_and_little_effect",
      
      littleeffectandmethylplus =
        "methyl_plus_and_little_effect",
      
      methylplusandlittleeffect =
        "methyl_plus_and_little_effect",
      
      methylminusandmethylplus = "mixed_effect",
      methylplusandmethylminus = "mixed_effect",
      
      # Explicit correction of the spelling found in your workbook.
      mehylminusandmethylplus = "mixed_effect",
      
      inconclusive = "inconclusive"
    ),
    "Yin2017"
  )
  
  package_source(d)
}

# ---------------------------- JAMS 2022 ----------------------------------
#' Hernandez-Corchado & Najafabadi, DOI: 10.1186/s13059-022-02713-y
#' Fits ChIP occupancy jointly with sequence, accessibility, regional methylation
#' and position-specific intra-motif CpG methylation. Plus/minus are inferred
#' positive/negative methylation terms; mixed means both signs at different sites.
#' Author classification uses significant intra-motif effects (FDR < 1e-5).
#' No-effect means not detected with available data; no-CpG is a separate case.
#' Closely related cellular evidence, but the model adjusts different covariates
#' and is not Batyrev's between-biosample, state-matched exclusive-site contrast.
#' Repeated calls/cell lines are retained; disagreements become context_dependent.
register_source("JAMS2022", "Toward a base-resolution panorama of the in vivo impact of cytosine methylation on transcription factor binding",
  "https://doi.org/10.1186/s13059-022-02713-y",
  "Joint accessibility-methylation-sequence models of ChIP occupancy",
  "Cellular model coefficients versus state-matched differential-binding association; different adjustment and test unit.",
  c(methyl_plus = "Significantly positive inferred intra-motif methylation effect.",
    methyl_minus = "Significantly negative inferred intra-motif methylation effect.",
    mixed_effect = "Significant intra-motif effects of both signs.",
    no_detectable_effect = "No significant methylation effect in the fitted data.",
    no_CpG = "No prominent CpG in the JAMS motif."),
  previous_n = 260L, previous_scope = "earlier imported calls")
loaders$JAMS2022 <- function() {
  d <- read_excel_input(input_files$JAMS2022, sheet = 1, skip = 2)
  require_columns(d, c("TF", "Call", "Cell line"), "JAMS2022")
  d$protein <- clean_protein(d$TF, strip_human = TRUE)
  d$label <- map_labels(d$Call, c(
    methylplus = "methyl_plus", methylminus = "methyl_minus",
    mixedeffect = "mixed_effect", mixedeffects = "mixed_effect",
    multipleeffects = "mixed_effect", noeffect = "no_detectable_effect",
    nocpg = "no_CpG"
  ), "JAMS2022")
  package_source(d)
}

# -------------------------- Miodownik 2025 -------------------------------
#' DOI: 10.1073/pnas.2520814122
#' Protein-binding microarrays with chemically synthesized position-specific
#' 5mC libraries, including CpG, non-CpG and hemi-methylation. Positive/negative
#' in S1B mean enhanced/reduced binding for particular DNA/methylation contexts.
#' Here one protein is enhanced, reduced, or mixed across retained directional
#' S1B records. Counts of positive/negative records remain in source_details.
#' An absent row is not no-effect. The original workflow retained directional
#' calls for 15 proteins; the paper profiled 18 TFs. This extraction need not
#' cover all assays. CpG-only WGBS cannot directly validate non-CpG/hemi effects.
#' S1B's context and strand information must be checked before directional
#' comparison; combining contexts is a descriptive summary, not a CpG-only claim.
register_source("Miodownik2025", "DNA methylation shapes transcription factor binding beyond canonical CpG contexts",
  "https://doi.org/10.1073/pnas.2520814122",
  "Position-/strand-specific protein-binding microarrays; CpG and non-CpG contexts",
  "Direct affinity evidence; check CpG/non-CpG and strand context before comparing with WGBS association.",
  c(methylation_enhanced = "At least one positive S1B effect, no negative S1B effect.",
    methylation_reduced = "At least one negative S1B effect, no positive S1B effect.",
    mixed_position_or_context_effects = "Both positive and negative S1B effects across tested positions/contexts."),
  previous_n = 15L, previous_scope = "earlier directional S1B subset", add_context = FALSE)
loaders$Miodownik2025 <- function() {
  d <- read_excel_input(input_files$Miodownik2025, sheet = "S1B", skip = 1)
  require_columns(d, c("protein", "meth. Effect", "position/s", "reference DNA"), "Miodownik2025")
  p <- clean_protein(d$protein)
  if (length(p) > 1L) for (i in 2:length(p)) if (is.na(p[i])) p[i] <- p[i - 1L]
  d$protein <- p
  d$label <- map_labels(d[["meth. Effect"]], c(
    positive = "methylation_enhanced", negative = "methylation_reduced"
  ), "Miodownik2025")
  groups <- split(d[!is.na(d$protein) & !is.na(d$label), , drop = FALSE],
                  d$protein[!is.na(d$protein) & !is.na(d$label)])
  details <- if (!length(groups)) data.frame() else do.call(rbind, lapply(groups, function(g) {
    data.frame(protein = g$protein[1],
      n_positive_records = sum(g$label == "methylation_enhanced"),
      n_negative_records = sum(g$label == "methylation_reduced"))
  }))
  tab <- collapse_records(d)
  tab$label[tab$label == "context_dependent"] <- "mixed_position_or_context_effects"
  list(table = tab, records = d, detail = details)
}

# ----------------------------- Luo 2021 ----------------------------------
#' DOI: 10.3389/fgene.2021.639461
#' ChIP peaks are overlaid with DNA methylation. Figure 1B shows the FRACTION
#' of peaks with mean methylation >0.6, across five cell lines. Its colors do
#' not measure direct methylation-dependent affinity or an S-statistic sign.
#' Local high/low/intermediate/conflicting labels were manually curated from
#' the figure by the project; no additional numerical thresholds are invented.
#' High-methylation peaks demonstrate occupancy in methylated genomic regions,
#' not preferential binding CAUSED by methylation. Peak averages and intra-motif
#' CpGs are different units. Treat this as regional descriptive evidence.
register_source("Luo2021", "Effects of DNA Methylation on TFs in Human Embryonic Stem Cells",
  "https://doi.org/10.3389/fgene.2021.639461",
  "Descriptive methylation of ChIP peak regions; curated Figure 1B colors",
  "Regional methylation profile, not direct affinity or a conditional differential-binding test.",
  c(high_methylation_peaks = "Local figure extraction classified peak methylation as high.",
    low_methylation_peaks = "Local figure extraction classified peak methylation as low.",
    intermediate_methylation_peaks = "Local figure extraction classified an intermediate pattern.",
    conflicting_across_cell_lines = "Local extraction found differing patterns across cell lines."),
  previous_n = 122L, previous_scope = "earlier curated Figure 1B table")
loaders$Luo2021 <- function() {
  d <- read_csv_input(input_files$Luo2021)
  require_columns(d, c("TF", "Luo2021_color_label"), "Luo2021")
  d$protein <- clean_protein(d$TF)
  d$label <- map_labels(d$Luo2021_color_label, c(
    highmethylation = "high_methylation_peaks", lowmethylation = "low_methylation_peaks",
    intermediate = "intermediate_methylation_peaks", conflicting = "conflicting_across_cell_lines"
  ), "Luo2021")
  package_source(d)
}

# ------------------------------ Hu 2013 ----------------------------------
#' DOI: 10.7554/eLife.00726
#' Purified-protein microarray: methylated DNA probes compete with excess
#' unmethylated counterparts. S1B is the assayed roster; S1C lists positive
#' mCpG-dependent motif hits. Positive supports in vitro mCpG recognition.
#' No recorded hit means no hit under these probes/conditions, NOT preference
#' for unmethylated DNA, no binding, or general methylation insensitivity.
#' The paper describes 1321 TFs + 210 cofactors and 47 positive proteins.
#' Hit count is retained separately; it is not a different biological category.
#' Positive S1C identifiers absent from S1B are retained and flagged for alias
#' review, rather than silently dropped. The assayed roster layout is explicit
#' in HU_S1B_PROTEIN_COLUMN above. No fuzzy identifier mapping is performed.
register_source("Hu2013", "DNA methylation presents distinct binding sites for human transcription factors",
  "https://doi.org/10.7554/eLife.00726",
  "Protein-microarray competition screen of methylated DNA motifs",
  "Positive biochemical mCpG recognition supports a possible mechanism; no-hit is not a negative association.",
  c(mCpG_preferential_hit = "At least one methylated-motif hit recorded in S1C.",
    assayed_no_detectable_mCpG_hit = "Listed as assayed in S1B, with no methylated-motif hit recorded in S1C."),
  previous_n = 47L, previous_scope = "earlier POSITIVE-HIT subset, not the full assayed roster", add_context = FALSE)
loaders$Hu2013 <- function() {
  if (is.null(HU_S1B_PROTEIN_COLUMN)) {
    roster <- read_excel_input(input_files$Hu2013[1], col_names = FALSE)
    p <- unlist(lapply(roster, as.character), use.names = FALSE)
    header_like <- tolower(trimws(p)) %in% c("protein", "gene symbol", "tf name", "transcription factors")
    if (any(header_like)) stop("Hu2013 S1B appears to have headers. Set HU_S1B_PROTEIN_COLUMN explicitly.")
  } else {
    roster <- read_excel_input(input_files$Hu2013[1])
    require_columns(roster, HU_S1B_PROTEIN_COLUMN, "Hu2013 S1B")
    p <- roster[[HU_S1B_PROTEIN_COLUMN]]
  }
  tested <- unique(clean_protein(p))
  tested <- tested[!is.na(tested)]
  # Refuse obvious annotations/numbers in a purported protein-only matrix.
  if (any(!grepl("^[A-Z][A-Z0-9_.-]*$", tested))) {
    stop("Hu2013 S1B contains non-identifier cells. Select its protein column explicitly.")
  }
  hits <- read_excel_input(input_files$Hu2013[2], skip = 1)
  require_columns(hits, c("TF hit", "Binding motif(s)"), "Hu2013 S1C")
  hits$protein <- clean_protein(hits[["TF hit"]])
  positive <- unique(hits$protein[!is.na(hits$protein)])
  all_ids <- sort(unique(c(tested, positive)))
  detail <- data.frame(protein = all_ids, assayed_in_S1B = all_ids %in% tested,
                        positive_in_S1C = all_ids %in% positive)
  detail$n_mCpG_motif_hits <- vapply(all_ids, function(id) {
    text <- paste(hits[["Binding motif(s)"]][!is.na(hits$protein) & hits$protein == id], collapse = ";")
    ids <- regmatches(text, gregexpr("M[0-9]+", text))[[1]]
    length(unique(ids))
  }, integer(1))
  detail$label <- ifelse(detail$positive_in_S1C, "mCpG_preferential_hit", "assayed_no_detectable_mCpG_hit")
  if (any(!detail$assayed_in_S1B)) warning("Hu2013: positive identifiers absent from S1B; inspect source_details$Hu2013.")
  list(table = detail[, c("protein", "label")],
       records = list(assay_roster = roster, positive_hits = hits), detail = detail)
}

# ----------------------------- Grau 2023 ---------------------------------
#' DOI: 10.1093/nar/gkad693 (MeDeMo)
#' Compares TF binding prediction with/without methylation-aware sequence
#' models, including intra-motif dependencies and cross-cell-type evaluation.
#' This script uses the project's CLEANED S3 sheet and its y/n/i/NA encoding.
#' These codes are extraction conventions, not assumed universal author labels.
#' y = improved prediction, n = no improvement, i = inconsistent improvement,
#' literal NA = not testable in the extraction (single cell type). A genuinely
#' blank code instead remains missing and is not counted as a negative result.
#' Improved prediction establishes information content, not effect direction:
#' do NOT translate y to methyl-plus or n to methyl-minus.
register_source("Grau2023", "Widespread effects of DNA methylation and intra-motif dependencies revealed by novel transcription factor binding models",
  "https://doi.org/10.1093/nar/gkad693",
  "MeDeMo methylation-aware binding prediction; local cleaned S3 encoding",
  "Tests usefulness of methylation for prediction, not positive/negative association; direction cannot be inferred from y/n.",
  c(methylation_improves_prediction = "Local code y: methylation improves prediction.",
    no_methylation_prediction_improvement = "Local code n: no prediction improvement under the evaluated scheme.",
    inconsistent_prediction_improvement = "Local code i: inconsistent improvement across evaluated settings.",
    not_testable_single_cell_type = "Literal local code NA: insufficient cell-type coverage for this evaluation."),
  previous_n = 335L, previous_scope = "earlier cleaned S3 table")
loaders$Grau2023 <- function() {
  d <- read_excel_input(input_files$Grau2023, sheet = "Table_S3_clean")
  require_columns(d, c("protein", "Grau2023_methylation_model_code"), "Grau2023")
  d$protein <- clean_protein(d$protein)
  d$label <- map_labels(d$Grau2023_methylation_model_code, c(
    y = "methylation_improves_prediction", n = "no_methylation_prediction_improvement",
    i = "inconsistent_prediction_improvement", na = "not_testable_single_cell_type"
  ), "Grau2023")
  package_source(d)
}

# ----------------------------- Song 2021 ---------------------------------
#' DOI: 10.1038/s41467-021-20950-w
#' DAPPL (digital affinity profiling via proximity ligation) compares TF binding
#' to random DNA libraries with cytosine modifications. This extraction includes
#' ONLY symmetric mC calls; hmC/fC/caC and hemi-modified calls are not pooled.
#' Enhanced/suppressed describe modified-versus-unmodified binding; bimodal means
#' opposing effects in different sequence contexts. Unaffected is assay-specific.
#' No data is an explicit missing-evidence class, never equivalent to unaffected.
#' Direct binding evidence can support interpretation, but does not reproduce
#' cellular competition, state matching, or the exclusive-peak S statistic.
register_source("Song2021", "An all-to-all approach to the identification of sequence-specific readers for epigenetic DNA modifications on cytosine",
  "https://doi.org/10.1038/s41467-021-20950-w",
  "In vitro DAPPL; curated symmetric-5mC subset",
  "Direct symmetric-mC preference versus cellular association; other modifications and hemi-calls excluded.",
  c(methylation_enhanced = "Symmetric mC enhances binding in the retained assay contexts.",
    methylation_suppressed = "Symmetric mC suppresses binding in the retained assay contexts.",
    bimodal = "Enhancement and suppression depend on sequence context.",
    unaffected = "No effect detected in the assayed contexts.",
    no_data = "No reported symmetric-mC classification; not an unaffected call."),
  previous_n = 61L, previous_scope = "earlier symmetric-mC extraction (including any explicit no-data rows)")
loaders$Song2021 <- function() {
  d <- read_csv_input(input_files$Song2021)
  require_columns(d, c("protein", "Song2021_TF_raw", "Song2021_mC_call"), "Song2021")
  d$protein <- clean_protein(d$protein)
  d$label <- map_labels(d$Song2021_mC_call, c(
    enhanced = "methylation_enhanced", suppressed = "methylation_suppressed",
    bimodal = "bimodal", unaffected = "unaffected", nodata = "no_data", na = "no_data"
  ), "Song2021")
  package_source(d)
}

# --------------------------- Kaluscha 2022 -------------------------------
#' DOI: 10.1038/s41588-022-01241-6, Extended Data Figure 5b
#' Motif enrichment in ATAC peaks gaining accessibility in DNMT-TKO versus WT
#' neurons. This is a motif-level candidate list, NOT individual binding or
#' methylation-sensitivity validation for every named TF. Related TFs share
#' motifs, and the experiment is in mouse-derived cells. Uppercasing identifiers
#' does not establish a one-to-one human ortholog or protein identity.
#' The 45 labels below are copied from the existing PROJECT transcription.
#' Figure 5a reports 49 enriched motifs, which is a different unit. This script
#' does NOT pretend the 45 transcribed names are a complete 49-motif inventory.
#' Candidate membership provides indirect context for Batyrev, not a signed call.
register_source("Kaluscha2022", "Evidence that direct inhibition of transcription factor binding is the prevailing mode of gene and repeat repression by DNA methylation",
  "https://doi.org/10.1038/s41588-022-01241-6",
  "Motif enrichment in DNMT-TKO-specific neuronal ATAC peaks; manual Figure 5b extraction",
  "Indirect motif candidates, shared-motif and species caveats; not per-protein directional validation.",
  c(candidate_enriched_motif = "Named motif candidate enriched in DNMT-TKO-specific ATAC peaks; not individual TF validation."),
  previous_n = 45L, previous_scope = "project's manual Figure 5b label list", add_context = FALSE)
loaders$Kaluscha2022 <- function() {
  protein <- c("EGR3", "NRF1", "ELK1", "ETS1", "ERG", "PAX1", "GMEB1", "ATF4",
    "JUN", "CREB1", "JUNB", "JUND", "FOSL2", "FOSB", "FOSL1", "CREB5", "ATF7",
    "ATF1", "CREM", "CREB3", "MLX", "CTCF", "E2F2", "YY1", "YY2", "NEUROG2",
    "TGIF2", "MYF6", "SRY", "FOXF2", "FOXP1", "FOXP2", "FOXK1", "FOXD1", "FOXO3",
    "FOXP3", "FOXG1", "FOXJ2", "ONECUT1", "ONECUT2", "CUX1", "CUX2", "DUX", "NFYB", "NFYA")
  package_source(data.frame(protein = protein, label = "candidate_enriched_motif"))
}

# ------------------------ Batyrev: your measurement ----------------------
#' From permutation_test_v4.R:
#'   delta = methylation(biosample1) - methylation(biosample2)
#'   S = mean(delta at sample1-only sites) - mean(delta at sample2-only sites)
#' Only CpGs with the SAME chromatin-state assignment in both biosamples enter
#' a state-specific comparison. Shared-bound sites do not enter this S contrast.
#' Positive S supports relatively higher methylation in the bound condition;
#' negative S supports relatively lower methylation. This is an observational
#' binding-associated contrast, not proof that methylation causes binding.
#'
#' Read the FINAL QC table (selected motif, >=50 CpGs in each exclusive group,
#' selected experiments). Preserve its original globally corrected q-values.
#' Re-derive row labels from tested, S and saved q (threshold 0.05), avoiding the
#' old literature script's stale sig_direction and wrong nonsignificant spelling.
#' No new FDR correction and no new >=10% usable filter are performed here.
#'
#' Protein rule: any positive + any negative => both_directions, even 10 vs 1.
#' Any significant direction with no opposite => higher/lower association.
#' No significant tested row => no_significant_association. Untested-only
#' proteins are omitted, not called nonsignificant. State1 filters BEFORE this
#' protein summary but AFTER the original QC global FDR correction.
qc_candidates <- file.path(QC_DIR, c(
  "stratified_test_qc_n50_best_experiments_FDR.rds",
  "stratified_test_qc_n50_best_experiments_FDR.xlsx",
  "stratified_test_qc_n50_best_experiments_FDR.csv"
))
existing_qc <- qc_candidates[file.exists(qc_candidates)]
qc_file <- if (length(existing_qc)) existing_qc[1] else qc_candidates[1]
qc_cache <- NULL
read_qc <- function() {
  if (!is.null(qc_cache)) return(qc_cache)
  if (!file.exists(qc_file)) stop("Missing input: ", qc_file)
  d <- switch(tolower(tools::file_ext(qc_file)),
    rds = as.data.frame(readRDS(qc_file)),
    xlsx = read_excel_input(qc_file), csv = read_csv_input(qc_file))
  require_columns(d, c("protein", "chromatin_state", "tested", "observed_S_statistic", "q_value_two_sided"), "Batyrev QC")
  d$protein <- clean_protein(d$protein)
  test_text <- tolower(trimws(as.character(d$tested)))
  if (any(!is.na(test_text) & !test_text %in% c("true", "false", "t", "f", "1", "0"))) stop("Unrecognized tested values.")
  d$tested <- test_text %in% c("true", "t", "1")
  if (!is.numeric(d$observed_S_statistic) || !is.numeric(d$q_value_two_sided)) stop("S and q columns must be numeric.")
  q <- d$q_value_two_sided
  if (any(!is.na(q) & (!is.finite(q) | q < 0 | q > 1))) stop("Invalid saved q-values.")
  if (any(d$tested & (!is.finite(d$observed_S_statistic) | is.na(q)))) stop("Tested QC rows lack finite S or saved q-values.")
  d$label <- ifelse(!d$tested, NA_character_, ifelse(
    q < 0.05 & d$observed_S_statistic > 0, "higher_methylation_association", ifelse(
    q < 0.05 & d$observed_S_statistic < 0, "lower_methylation_association", "no_significant_association")))
  qc_cache <<- d
  d
}
summarize_batyrev <- function(scope) {
  d <- read_qc()
  if (scope == "state1") d <- d[!is.na(d$chromatin_state) & as.character(d$chromatin_state) == "1", , drop = FALSE]
  d <- d[d$tested & !is.na(d$protein), , drop = FALSE]
  groups <- split(d, d$protein)
  details <- if (!length(groups)) data.frame() else do.call(rbind, lapply(groups, function(g) {
    p <- sum(g$label == "higher_methylation_association")
    n <- sum(g$label == "lower_methylation_association")
    label <- if (p > 0 && n > 0) "both_directions" else if (p > 0) "higher_methylation_association" else
      if (n > 0) "lower_methylation_association" else "no_significant_association"
    data.frame(protein = g$protein[1], label = label, n_tested = nrow(g),
      n_significant_positive = p, n_significant_negative = n,
      n_not_significant = sum(g$label == "no_significant_association"))
  }))
  tab <- if (!nrow(details)) empty_result() else details[, c("protein", "label")]
  list(table = tab, records = d, detail = details)
}
for (scope in c("state1", "all_states")) {
  id <- paste0("Batyrev_", scope)
  register_source(id, paste("Batyrev QC:", scope), "project permutation_test_v4.R / QC_permutation_test_v4.R",
    "State-matched exclusive-binding-site methylation contrast; saved QC global FDR",
    "Own reference result; state-1 and all-state summaries must remain separate.",
    c(higher_methylation_association = "At least one significant positive S and no significant negative S.",
      lower_methylation_association = "At least one significant negative S and no significant positive S.",
      both_directions = "At least one significant S in each direction; no majority vote.",
      no_significant_association = "Tested rows exist but none has q < 0.05 with nonzero S."),
    external = FALSE, add_context = FALSE)
  input_files[[id]] <- qc_file
}
loaders$Batyrev_state1 <- function() summarize_batyrev("state1")
loaders$Batyrev_all_states <- function() summarize_batyrev("all_states")

# ------------------------- Run all source loaders ------------------------
paper_tables <- list()
source_records <- list()
source_details <- list()
import_status <- data.frame()
for (id in names(loaders)) {
  paths <- input_files[[id]]
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    status <- "missing_input"
    reason <- paste(missing, collapse = "; ")
    result <- NULL
  } else {
    result <- tryCatch(loaders[[id]](), error = function(e) e)
    status <- if (inherits(result, "error")) "import_error" else "loaded"
    reason <- if (status == "import_error") conditionMessage(result) else ""
  }
  if (status != "loaded") {
    if (!ALLOW_PARTIAL_INPUTS) stop(id, ": ", reason)
    message(id, " [", status, "]: ", reason)
    result <- list(table = empty_result(), records = NULL, detail = NULL)
  }
  tab <- result$table
  stopifnot(identical(names(tab), c("protein", "label")), !anyDuplicated(tab$protein),
            !anyNA(tab$protein), !anyNA(tab$label))
  known <- label_dictionary$label[label_dictionary$source == id]
  stopifnot(all(tab$label %in% known))
  paper_tables[[id]] <- tab
  # Single-bracket assignment retains a named NULL slot for unavailable inputs.
  source_records[id] <- list(result$records)
  source_details[id] <- list(result$detail)
  import_status <- rbind(import_status, data.frame(source = id, status = status, detail = reason))
}

# Convenient variables requested by the user: each is protein + label only.
yin2017_results <- paper_tables$Yin2017
jams2022_results <- paper_tables$JAMS2022
miodownik2025_results <- paper_tables$Miodownik2025
luo2021_results <- paper_tables$Luo2021
hu2013_results <- paper_tables$Hu2013
grau2023_results <- paper_tables$Grau2023
song2021_results <- paper_tables$Song2021
kaluscha2022_results <- paper_tables$Kaluscha2022
batyrev_state1_results <- paper_tables$Batyrev_state1
batyrev_all_states_results <- paper_tables$Batyrev_all_states
batyrev_results <- if (PRIMARY_BATYREV_SCOPE == "state1") batyrev_state1_results else batyrev_all_states_results

# ------------------------ Counts and comparison tables -------------------
# n_entries = rows in the final two-column table = n_unique_proteins, because
# this workflow deliberately enforces one row per identifier per source.
# n_observed_categories = categories actually used by that table, including
# explicit no-data/not-testable categories. Counts are NOT entire-paper totals.
# n_base_categories_documented excludes the workflow-only context_dependent.
# Missing labels in a loaded input are counted as excluded records when that
# input is a data frame. Hu uses a roster + hit table, so this count is NA.
paper_summary <- do.call(rbind, lapply(names(paper_tables), function(id) {
  tab <- paper_tables[[id]]
  row <- import_status[import_status$source == id, , drop = FALSE]
  loaded <- row$status == "loaded"
  records <- source_records[[id]]
  data.frame(source = id, status = row$status,
    n_entries = if (loaded) nrow(tab) else NA_integer_,
    n_unique_proteins = if (loaded) length(unique(tab$protein)) else NA_integer_,
    n_observed_categories = if (loaded) length(unique(tab$label)) else NA_integer_,
    n_input_records = if (loaded && is.data.frame(records)) nrow(records) else NA_integer_,
    n_records_excluded_missing_protein_or_label = if (loaded && is.data.frame(records))
      sum(is.na(records$protein) | is.na(records$label)) else NA_integer_,
    categories_observed = if (loaded) paste(sort(unique(tab$label)), collapse = "; ") else NA_character_)
}))
paper_summary <- merge(paper_summary, paper_metadata, by = "source", sort = FALSE)
paper_summary <- paper_summary[match(names(paper_tables), paper_summary$source), , drop = FALSE]
rownames(paper_summary) <- NULL
paper_summary$n_explicit_no_data_or_not_testable <- vapply(paper_summary$source, function(id) {
  if (import_status$status[match(id, import_status$source)] != "loaded") return(NA_integer_)
  sum(paper_tables[[id]]$label %in% c("no_data", "not_testable_single_cell_type"))
}, integer(1))
label_counts <- label_dictionary
label_counts$n_proteins <- vapply(seq_len(nrow(label_counts)), function(i) {
  id <- label_counts$source[i]
  if (import_status$status[match(id, import_status$source)] != "loaded") return(NA_integer_)
  sum(paper_tables[[id]]$label == label_counts$label[i])
}, integer(1))
all_paper_results <- do.call(rbind, lapply(names(paper_tables), function(id) {
  tab <- paper_tables[[id]]
  data.frame(source = rep(id, nrow(tab)), tab, row.names = NULL)
}))
rownames(all_paper_results) <- NULL
comparison_wide <- data.frame(protein = sort(unique(all_paper_results$protein)))
for (id in names(paper_tables)) {
  tab <- paper_tables[[id]]
  comparison_wide[[id]] <- tab$label[match(comparison_wide$protein, tab$protein)]
}
# NA in comparison_wide means no imported classification, not no-effect.
# Check import_status to distinguish a missing source from an absent protein.
input_manifest <- do.call(rbind, lapply(names(input_files), function(id) {
  p <- input_files[[id]]
  if (!length(p)) return(data.frame(source = id, path = "embedded project transcription", exists = TRUE,
                                   md5 = NA_character_, modified_utc = NA_character_))
  info <- file.info(p)
  data.frame(source = id, path = p, exists = file.exists(p),
    md5 = unname(tools::md5sum(p)),
    modified_utc = format(info$mtime, tz = "UTC", usetz = TRUE))
}))

# ------------------------------- Export ----------------------------------
if (WRITE_OUTPUTS) {
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(x, stem) {
    saveRDS(x, file.path(OUTPUT_DIR, paste0(stem, ".rds")))
    write.csv(x, file.path(OUTPUT_DIR, paste0(stem, ".csv")), row.names = FALSE, na = "")
  }
  for (id in names(paper_tables)) save_table(paper_tables[[id]], paste0(id, "_protein_labels"))
  for (name in c("paper_summary", "label_counts", "label_dictionary", "paper_metadata",
                 "all_paper_results", "comparison_wide", "import_status", "input_manifest")) {
    save_table(get(name), name)
  }
  saveRDS(source_records, file.path(OUTPUT_DIR, "source_records.rds"))
  saveRDS(source_details, file.path(OUTPUT_DIR, "source_details.rds"))
  saveRDS(list(primary_batyrev_scope = PRIMARY_BATYREV_SCOPE,
               original_q_values_preserved = TRUE, threshold = 0.05,
               extra_usable_percentage_filter = FALSE, project_dir = PROJECT_DIR,
               hu_s1b_column = HU_S1B_PROTEIN_COLUMN),
          file.path(OUTPUT_DIR, "analysis_settings.rds"))
  writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))
  message("Saved outputs to: ", OUTPUT_DIR)
}
print(paper_summary[, c("source", "status", "n_entries", "n_observed_categories",
                        "n_base_categories_documented", "previous_run_n_proteins")], row.names = FALSE)
message("Primary batyrev_results scope: ", PRIMARY_BATYREV_SCOPE)
if (any(import_status$status != "loaded")) {
  warning("Partial run: inspect import_status. Unavailable sources have NA counts and empty protein/label tables.")
}
