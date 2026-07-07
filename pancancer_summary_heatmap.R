suppressMessages({
  needed  <- c("readxl","dplyr","pheatmap","RColorBrewer",
               "data.table","scales","grid","openxlsx")
  new_pkg <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
  if (length(new_pkg)) install.packages(new_pkg, quiet = TRUE)
})
library(data.table); library(readxl);      library(dplyr)
library(pheatmap);   library(RColorBrewer); library(scales)
library(grid);       library(openxlsx)

MIN_SAMPLES_PER_CONDITION <- 3

DELTA_ZOOM <- 0.5

REFERENCE_PANEL_SIZE <- 2000
REFERENCE_PANEL_SEED <- 42

SIG_Q_FULL <- 0.05
SIG_Q_NONE <- 0.20

LOG2FC_MIN           <- 1
MIN_CANCERS_W_EFFECT <- 2

TOP_N_MAIN <- 50

Z_CAP  <- 2
Z_BREAKS <- seq(-Z_CAP, Z_CAP, length.out = 301)
Z_LEG_AT <- c(-2, -1, 0, 1, 2)

rna_dir       <- "path/to/your/data"
path_tpm      <- file.path(rna_dir, "pan_cancer_tpm_T.tsv")
path_annot    <- file.path(rna_dir, "gene_annotation.tsv")
path_genelist <- "path/to/your/gene_list.xlsx"
path_out_dir  <- "path/to/your/output_folder"
path_uuid_map <- file.path(rna_dir, "uuid_to_barcode_map.tsv")
dir.create(path_out_dir, recursive = TRUE, showWarnings = FALSE)

mem_gc <- function(lbl = "") {
  invisible(gc(verbose = FALSE))
  if (nchar(lbl) > 0) cat("  [GC:", lbl, "]\n")
}

heatmap_colours <- colorRampPalette(
  c("#08122B","#1A3A6B","#2E6DB4","#8AB4D8",
    "#FFFFFF",
    "#E8907A","#B83232","#7A0C0C","#3D0000")
)(300)

NA_COLOUR   <- "#9E9E9E"

cat(strrep("=", 70), "\nSTEP 1 — Gene annotation\n", strrep("=", 70), "\n")

annot         <- fread(path_annot, sep="\t", data.table=FALSE,
                       select=c("gene_id","gene_name"))
annot$gene_id <- sub("\\..*$", "", annot$gene_id)
annot         <- annot[!duplicated(annot$gene_id), ]
ens2sym       <- setNames(annot$gene_name, annot$gene_id)
sym2ens       <- setNames(annot$gene_id,   annot$gene_name)
cat("Annotation loaded:", nrow(annot), "genes\n\n")
rm(annot); mem_gc("annotation")

cat(strrep("=", 70), "\nSTEP 2 — Gene list\n", strrep("=", 70), "\n")

wb_sheets  <- excel_sheets(path_genelist)
comb_sheet <- wb_sheets[grepl("combined", wb_sheets, ignore.case=TRUE)][1]
if (is.na(comb_sheet)) comb_sheet <- wb_sheets[1]
cat("Sheet:", comb_sheet, "\n")
raw_gl <- read_excel(path_genelist, sheet = comb_sheet)

genes_ALL <- unique(trimws(na.omit(as.character(unlist(raw_gl)))))
genes_ALL <- genes_ALL[genes_ALL != "" & toupper(genes_ALL) != "NA"]

cat("Genes loaded:", length(genes_ALL), "\n\n")
rm(raw_gl); mem_gc("gene list")

cat(strrep("=", 70), "\nSTEP 3 — Sample metadata & classification\n", strrep("=", 70), "\n")

meta_cols <- c("sample_id", "cancer_type", "sample_group")
tpm_hdr   <- fread(path_tpm, sep="\t", nrows=0, data.table=FALSE)
meta_idx  <- which(colnames(tpm_hdr) %in% meta_cols); rm(tpm_hdr)

tpm_meta <- fread(path_tpm, sep="\t", select=meta_idx, data.table=FALSE)
cat("Total samples in file:", nrow(tpm_meta), "\n")

uuid_map <- fread(path_uuid_map, sep="\t", data.table=FALSE)
stopifnot(all(c("tcga_barcode","sample_uuid") %in% colnames(uuid_map)))

n_map_dupe_uuid <- sum(duplicated(uuid_map$sample_uuid))
if (n_map_dupe_uuid > 0) {
  cat("WARNING:", n_map_dupe_uuid, "duplicate sample_uuid(s) in mapping file — deduplicating.\n")
  uuid_map <- uuid_map[!duplicated(uuid_map$sample_uuid), ]
}

n_before_map <- nrow(tpm_meta)
tpm_meta <- merge(tpm_meta, uuid_map[, c("sample_uuid","tcga_barcode")],
                  by.x="sample_id", by.y="sample_uuid", all.x=TRUE)
stopifnot(nrow(tpm_meta) == n_before_map)

n_unmapped <- sum(is.na(tpm_meta$tcga_barcode))
cat("UUID -> barcode: matched", n_before_map - n_unmapped, "/", n_before_map, "samples")
if (n_unmapped > 0) cat(" |", n_unmapped, "unmapped (assigned synthetic ID)\n") else cat(" | all mapped\n")

tpm_meta$patient_id <- ifelse(
  !is.na(tpm_meta$tcga_barcode),
  substr(tpm_meta$tcga_barcode, 1, 12),
  paste0("UNMAPPED_", tpm_meta$sample_id)
)

classify_brca <- function(sg) {
  sgl <- tolower(trimws(sg))
  dplyr::case_when(
    grepl("solid_tissue_normal", sgl) | sgl == "normal"               ~ "Normal",
    grepl("primary_tumor", sgl) | grepl("primary.?solid.?tumor", sgl) ~ "Tumor",
    TRUE                                                               ~ "EXCLUDE"
  )
}
classify_other <- function(sg) {
  sgl <- tolower(trimws(sg))
  dplyr::case_when(
    grepl("solid_tissue_normal", sgl) | sgl == "normal" ~ "Normal",
    TRUE                                                 ~ "Tumor"
  )
}

brca_idx <- tpm_meta$cancer_type == "BRCA"
tpm_meta$Condition <- NA_character_
tpm_meta$Condition[ brca_idx] <- classify_brca(tpm_meta$sample_group[ brca_idx])
tpm_meta$Condition[!brca_idx] <- classify_other(tpm_meta$sample_group[!brca_idx])

cat("\n── BRCA classification breakdown ───────────────────────────────────────\n")
print(table(tpm_meta$sample_group[brca_idx], tpm_meta$Condition[brca_idx]))

brca_all   <- tpm_meta[brca_idx, ]
dup_report <- brca_all |>
  dplyr::group_by(patient_id) |>
  dplyr::summarise(
    n_samples    = dplyr::n(),
    sample_types = paste(sort(unique(sample_group)), collapse = "; "),
    sample_ids   = paste(sort(sample_id), collapse = "; "),
    .groups = "drop"
  ) |>
  dplyr::filter(n_samples > 1) |>
  dplyr::arrange(dplyr::desc(n_samples))

cat("\n── BRCA patients with >1 sample (", nrow(dup_report), "found) ─────────\n")
if (nrow(dup_report) > 0) {
  dup_csv <- file.path(path_out_dir, "BRCA_patient_duplicates_report.csv")
  write.csv(dup_report, dup_csv, row.names = FALSE)
  cat("Report written to:", dup_csv, "\n")
}

n_brca_before <- sum(brca_idx)
tpm_meta <- tpm_meta[!(tpm_meta$cancer_type == "BRCA" & tpm_meta$Condition == "EXCLUDE"), ]
cat("\nBRCA: hard-excluded",
    n_brca_before - sum(tpm_meta$cancer_type == "BRCA"),
    "Metastatic/Recurrent/ambiguous samples\n")

tpm_meta <- tpm_meta[order(tpm_meta$sample_id), ]
dup_key  <- paste0(tpm_meta$patient_id, "_", tpm_meta$cancer_type, "_", tpm_meta$Condition)
n_before <- nrow(tpm_meta)
tpm_meta <- tpm_meta[!duplicated(dup_key), ]
cat("Dedup: removed", n_before - nrow(tpm_meta), "duplicate same-condition samples\n")

sc <- tpm_meta |>
  dplyr::group_by(cancer_type, Condition) |>
  dplyr::summarise(n = dplyr::n(), .groups="drop")

cancers_with_enough <- sc |>
  dplyr::filter(n >= MIN_SAMPLES_PER_CONDITION) |>
  dplyr::group_by(cancer_type) |>
  dplyr::filter(dplyr::n_distinct(Condition) == 2) |>
  dplyr::pull(cancer_type) |> unique() |> sort()

cat("\nCancers retained (>=", MIN_SAMPLES_PER_CONDITION,
    "samples in BOTH conditions):", length(cancers_with_enough), "\n")
cat(" ", paste(cancers_with_enough, collapse=", "), "\n")

tpm_meta <- tpm_meta[tpm_meta$cancer_type %in% cancers_with_enough, ]

cat("\nFinal sample counts per cancer:\n")
sc_final <- tpm_meta |>
  dplyr::group_by(cancer_type, Condition) |>
  dplyr::summarise(n = dplyr::n(), .groups="drop")
sc_wide <- reshape(as.data.frame(sc_final),
                   idvar="cancer_type", timevar="Condition", direction="wide")
colnames(sc_wide) <- gsub("n\\.", "", colnames(sc_wide))
sc_wide[is.na(sc_wide)] <- 0
sc_wide <- sc_wide[order(sc_wide$cancer_type), ]
print(sc_wide, row.names=FALSE)

brca_row <- sc_wide[sc_wide$cancer_type == "BRCA", ]
cat("\nBRCA final — Normal:", brca_row$Normal,
    "| Tumor:", brca_row$Tumor,
    "| TOTAL:", brca_row$Normal + brca_row$Tumor, "\n\n")

retained_ids <- tpm_meta$sample_id
mem_gc("metadata")

cat(strrep("=", 70), "\nSTEP 4 — Reading TPM data\n", strrep("=", 70), "\n")

tpm_hdr2           <- fread(path_tpm, sep="\t", nrows=0, data.table=FALSE)
all_cols2          <- colnames(tpm_hdr2); rm(tpm_hdr2)
all_cols2_stripped <- sub("\\..*$", "", all_cols2)

gene_ens_exact <- unique(c(
  names(ens2sym)[ens2sym %in% genes_ALL],
  names(ens2sym)[tolower(ens2sym) %in% tolower(genes_ALL)]
))

gene_idx <- sort(unique(c(
  which(all_cols2 %in% gene_ens_exact),
  which(all_cols2_stripped %in% gene_ens_exact),
  which(all_cols2 %in% genes_ALL),
  which(tolower(all_cols2) %in% tolower(genes_ALL))
)))

meta_idx2 <- which(all_cols2 %in% meta_cols)
cat("Gene columns found:", length(gene_idx), "/ target:", length(genes_ALL), "\n")

set.seed(REFERENCE_PANEL_SEED)
gene_ens_stripped  <- unique(c(gene_ens_exact, sub("\\..*$", "", gene_ens_exact)))
ref_pool_stripped <- setdiff(all_cols2_stripped,
                             c(gene_ens_stripped,
                               all_cols2_stripped[meta_idx2],
                               ""))
ref_pool_stripped <- ref_pool_stripped[!is.na(ref_pool_stripped) &
                                         grepl("^ENSG", ref_pool_stripped)]
ref_panel_n  <- min(REFERENCE_PANEL_SIZE, length(ref_pool_stripped))
ref_ens_ids  <- sample(ref_pool_stripped, ref_panel_n)

ref_idx <- sort(unique(which(all_cols2_stripped %in% ref_ens_ids)))
cat("Reference panel for global-shift correction:", length(ref_idx),
    "genes (target", REFERENCE_PANEL_SIZE, ")\n")

stopifnot(length(ref_idx) >= 100)

gene_cols_orig <- all_cols2[gene_idx]
ref_cols_orig <- all_cols2[ref_idx]

tpm_sub <- fread(path_tpm, sep="\t",
                 select = sort(unique(c(meta_idx2, gene_idx, ref_idx))),
                 data.table = FALSE)
tpm_sub <- tpm_sub[tpm_sub$sample_id %in% retained_ids, ]

cols_to_drop <- intersect(colnames(tpm_sub), c("cancer_type", "sample_group"))
if (length(cols_to_drop)) tpm_sub <- tpm_sub[, !colnames(tpm_sub) %in% cols_to_drop]

tpm_sub <- merge(tpm_sub,
                 tpm_meta[, c("sample_id","Condition","cancer_type","patient_id")],
                 by="sample_id", all.x=TRUE)

stopifnot("cancer_type" %in% colnames(tpm_sub),
          "Condition"   %in% colnames(tpm_sub))

cat("Expression rows loaded:", nrow(tpm_sub), "\n\n")
mem_gc("tpm read")

cat(strrep("=", 70), "\nSTEP 5 — log2(TPM+1)\n", strrep("=", 70), "\n")

NON_GENE <- c(meta_cols, "Condition", "cancer_type", "patient_id")

expr_cols <- intersect(colnames(tpm_sub), gene_cols_orig)
expr_log  <- log2(as.matrix(tpm_sub[, expr_cols, drop=FALSE]) + 1)

col_syms <- ens2sym[sub("\\..*$", "", colnames(expr_log))]
col_syms[is.na(col_syms)] <- colnames(expr_log)[is.na(col_syms)]

if (any(duplicated(col_syms))) {
  vars     <- apply(expr_log, 2, var, na.rm=TRUE)
  keep_idx <- tapply(seq_along(col_syms), col_syms,
                     function(i) i[which.max(vars[i])])
  keep_idx <- sort(unlist(keep_idx))
  expr_log <- expr_log[, keep_idx, drop=FALSE]
  col_syms <- col_syms[keep_idx]
}
colnames(expr_log) <- col_syms
rownames(expr_log) <- tpm_sub$sample_id
cat("Gene expression matrix:", nrow(expr_log), "samples x", ncol(expr_log), "genes\n")

ref_expr_cols <- intersect(colnames(tpm_sub), ref_cols_orig)
cat("Reference panel columns matched into tpm_sub:", length(ref_expr_cols),
    "(expected ~", length(ref_idx), ")\n")

if (length(ref_expr_cols) < 50) {
  stop(paste0(
    "FATAL: Only ", length(ref_expr_cols), " reference panel columns matched into tpm_sub.\n",
    "This means ref_cols_orig column names don't match tpm_sub column names.\n",
    "Inspect head(ref_cols_orig) vs head(colnames(tpm_sub)) and check version suffix handling."
  ))
}

ref_log       <- log2(as.matrix(tpm_sub[, ref_expr_cols, drop=FALSE]) + 1)
rownames(ref_log) <- tpm_sub$sample_id
cat("Reference matrix:", nrow(ref_log), "samples x", ncol(ref_log), "genes\n\n")

cat(strrep("=", 70), "\nSTEP 5b — Per-sample QC: outlier flagging\n", strrep("=", 70), "\n")

OUTLIER_Z_THRESH <- 2.5

sample_qc <- data.frame(
  sample_id   = tpm_sub$sample_id,
  cancer_type = tpm_sub$cancer_type,
  Condition   = tpm_sub$Condition,
  mean_expr   = rowMeans(expr_log, na.rm = TRUE)
)

sample_qc <- sample_qc |>
  dplyr::group_by(cancer_type, Condition) |>
  dplyr::mutate(
    grp_n    = dplyr::n(),
    grp_mean = mean(mean_expr, na.rm = TRUE),
    grp_sd   = sd(mean_expr, na.rm = TRUE),
    z        = ifelse(grp_sd > 0, (mean_expr - grp_mean) / grp_sd, 0)
  ) |>
  dplyr::ungroup()

outlier_flags <- sample_qc |>
  dplyr::filter(abs(z) >= OUTLIER_Z_THRESH) |>
  dplyr::arrange(cancer_type, Condition, dplyr::desc(abs(z)))

cat("Flagged", nrow(outlier_flags), "outlier sample(s) at |z| >=", OUTLIER_Z_THRESH, "\n")
if (nrow(outlier_flags) > 0) {
  qc_csv <- file.path(path_out_dir, "sample_QC_outlier_report.csv")
  write.csv(outlier_flags, qc_csv, row.names = FALSE)
  cat("QC report written to:", qc_csv, "\n")
}
cat("\nSmall Normal-group cancers (n < 15):\n")
if ("Normal" %in% colnames(sc_wide)) {
  print(sc_wide[sc_wide$Normal < 15, ], row.names = FALSE)
}
cat("\n")

cat(strrep("=", 70), "\nSTEP 6 — log2FC + Wilcoxon significance per cancer\n", strrep("=", 70), "\n")

n_genes   <- ncol(expr_log)
n_cancers <- length(cancers_with_enough)

col_medians <- function(m) apply(m, 2, median, na.rm = TRUE)

fc_mat   <- matrix(NA_real_, nrow=n_genes, ncol=n_cancers,
                   dimnames=list(colnames(expr_log), cancers_with_enough))
pval_mat <- matrix(NA_real_, nrow=n_genes, ncol=n_cancers,
                   dimnames=list(colnames(expr_log), cancers_with_enough))

cat("Running Wilcoxon rank-sum tests (", n_genes, "genes \u00d7", n_cancers, "cancers) ...\n")

for (ct in cancers_with_enough) {
  idx_N <- which(tpm_sub$cancer_type == ct & tpm_sub$Condition == "Normal")
  idx_T <- which(tpm_sub$cancer_type == ct & tpm_sub$Condition == "Tumor")
  if (!length(idx_N) || !length(idx_T)) next

  fc_mat[, ct] <- col_medians(expr_log[idx_T, , drop=FALSE]) -
    col_medians(expr_log[idx_N, , drop=FALSE])

  tumor_block  <- expr_log[idx_T, , drop=FALSE]
  normal_block <- expr_log[idx_N, , drop=FALSE]
  pval_mat[, ct] <- vapply(seq_len(n_genes), function(g) {
    x <- tumor_block[, g]; y <- normal_block[, g]
    if (all(is.na(x)) || all(is.na(y))) return(NA_real_)
    tryCatch(
      suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value),
      error = function(e) NA_real_
    )
  }, numeric(1))
}

qval_mat <- matrix(p.adjust(as.vector(pval_mat), method = "BH"),
                   nrow = n_genes, ncol = n_cancers,
                   dimnames = dimnames(pval_mat))

n_tested <- sum(!is.na(pval_mat))
n_sig    <- sum(qval_mat < 0.05, na.rm = TRUE)
cat("Tests run:", n_tested, "| q < 0.05:", n_sig,
    sprintf("(%.1f%%)\n\n", 100 * n_sig / n_tested))

all_na <- rowSums(!is.na(fc_mat)) == 0
if (any(all_na)) {
  cat("WARNING — genes with no FC data (dropped):",
      paste(rownames(fc_mat)[all_na], collapse=", "), "\n")
  fc_mat   <- fc_mat[!all_na, , drop=FALSE]
  pval_mat <- pval_mat[!all_na, , drop=FALSE]
  qval_mat <- qval_mat[!all_na, , drop=FALSE]
}

write.csv(round(fc_mat, 4),
          file.path(path_out_dir, "log2FC_per_gene_per_cancer.csv"))
cat("Raw log2FC table written.\n\n")
mem_gc("log2FC")

cat(strrep("=", 70), "\nSTEP 6b — Global-shift correction (FIX 1)\n", strrep("=", 70), "\n")

global_shift <- setNames(rep(NA_real_, n_cancers), cancers_with_enough)

for (ct in cancers_with_enough) {
  idx_N <- which(tpm_sub$cancer_type == ct & tpm_sub$Condition == "Normal")
  idx_T <- which(tpm_sub$cancer_type == ct & tpm_sub$Condition == "Tumor")
  if (!length(idx_N) || !length(idx_T)) next

  ref_fc <- col_medians(ref_log[idx_T, , drop=FALSE]) -
    col_medians(ref_log[idx_N, , drop=FALSE])
  global_shift[ct] <- median(ref_fc, na.rm = TRUE)
}

cat("Per-cancer global shift (reference panel, n =", ncol(ref_log), "genes):\n")
shift_tbl <- data.frame(cancer_type  = names(global_shift),
                        global_shift = round(global_shift, 4))
shift_tbl <- shift_tbl[order(-abs(shift_tbl$global_shift)), ]
print(shift_tbl, row.names = FALSE)

n_zero_shift <- sum(global_shift == 0, na.rm = TRUE)
pct_zero     <- n_zero_shift / n_cancers
if (pct_zero > 0.75) {
  warning(sprintf(
    "%.0f%% of cancers have global_shift = 0. This strongly suggests the reference panel column matching still isn't working correctly. Inspect ref_log column counts.",
    pct_zero * 100
  ))
}

write.csv(shift_tbl, file.path(path_out_dir, "global_shift_per_cancer.csv"),
          row.names = FALSE)

fc_mat_corrected <- fc_mat
for (ct in colnames(fc_mat_corrected)) {
  if (!is.na(global_shift[ct])) {
    fc_mat_corrected[, ct] <- fc_mat_corrected[, ct] - global_shift[ct]
  }
}
fc_mat <- fc_mat_corrected; rm(fc_mat_corrected)

cat("\nCorrected FC range: [", round(min(fc_mat, na.rm=TRUE), 2), ",",
    round(max(fc_mat, na.rm=TRUE), 2), "]\n\n")

write.csv(round(fc_mat, 4),
          file.path(path_out_dir, "log2FC_per_gene_per_cancer_GLOBAL_CORRECTED.csv"))
cat("Global-shift-corrected log2FC table written.\n\n")
mem_gc("global-shift")

cat(strrep("=", 70), "\nSTEP 7 — Row z-score (FIX 3: capped at ±", Z_CAP, ")\n",
    strrep("=", 70), "\n")

fc_scaled <- t(scale(t(fc_mat)))
fc_scaled[is.nan(fc_scaled)] <- NA

fc_scaled <- pmax(pmin(fc_scaled, Z_CAP), -Z_CAP)

n_zero_var <- sum(apply(fc_mat, 1, function(r) var(r, na.rm=TRUE) == 0), na.rm=TRUE)
cat("Scaled matrix:", nrow(fc_scaled), "genes x", ncol(fc_scaled), "cancer types\n")
cat("Zero-variance genes:", n_zero_var, "\n")

zero_var_genes <- rownames(fc_scaled)[rowSums(!is.na(fc_scaled)) == 0]
if (length(zero_var_genes)) {
  cat("Dropping", length(zero_var_genes), "zero-variance gene(s):",
      paste(zero_var_genes, collapse=", "), "\n")
  fc_scaled <- fc_scaled[!rownames(fc_scaled) %in% zero_var_genes, , drop=FALSE]
}
qval_mat <- qval_mat[rownames(fc_scaled), , drop=FALSE]
cat("\n")

cat(strrep("=", 70),
    "\nSTEP 7b — Significance overlay (colour no longer fades with q-value)\n",
    strrep("=", 70), "\n")

confidence_weight <- function(q) {
  ifelse(is.na(q), 0,
         ifelse(q <= SIG_Q_FULL, 1,
                ifelse(q >= SIG_Q_NONE, 0,
                       (SIG_Q_NONE - q) / (SIG_Q_NONE - SIG_Q_FULL)
                )
         )
  )
}
weight_mat <- matrix(confidence_weight(as.vector(qval_mat)),
                     nrow = nrow(qval_mat), ncol = ncol(qval_mat),
                     dimnames = dimnames(qval_mat))

cat("Cells q<0.05:", sum(qval_mat < 0.05, na.rm=TRUE),
    " | q<0.01:", sum(qval_mat < 0.01, na.rm=TRUE),
    " | q<0.001:", sum(qval_mat < 0.001, na.rm=TRUE),
    " / ", sum(!is.na(qval_mat)), "tested\n\n")

write.csv(round(fc_scaled, 4),
          file.path(path_out_dir, "z_score_RAW.csv"))
write.csv(round(weight_mat, 4),
          file.path(path_out_dir, "confidence_weight_per_cell_SUPPLEMENTARY_ONLY.csv"))
mem_gc("z-score")

cat(strrep("=", 70),
    "\nSTEP 7c — Selecting genes for the main (zoomed) figure\n",
    strrep("=", 70), "\n")

n_sig_cancers <- rowSums(qval_mat < SIG_Q_FULL, na.rm = TRUE)
pct_sig_overall <- 100 * mean(qval_mat < SIG_Q_FULL, na.rm = TRUE)
cat(sprintf("%.1f%% of ALL gene\u00d7cancer tests are q<%.2f.\n",
            pct_sig_overall, SIG_Q_FULL))
cat("At sample sizes this large (hundreds-to-thousands per group), the\n")
cat("Wilcoxon test flags even trivial shifts as significant, so q-value\n")
cat("alone cannot separate real biological signal from noise here —\n")
cat("filtering on it left 579/580 genes on a test run. Using raw effect\n")
cat("size (log2FC magnitude) for row selection instead.\n\n")

fc_for_filter    <- fc_mat[rownames(fc_scaled), , drop = FALSE]
max_abs_fc       <- apply(abs(fc_for_filter), 1, max, na.rm = TRUE)
n_cancers_strong <- rowSums(abs(fc_for_filter) >= LOG2FC_MIN, na.rm = TRUE)

combined_rank_score <- max_abs_fc * n_cancers_strong

cat("Gene counts by max |log2FC| across cancers:\n")
print(table(cut(max_abs_fc,
                breaks = c(-Inf, 0.5, 1, 1.5, 2, 3, Inf),
                labels = c("<0.5", "0.5-1", "1-1.5", "1.5-2", "2-3", "3+"))))
cat("\n")
for (thresh in c(1, 2, 3, 4, 5)) {
  cat("  genes with |log2FC| >=", LOG2FC_MIN, "in >=", thresh, "cancer(s):",
      sum(n_cancers_strong >= thresh), "\n")
}

main_gene_pool <- names(n_cancers_strong)[n_cancers_strong >= MIN_CANCERS_W_EFFECT]
cat("\nUsing LOG2FC_MIN =", LOG2FC_MIN, ", MIN_CANCERS_W_EFFECT =", MIN_CANCERS_W_EFFECT,
    "->", length(main_gene_pool), "/", length(n_cancers_strong),
    "genes qualify for the main figure.\n",
    "(If still too many/too few rows, raise/lower LOG2FC_MIN or",
    "MIN_CANCERS_W_EFFECT in CONFIG using the counts above, then re-run.)\n\n")

cat(strrep("=", 70), "\nSTEP 7d — Writing significance Excel file\n",
    strrep("=", 70), "\n")

sig_tier_mat <- matrix("ns", nrow=nrow(qval_mat), ncol=ncol(qval_mat),
                       dimnames=dimnames(qval_mat))
sig_tier_mat[!is.na(qval_mat) & qval_mat < 0.05]  <- "q<0.05"
sig_tier_mat[!is.na(qval_mat) & qval_mat < 0.01]  <- "q<0.01"
sig_tier_mat[!is.na(qval_mat) & qval_mat < 0.001] <- "q<0.001"

mat_to_df <- function(m) {
  df <- as.data.frame(m)
  df <- cbind(Gene = rownames(m), df)
  rownames(df) <- NULL
  df
}

wb <- openxlsx::createWorkbook()

openxlsx::addWorksheet(wb, "BH_qvalues")
qval_df <- mat_to_df(round(qval_mat, 6))
openxlsx::writeDataTable(wb, "BH_qvalues", qval_df, tableStyle="TableStyleLight2")

openxlsx::addWorksheet(wb, "Significance_tier")
tier_df <- mat_to_df(sig_tier_mat)
openxlsx::writeDataTable(wb, "Significance_tier", tier_df, tableStyle="TableStyleLight2")

sig_rows <- nrow(tier_df) + 1
for (col_i in seq(2, ncol(tier_df))) {
  col_letter <- openxlsx::int2col(col_i)

  openxlsx::conditionalFormatting(
    wb, "Significance_tier",
    cols = col_i, rows = 2:sig_rows,
    rule = '=="q<0.001"',
    style = openxlsx::createStyle(bgFill = "#B83232", fontColour = "#FFFFFF")
  )

  openxlsx::conditionalFormatting(
    wb, "Significance_tier",
    cols = col_i, rows = 2:sig_rows,
    rule = '=="q<0.01"',
    style = openxlsx::createStyle(bgFill = "#E8907A")
  )

  openxlsx::conditionalFormatting(
    wb, "Significance_tier",
    cols = col_i, rows = 2:sig_rows,
    rule = '=="q<0.05"',
    style = openxlsx::createStyle(bgFill = "#FDDBC7")
  )
}

openxlsx::addWorksheet(wb, "Raw_pvalues")
pval_df <- mat_to_df(signif(pval_mat[rownames(qval_mat), , drop=FALSE], 4))
openxlsx::writeDataTable(wb, "Raw_pvalues", pval_df, tableStyle="TableStyleLight2")

openxlsx::addWorksheet(wb, "Confidence_weights")
wt_df <- mat_to_df(round(weight_mat, 4))
openxlsx::writeDataTable(wb, "Confidence_weights", wt_df, tableStyle="TableStyleLight2")

openxlsx::addWorksheet(wb, "log2FC_corrected")
fc_df <- mat_to_df(round(fc_mat, 4))
openxlsx::writeDataTable(wb, "log2FC_corrected", fc_df, tableStyle="TableStyleLight2")

xlsx_path <- file.path(path_out_dir, "significance_tables.xlsx")
openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
cat("Significance Excel file written to:", xlsx_path, "\n")
cat("  Sheet 1: BH_qvalues       — numeric q-value per gene per cancer\n")
cat("  Sheet 2: Significance_tier — ns / q<0.05 / q<0.01 / q<0.001 (colour-coded)\n")
cat("  Sheet 3: Raw_pvalues       — raw Wilcoxon p-values\n")
cat("  Sheet 4: Confidence_weights — weight applied to each heatmap cell\n")
cat("  Sheet 5: log2FC_corrected   — effect size feeding the heatmap\n\n")
mem_gc("excel")

make_heatmap <- function(gene_vec, scaled_mat,
                         title, out_file, min_abs_z = 0,
                         rank_score = NULL, top_n = NULL) {

  mat_genes <- rownames(scaled_mat)
  avail     <- gene_vec[gene_vec %in% mat_genes]
  remaining <- setdiff(gene_vec, avail)
  ci_hits   <- mat_genes[match(tolower(remaining), tolower(mat_genes))]
  avail     <- unique(c(avail, ci_hits[!is.na(ci_hits)]))
  for (g in gene_vec[!tolower(gene_vec) %in% tolower(avail)]) {
    ag <- agrep(g, mat_genes, max.distance=0.1, ignore.case=TRUE, value=TRUE)
    if (length(ag)) { cat("  Approx:", g, "->", ag[1], "\n"); avail <- unique(c(avail, ag[1])) }
  }
  still_miss <- gene_vec[!tolower(gene_vec) %in% tolower(avail)]
  cat("  Matched:", length(avail), "/", length(gene_vec))
  if (length(still_miss)) cat("  | Missing:", paste(head(still_miss, 8), collapse=","))
  cat("\n")
  if (!length(avail)) { cat("  SKIPPING\n"); return(invisible(NULL)) }

  mat <- scaled_mat[avail, , drop=FALSE]

  if (min_abs_z > 0) {
    mean_abs_z <- rowMeans(abs(mat), na.rm=TRUE)
    keep       <- !is.na(mean_abs_z) & mean_abs_z >= min_abs_z
    cat("  mean|z| >=", min_abs_z, ": keeping", sum(keep), "/", length(keep), "genes\n")
    if (!any(keep)) { cat("  No genes pass — SKIPPING\n"); return(invisible(NULL)) }
    avail <- avail[keep]; mat <- mat[avail, , drop=FALSE]
  }

  if (!is.null(top_n) && !is.null(rank_score) && length(avail) > top_n) {
    sc        <- rank_score[avail]
    sc[is.na(sc)] <- -Inf
    ord       <- order(sc, decreasing = TRUE)
    avail     <- avail[ord][seq_len(top_n)]
    mat       <- mat[avail, , drop=FALSE]
    cat("  top_n =", top_n, ": kept the", top_n, "highest-effect-size genes\n")
  }

  breaks <- Z_BREAKS
  leg_at <- Z_LEG_AT

  ng_plot      <- nrow(mat)
  nc_plot      <- ncol(mat)
  cell_h       <- if (ng_plot <= 50) 19 else if (ng_plot <= 150) 14 else 11
  fontsize_row <- if (ng_plot <= 50) 13 else if (ng_plot <= 150) 11 else 9
  fontsize_col <- 12
  fontsize_main<- 13

  CW     <- 40
  data_w <- nc_plot * CW / 72
  data_h <- ng_plot * cell_h / 72

  title_w <- nchar(title) * fontsize_main * 0.011
  png_w  <- min(max(12, data_w + 3.5, title_w + 1), 28)
  png_h  <- min(max(5,  data_h + 3.2), 130)
  dpi    <- if (ng_plot > 200) 150 else 300

  tryCatch({
    ph <- pheatmap::pheatmap(
      mat                      = mat,
      color                    = heatmap_colours,
      breaks                   = breaks,
      cluster_rows             = TRUE,
      cluster_cols             = TRUE,
      clustering_method        = "ward.D2",
      clustering_distance_rows = "euclidean",
      clustering_distance_cols = "euclidean",
      show_rownames            = TRUE,
      show_colnames            = TRUE,
      fontsize_row             = fontsize_row,
      fontsize_col             = fontsize_col,
      fontsize                 = fontsize_main,
      border_color             = "grey85",
      main                     = title,
      legend_breaks            = leg_at,
      legend_labels            = as.character(leg_at),
      angle_col                = 45,
      na_col                   = NA_COLOUR,
      cellwidth                = CW,
      cellheight               = cell_h,
      treeheight_row           = 35,
      treeheight_col           = 35,
      display_numbers          = FALSE,
      silent                   = TRUE
    )

    gt <- ph$gtable
    for (tgt in c("row_names", "col_names")) {
      gi <- which(gt$layout$name == tgt)
      for (i in gi) gt$grobs[[i]]$gp$fontface <- "bold"
    }

    png(out_file, width=png_w, height=png_h, units="in", res=dpi, bg="white")
    grid::grid.newpage()
    grid::grid.draw(gt)

    grid::grid.rect(x=0.985, y=0.012, width=0.012, height=0.012,
                    just=c("right","center"),
                    gp=grid::gpar(fill=NA_COLOUR, col="black", lwd=0.5))
    grid::grid.text("= no data / zero-variance",
                    x=0.970, y=0.012, just="right",
                    gp=grid::gpar(fontsize=8))

    grid::grid.text(
      "Colour = row z-score of log\u2082FC  |  full statistics: significance_tables.xlsx",
      x=0.015, y=0.012, just="left",
      gp=grid::gpar(fontsize=7.5)
    )

    dev.off()
    cat("  Saved:", out_file, "\n")
  }, error=function(e) {
    tryCatch(dev.off(), error=function(e2) NULL)
    cat("  ERROR:", conditionMessage(e), "\n")
  })
  invisible(NULL)
}

cat(strrep("=", 70), "\nSTEP 8 — Generating heatmaps\n", strrep("=", 70), "\n")

cat("\n[ Full list ] N =", length(genes_ALL), "genes\n")
make_heatmap(
  gene_vec   = genes_ALL,
  scaled_mat = fc_scaled,
  title      = "Heatmap \u2014 All Genes (Full List)",
  out_file   = file.path(path_out_dir, "Heatmap_full.png")
)
mem_gc("full")

cat("\n[ Effect-filtered ] N =", length(main_gene_pool), "/", length(genes_ALL), "genes\n")
make_heatmap(
  gene_vec   = main_gene_pool,
  scaled_mat = fc_scaled,
  title      = "Heatmap \u2014 All Genes (Effect-Filtered)",
  out_file   = file.path(path_out_dir, "Heatmap_zoomed.png")
)
mem_gc("zoomed")

if (!is.null(TOP_N_MAIN)) {
  cat("\n[ Top", TOP_N_MAIN, "] candidate pool =", length(main_gene_pool),
      "/", length(genes_ALL), "genes\n")
  make_heatmap(
    gene_vec   = main_gene_pool,
    scaled_mat = fc_scaled,
    title      = paste0("Heatmap \u2014 All Genes (Top ",
                        min(TOP_N_MAIN, length(main_gene_pool)), ")"),
    out_file   = file.path(path_out_dir, paste0("Heatmap_top", TOP_N_MAIN, ".png")),
    rank_score = combined_rank_score,
    top_n      = TOP_N_MAIN
  )
  mem_gc("top")
}

cat("\n", strrep("=", 70),
    "\nDONE — outputs saved to:\n", path_out_dir,
    "\n", strrep("=", 70), "\n")
