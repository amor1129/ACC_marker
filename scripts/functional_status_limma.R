# Differential protein abundance according to the hormonal status of ACC (Supplemental Table S21),
# with limma in R, as in limma_proteins.R (Figure 1(a), Figure 3(a)).
#
# Three contrasts, each ~ group + Age + Sex + Center, empirical Bayes moderation, Benjamini-Hochberg FDR
# across the 4860 proteins retained after the MAD filter:
#   1. hormonally active ACC vs ACC without overt hormone excess (53 ACC). The two subgroups contain
#      different patients, so there is no pairing and no block.
#   2. hormonally active ACC vs their matched NFA (24 pairs)
#   3. ACC without overt hormone excess vs their matched NFA (29 pairs; identical to limma_proteins.R --restricted)
#   Contrasts 2 and 3 use the matched pair as a random-effect block (duplicateCorrelation, consensus correlation).
#
# Usage : Rscript functional_status_limma.R DATA_DIR OUT_DIR
# Input : DATA_DIR/HB00014631_MAD_filtered.csv, DATA_DIR/NF_subset_inputs/subset_key.csv
#         (hormone: cortisol, aldosterone = hormonally active; NFAI = without overt hormone excess)
# Output: OUT_DIR/functional_status_limma.csv (logFC, P.Value, adj.P.Val per contrast; mean NPX per group)
# Replaces functional_vs_nonfunctional_limma.py (Python re-implementation without the pair block).
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else Sys.getenv("TAE_DATA_DIR", "data")
out_dir  <- if (length(args) >= 2) args[2] else Sys.getenv("TAE_OUT_DIR", "outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

data <- read.csv(file.path(data_dir, "HB00014631_MAD_filtered.csv"), check.names = FALSE)
key  <- read.csv(file.path(data_dir, "NF_subset_inputs", "subset_key.csv"))
meta <- data[, 1:6]
meta$hormone <- key$hormone[match(meta$Sample, key$rn)]
stopifnot(!any(is.na(meta$hormone[meta$Group == "ACC"])))
mat_all <- t(as.matrix(data[, 7:ncol(data)])); colnames(mat_all) <- meta$Sample

active_acc <- meta$Group == "ACC" & meta$hormone %in% c("cortisol", "aldosterone")
nonovert_acc <- meta$Group == "ACC" & meta$hormone == "NFAI"
pairs_active <- unique(meta$Pair.ID[active_acc]); pairs_nonovert <- unique(meta$Pair.ID[nonovert_acc])

fit_contrast <- function(sel, group, block) {
  m <- meta[sel, ]; y <- mat_all[, sel]
  m$g <- factor(group[sel], levels = c(0, 1)); m$Sex <- factor(m$Sex); m$Center <- factor(m$Center)
  design <- model.matrix(~ g + Age + Sex + Center, data = m)
  if (block) {
    dc <- duplicateCorrelation(y, design, block = m$Pair.ID)
    fit <- lmFit(y, design, block = m$Pair.ID, correlation = dc$consensus)
    cat(sprintf("  consensus intra-pair correlation = %.4f\n", dc$consensus))
  } else fit <- lmFit(y, design)
  topTable(eBayes(fit), coef = "g1", number = Inf, sort.by = "none")
}

res <- list(
  F_vs_NF_ACC          = fit_contrast(meta$Group == "ACC", as.integer(active_acc), FALSE),
  F_ACC_vs_matchedNFA  = fit_contrast(meta$Pair.ID %in% pairs_active, as.integer(meta$Group == "ACC"), TRUE),
  NF_ACC_vs_matchedNFA = fit_contrast(meta$Pair.ID %in% pairs_nonovert, as.integer(meta$Group == "ACC"), TRUE))

for (k in names(res)) {
  r <- res[[k]]; s <- r$adj.P.Val < 0.05 & abs(r$logFC) > log2(1.5)
  cat(sprintf("%s: FDR<0.05 = %d; differentially abundant = %d (%d higher, %d lower); minimum FDR = %.3f\n",
              k, sum(r$adj.P.Val < 0.05), sum(s), sum(s & r$logFC > 0), sum(s & r$logFC < 0), min(r$adj.P.Val)))
}
out <- data.frame(Protein = rownames(mat_all))
for (k in names(res)) for (v in c("logFC", "P.Value", "adj.P.Val"))
  out[[paste0(k, "__", v)]] <- res[[k]][out$Protein, v]
grp <- ifelse(meta$Group == "NFA", "NFA", ifelse(nonovert_acc, "ACC-NF", "ACC-F"))
for (g in c("NFA", "ACC-NF", "ACC-F")) out[[paste0("meanNPX_", g)]] <- rowMeans(mat_all[, grp == g])
for (g in c("NFA", "ACC-NF", "ACC-F")) out[[paste0("sdNPX_", g)]] <- apply(mat_all[, grp == g], 1, sd)

# concordance of the two subgroup-vs-NFA fold changes across the full-cohort differentially abundant proteins
full <- file.path(out_dir, "limma_full_cohort.csv")
if (file.exists(full)) {
  f <- read.csv(full, row.names = 1); sig <- rownames(f)[f$significant]
  a <- res$F_ACC_vs_matchedNFA[sig, "logFC"]; b <- res$NF_ACC_vs_matchedNFA[sig, "logFC"]
  cat(sprintf("full-cohort DAPs: %d; r between subgroup fold changes = %.3f; same direction = %d\n",
              length(sig), cor(a, b), sum(sign(a) == sign(b))))
}
out <- out[order(out$F_vs_NF_ACC__P.Value), ]
write.csv(out, file.path(out_dir, "functional_status_limma.csv"), row.names = FALSE)
cat("saved", file.path(out_dir, "functional_status_limma.csv"), "\n")
