#!/usr/bin/env Rscript
# Rscript --vanilla bench/quant_ercc.R TRUTH.txt TSV_DIR OUT.json
# UHR (Mix 1) and HBR (Mix 2), three replicates each, from
# https://rnabio.org/module-01-inputs/0001/05/01/RNAseq_Data/
# Concentrations in attomoles/ul from
# https://genomedata.org/rnaseq-tutorial/ERCC_Controls_Analysis.txt

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: quant_ercc.R TRUTH.txt TSV_DIR OUT.json")

mix <- rep(1:2, each = 3L)
group <- factor(c("UHR", "HBR")[mix], levels = c("HBR", "UHR"))
samples <- paste0(group, "_Rep", rep(1:3, 2))
files <- paste0(samples, ".tsv")
found <- list.files(args[2], pattern = "\\.tsv$", all.files = TRUE, ignore.case = TRUE)
if (!setequal(found, files))
    stop("Expected exactly these TSV files: ", paste(files, collapse = ", "))

# Read the header as data so an extra field cannot become implicit row names.
read_ercc <- function(path, key, fields) {
    fail <- function(...) stop(basename(path), ": ", ..., call. = FALSE)
    x <- read.delim(path, header = FALSE, colClasses = "character", quote = "", fill = FALSE)
    names(x) <- as.character(x[1L, ])
    x <- x[-1L, , drop = FALSE]
    if (anyNA(names(x)) || anyDuplicated(names(x)) || !all(c(key, fields) %in% names(x)))
        fail("missing or duplicate columns, required: ", paste(c(key, fields), collapse = ", "))
    id <- x[[key]]
    if (length(id) != 92L || anyDuplicated(id) || !all(grepl("^ERCC-[0-9]{5}$", id)))
        fail("expected 92 unique ERCC IDs")
    rownames(x) <- id
    for (field in fields) {
        v <- as.numeric(x[[field]])
        if (any(!is.finite(v)) || any(v < 0) ||
            (!field %in% c("NumReads", "TPM") && any(v == 0)) ||
            (field == "TPM" && any(v > 1e6)))
            fail("invalid ", field)
        x[[field]] <- v
    }
    x[fields]
}

truth <- read_ercc(args[1], "ERCC ID", paste0("concentration in Mix ", 1:2, " (attomoles/ul)"))
ids <- rownames(truth)
totals <- colSums(truth)
if (any(!is.finite(totals)) || !isTRUE(all.equal(totals[[1]], totals[[2]])))
    stop("Expected equal finite total ERCC molarity in both mixes")
truth_fc <- log2(truth[[1]] / truth[[2]])  # Published fold-change columns are rounded.
if (any(!is.finite(truth_fc))) stop("Invalid concentration ratios")

# MinTx and Salmon quant.sf share these fields. Align each file by ID.
quant <- lapply(files, function(file) {
    x <- read_ercc(file.path(args[2], file), "Name", c("NumReads", "TPM", "EffectiveLength"))
    if (!setequal(rownames(x), ids)) stop(file, ": ERCC IDs differ from truth")
    x[ids, ]
})
matrix_for <- function(field) {
    x <- vapply(quant, `[[`, numeric(length(ids)), field)
    dimnames(x) <- list(ids, samples)
    x
}
counts <- matrix_for("NumReads")
tpm <- matrix_for("TPM")
eff <- matrix_for("EffectiveLength")

# Use all 92 controls, including zeros. Spearman uses average ranks for ties.
abundance <- data.frame(sample = samples, group = group, mix = paste0("Mix", mix),
                        total_assigned = colSums(counts), detected = colSums(counts > 0),
                        spearman = NA_real_, tv = NA_real_, row.names = NULL)
for (j in seq_along(samples)) {
    obs <- tpm[, j]
    expected <- truth[[mix[j]]]
    if (!is.finite(abundance$total_assigned[j]) || abundance$total_assigned[j] <= 0)
        stop(samples[j], ": expected positive finite total assigned fragments")
    if (length(unique(obs)) < 2L || length(unique(expected)) < 2L)
        stop(samples[j], ": constant TPM or concentration, Spearman undefined")
    abundance$spearman[j] <- cor(obs, expected, method = "spearman")
    abundance$tv[j] <- sum(abs(obs / sum(obs) - expected / sum(expected))) / 2
}

# Equal molarity makes the sum of fragment rates over ALL controls a depth
# estimate. Only counts, effective lengths and group enter the edgeR QL fit.
offsets <- log(sweep(eff, 2L, colSums(counts / eff), "*"))
if (any(!is.finite(offsets))) stop("Invalid effective-length offsets")
n_ge10 <- rowSums(counts >= 10)
tested <- n_ge10 >= 3L
if (!any(tested)) stop("No controls with >=10 fragments in >=3 samples")
kept <- counts[tested, , drop = FALSE]
empty <- colSums(kept) == 0
if (any(empty)) stop("No fragments after filtering in ", paste(samples[empty], collapse = ", "))
design <- model.matrix(~ group)  # HBR reference, positive logFC means higher in UHR.
y <- edgeR::DGEList(counts = kept, group = group)
y$offset <- offsets[tested, , drop = FALSE]
y <- edgeR::estimateDisp(y, design)
fit <- edgeR::glmQLFit(y, design)
tab <- edgeR::glmQLFTest(fit, coef = "groupUHR")$table
if (!identical(rownames(tab), ids[tested]) || any(!is.finite(tab$logFC)) ||
    any(!is.finite(tab$PValue)) || any(tab$PValue < 0 | tab$PValue > 1))
    stop("Invalid edgeR results")

# Excluded controls have null inferential fields. BH covers only tested IDs.
estimate <- p <- fdr <- rep(NA_real_, length(ids))
estimate[tested] <- tab$logFC
p[tested] <- tab$PValue
fdr[tested] <- p.adjust(tab$PValue, method = "BH")
error <- abs(estimate - truth_fc)
changed <- tested & truth_fc != 0
unchanged <- tested & truth_fc == 0
correct <- sign(estimate[changed]) == sign(truth_fc[changed])
called <- fdr <= 0.05
controls <- data.frame(id = ids, mix1 = truth[[1]], mix2 = truth[[2]],
                       mean_tpm_uhr = rowMeans(tpm[, mix == 1]), mean_tpm_hbr = rowMeans(tpm[, mix == 2]),
                       samples_ge10 = n_ge10, tested = tested, truth_log2fc = truth_fc,
                       estimated_log2fc = estimate, abs_log2_error = error, p_value = p,
                       fdr = fdr, significant = called, row.names = NULL)
metrics <- list(total = length(ids), tested = sum(tested), excluded = sum(!tested),
                median_abs_log2_error = median(error[tested]),
                tested_non_null = sum(changed), correct_direction = sum(correct),
                directional_agreement = if (any(changed)) mean(correct) else NA_real_,
                bh_0_05_calls = sum(called[tested]),
                correct_direction_significant = sum(correct & called[changed]),
                tested_unchanged = sum(unchanged), false_positives = sum(called[unchanged]),
                false_positive_rate = if (any(unchanged)) mean(called[unchanged]) else NA_real_)
versions <- list(schema = 1L, R = as.character(getRversion()),
                 edgeR = as.character(packageVersion("edgeR")),
                 jsonlite = as.character(packageVersion("jsonlite")))
jsonlite::write_json(list(samples = abundance, controls = controls, summary = metrics, version = versions),
                     args[3], auto_unbox = TRUE, digits = NA, na = "null", pretty = TRUE)
