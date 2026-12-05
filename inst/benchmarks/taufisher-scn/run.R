# Run from the PhaseBrew repository root with the pinned tauFisher installed.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "taufisher-scn-output"
if (!requireNamespace("tauFisher", quietly = TRUE))
    stop("Install tauFisher as described in this benchmark's README.")
source("inst/benchmarks/liver-transfer/helpers.R")
load_liver_functions()

extdata <- function(...) system.file("extdata", ..., package = "tauFisher", mustWork = TRUE)
bulk_file <- extdata("GSE157077_mouse_scn_control.tsv")
panel_file <- extdata("GSE157077_full_adj_meta2d", "meta2d_GSE157077_full_adj.txt")
target_file <- extdata("GSE132608_scn_pseudobulk.RData")

bulk <- read.delim(bulk_file)
bulk <- bulk[complete.cases(bulk[, -1L]), ]
symbol <- toupper(bulk$ID)
# The upstream workflow averages rows with the same case-insensitive symbol.
train <- rowsum(as.matrix(bulk[, -1L]), group = symbol)
train <- train / as.numeric(table(symbol)[rownames(train)])
fields <- do.call(rbind, strsplit(colnames(train), "_", fixed = TRUE))
zt <- as.integer(fields[, 2L])
replicate_id <- as.integer(fields[, 4L])
stopifnot(ncol(train) == 18L, all(table(zt, replicate_id) == 1L),
          setequal(zt, seq(0, 20, 4)), setequal(replicate_id, 1:3))

container <- new.env()
load(target_file, envir = container)
target <- container$pseudobulk_data
target[is.na(target)] <- 0
rownames(target) <- toupper(rownames(target))
stopifnot(!anyDuplicated(rownames(target)), !anyDuplicated(colnames(target)),
          all(is.finite(target)), all(target >= 0),
          setequal(colnames(target), paste0("CT", seq(14, 58, 4))))
set.seed(173)
target <- target[, sample.int(ncol(target)), drop = FALSE]
key <- data.frame(id = sprintf("sample%02d", seq_len(ncol(target))),
                  collection = colnames(target), stringsAsFactors = FALSE)
colnames(target) <- key$id

# Give tauFisher the linear inputs, JTK panel and FDA time ordering of its vignette.
jtk <- tauFisher::find_periodic_genes(panel_file, rownames(target),
                                     per_method = "JTK", thres = 1)$JTK
stopifnot(length(jtk) > 2L, all(jtk %in% intersect(rownames(train), rownames(target))))
fda_time <- zt + 24 * (replicate_id - 1L)
training_order <- order(fda_time)
set.seed(123)
model <- tauFisher::train_tauFisher(jtk, train[, training_order],
                                    fda_time[training_order], nrep = 3, numbasis = 5)
tau_predict <- function(x) {
    result <- tauFisher::test_tauFisher(model$Genes, x, rep(NA_real_, ncol(x)),
                                        model$PCA_embedding, model$Model)
    stopifnot(nrow(result) == ncol(x), all(is.na(result$truth)))
    result$predicted
}
tau <- tau_predict(target)
stopifnot(identical(tau, rev(tau_predict(target[, rev(seq_len(ncol(target)))]))))

# Put each full bulk abundance or pseudobulk count column on a per-million
# scale before matching genes. No target reference specimens are available.
ref <- normalize_counts(train)
query <- normalize_counts(target)
genes <- intersect(rownames(ref), rownames(query))
balanced <- fit_liver_panel(ref[genes, , drop = FALSE], zt, filter_rna = TRUE)
fixed_fit <- detect_rhythms(ref[jtk, ], zt, period = 24, permutations = 0)
stopifnot(all(fixed_fit$status == "ok"), setequal(fixed_fit$gene, jtk))
fixed <- setNames(fixed_fit$phase, fixed_fit$gene)
predict_panel <- function(peaks, method) {
    result <- infer_phase(query, peaks, reference_expression = ref, reference_time = zt,
                          method = method)
    stopifnot(identical(result$sample, key$id),
              all(is.finite(result$phase) == (result$status == "ok")))
    result
}
balanced_phase <- predict_panel(balanced, "calibrated")
fixed_phase <- predict_panel(fixed, "calibrated")
within_balanced <- predict_panel(balanced, "within_specimen")
within_fixed <- predict_panel(fixed, "within_specimen")

# Open the time key only after all predictions, preserving abstentions.
score <- function(method, panel, estimate, status) {
    ct <- as.integer(sub("^CT", "", key$collection))
    error <- abs((estimate - ct + 12) %% 24 - 12)
    data.frame(method, panel, profile = key$collection, ct_elapsed = ct,
               ct_mod24 = ct %% 24, predicted = estimate, error_h = error, status = status)
}
pred <- rbind(score("PhaseBrew", "phase-balanced", balanced_phase$phase, balanced_phase$status),
              score("PhaseBrew", "upstream JTK", fixed_phase$phase, fixed_phase$status),
              score("PhaseBrew within-specimen", "phase-balanced", within_balanced$phase, within_balanced$status),
              score("PhaseBrew within-specimen", "upstream JTK", within_fixed$phase, within_fixed$status),
              score("tauFisher", "upstream JTK", tau, ifelse(is.finite(tau), "ok", "no_prediction")))
pred <- pred[order(pred$method, pred$panel, pred$ct_elapsed), ]
summary <- do.call(rbind, lapply(split(pred, list(pred$method, pred$panel), drop = TRUE),
    function(d) {
        e <- d$error_h[is.finite(d$error_h)]
        data.frame(method = d$method[1L], panel = d$panel[1L], n_profiles = nrow(d),
                   n_predicted = length(e), median_error_h = median(e),
                   mean_error_h = mean(e), within_2h = sum(e <= 2))
    }))
markers <- rbind(data.frame(panel = "phase-balanced", gene = names(balanced),
                            bulk_peak_h = unname(balanced)),
                 data.frame(panel = "upstream JTK", gene = names(fixed),
                            bulk_peak_h = unname(fixed)))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(pred, file.path(out, "predictions.csv"), row.names = FALSE)
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(markers, file.path(out, "markers.csv"), row.names = FALSE)
inputs <- c(bulk_file, panel_file, target_file)
writeLines(c(R.version.string, paste("PhaseBrew checkout", read.dcf("DESCRIPTION")[1L, "Version"]),
             vapply(c("tauFisher", "MetaCycle", "fda", "nnet"), function(pkg)
                 paste(pkg, as.character(packageVersion(pkg))), character(1)),
             paste("Shared gene symbols", length(genes)),
             paste("Input MD5", basename(inputs), unname(tools::md5sum(inputs)))),
           file.path(out, "versions.txt"))
print(summary, row.names = FALSE)
