# Run from the source checkout or use an installed PhaseWeave package.
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1L]] else "missingness-output"
if (file.exists("R/detect.R")) {
    for (path in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(path)
    version <- read.dcf("DESCRIPTION")[1L, "Version"]
} else {
    library(PhaseWeave)
    version <- as.character(packageVersion("PhaseWeave"))
}

gene_counts <- c(1104L, 4416L)
budgets <- c(0L, 199L, 999L)
repetitions <- 5L
set.seed(841)
time <- sort(runif(24L, 0, 68))
expr <- matrix(rnorm(max(gene_counts) * length(time)), nrow = max(gene_counts),
               dimnames = list(paste0("g", seq_len(max(gene_counts))), NULL))

# The 12 disjoint pairs cover every sample once, and the shared pair is one of them.
disjoint <- matrix(sample.int(length(time)), nrow = 2L)
pairs <- list(shared = disjoint[, 1L, drop = FALSE], disjoint = disjoint,
              all_pairs = combn(length(time), 2L))
inputs <- list()
harmonic_reference <- list()
reference_genes <- c(1L, 23L, 743L, 1104L)
for (genes in gene_counts) {
    for (mask in names(pairs)) {
        x <- expr[seq_len(genes), , drop = FALSE]
        pool <- pairs[[mask]]
        stopifnot(genes %% ncol(pool) == 0L)
        # Every distinct pair occurs equally often, in shuffled gene order.
        index <- sample(rep(seq_len(ncol(pool)), each = genes %/% ncol(pool)))
        x[cbind(seq_len(genes), pool[1L, index])] <- NA_real_
        x[cbind(seq_len(genes), pool[2L, index])] <- NA_real_
        stopifnot(all(rowSums(is.na(x)) == 2L), nrow(unique(is.na(x))) == ncol(pool))
        key <- paste(genes, mask)
        inputs[[key]] <- x
        harmonic_reference[[key]] <- vapply(reference_genes, function(i) {
            # Independent null vs first-harmonic regression on finite observations.
            f <- summary(lm(x[i, ] ~ cos(2 * pi * time / 24) +
                                sin(2 * pi * time / 24)))$fstatistic
            pf(f[1L], f[2L], f[3L], lower.tail = FALSE)
        }, numeric(1L))
    }
}

grid <- expand.grid(genes = gene_counts, mask = names(pairs), permutations = budgets,
                    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
set.seed(842)
orders <- replicate(repetitions, sample.int(nrow(grid)))
# Exercise both model-fitting paths before measuring.
for (b in c(0L, 199L)) {
    invisible(suppressMessages(detect_rhythms(inputs[[1L]][1:32, ], time,
                                               permutations = b, seed = 121L)))
}

rows <- list()
for (block in seq_len(repetitions)) {
    for (position in seq_len(nrow(grid))) {
        case <- grid[orders[position, block], ]
        key <- paste(case$genes, case$mask)
        x <- inputs[[key]]
        b <- case$permutations
        elapsed <- system.time({
            fit <- suppressMessages(detect_rhythms(x, time, period = 24,
                                                   permutations = b, seed = 121L))
        })[["elapsed"]]
        stopifnot(identical(fit$gene, rownames(x)), all(fit$n == length(time) - 2L),
                  all(fit$status == "ok"), all(is.finite(fit$p_harmonic)),
                  max(abs(fit$p_harmonic[reference_genes] - harmonic_reference[[key]])) < 1e-10)
        if (b > 0L) {
            p <- c(fit$p_omnibus, fit$p_rank)
            stopifnot(all(is.finite(p)), all(p >= 1 / (b + 1L) & p <= 1),
                      max(abs(p * (b + 1L) - round(p * (b + 1L)))) < 1e-10)
        } else {
            stopifnot(all(is.na(fit$p_omnibus)), all(is.na(fit$p_rank)))
        }
        rows[[length(rows) + 1L]] <- data.frame(
            block, position, case, samples = length(time), missing_per_gene = 2L,
            distinct_masks = ncol(pairs[[case$mask]]), tested_harmonic = nrow(fit),
            tested_omnibus = sum(is.finite(fit$p_omnibus)), elapsed_seconds = round(elapsed, 6L)
        )
    }
}
times <- do.call(rbind, rows)

summary_rows <- lapply(seq_len(nrow(grid)), function(i) {
    case <- grid[i, ]
    group <- subset(times, genes == case$genes & permutations == case$permutations)
    selected <- group[group$mask == case$mask, ]
    shared <- group[group$mask == "shared", ]
    baseline <- shared$elapsed_seconds[match(selected$block, shared$block)]
    elapsed <- median(selected$elapsed_seconds)
    data.frame(case, distinct_masks = ncol(pairs[[case$mask]]), repetitions,
               median_seconds = elapsed, genes_per_second = round(case$genes / elapsed, 1L),
               median_ratio_to_shared = round(median(selected$elapsed_seconds / baseline), 3L))
})
summary_table <- do.call(rbind, summary_rows)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write.csv(times, file.path(output, "runs.csv"), row.names = FALSE)
write.csv(summary_table, file.path(output, "summary.csv"), row.names = FALSE)
info <- sessionInfo()
writeLines(c(paste("PhaseWeave", version), R.version.string, R.version$platform,
             info$running, paste("BLAS", extSoftVersion()[["BLAS"]])),
           file.path(output, "versions.txt"))
