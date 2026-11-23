# From the PhaseWeave source root or with PhaseWeave installed.
args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args)) args[1L] else "joint-clock-results"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
if (file.exists("R/voom.R")) {
    for (f in c("input.R", "detect.R", "design.R", "voom.R")) source(file.path("R", f))
} else {
    library(PhaseWeave)
}
periods <- c(daily = 24, lunar = 29.53 * 24)
classes <- rep(c("null", "daily", "lunar", "both"), c(240, 40, 40, 40))
genes <- sprintf("gene%03d", seq_along(classes))
positive <- c(classes %in% c("daily", "both"), classes %in% c("lunar", "both"))
wrong_clock <- c(classes == "lunar", classes == "daily")
null_gene <- rep(classes == "null", 2)
metrics <- function(pval) {
    call <- stats::p.adjust(pval, "BH") <= 0.05
    c(sensitivity = mean(call[positive]), wrong_clock_rate = mean(call[wrong_clock]),
      null_gene_pair_rate = mean(call[null_gene]),
      fdp = sum(call & !positive) / max(1L, sum(call)), calls = sum(call))
}

simulate_seed <- function(seed) {
    set.seed(seed)
    # Successive nominal collection times have identical phases for the two clocks.
    spacing <- 1 / (1 / periods[1L] - 1 / periods[2L])
    observed <- sort(sample(0:88, 80, replace = FALSE))
    nominal <- observed * spacing
    reps <- sample(rep(1:2, each = 40))
    jitter <- runif(length(nominal), -1, 1)
    depth <- exp(rnorm(sum(reps), sd = 0.25))
    baseline <- exp(runif(length(genes), log(25), log(300)))
    dispersion <- runif(length(genes), 0.10, 0.30)
    amps <- matrix(runif(length(genes) * 2, 0.40, 0.95), ncol = 2)
    amps[!positive[seq_along(genes)], 1L] <- 0
    amps[!positive[length(genes) + seq_along(genes)], 2L] <- 0
    peaks <- matrix(runif(length(genes) * 2), ncol = 2)
    offsets <- c(near_aliased = 1, crossed = 12)
    rows <- lapply(names(offsets), function(schedule) {
        time <- rep(nominal + jitter * offsets[[schedule]], reps)
        mu <- matrix(0, nrow = length(genes), ncol = length(time))
        for (i in seq_along(periods)) {
            wave <- cos(2 * pi * outer(peaks[, i], time / periods[i], "-"))
            mu <- mu + amps[, i] * wave
        }
        mu <- sweep(baseline * 2^mu, 2, depth, "*")
        set.seed(seed + 1000L)
        counts <- matrix(rnbinom(length(mu), mu = mu, size = 1 / dispersion), nrow = length(genes),
                         dimnames = list(genes, paste0("sample", seq_along(time))))
        joint <- detect_rhythms_voom(counts, time, periods, filter_low = FALSE)
        separate <- do.call(rbind, lapply(periods, function(period)
            detect_rhythms_voom(counts, time, period, filter_low = FALSE)))
        stopifnot(identical(joint$gene, rep(genes, 2)), identical(separate$gene, joint$gene),
                  identical(separate$period, joint$period),
                  all(joint$status == "ok"), all(separate$status == "ok"))
        design <- check_design(time, periods)
        stopifnot(all(design$coverage$joint_rank_gain == 2L))
        results <- rbind(joint = metrics(joint$p_voom), separate = metrics(separate$p_voom))
        data.frame(seed = seed, schedule = schedule, method = rownames(results),
                   max_correlation = design$alias$max_correlation, results, row.names = NULL)
    })
    do.call(rbind, rows)
}

per_seed <- do.call(rbind, lapply(1041:1048, simulate_seed))
avg <- aggregate(per_seed[c("max_correlation", "sensitivity", "wrong_clock_rate",
                            "null_gene_pair_rate", "fdp", "calls")],
                 per_seed[c("schedule", "method")], mean)
write.csv(per_seed, file.path(outdir, "per-seed.csv"), row.names = FALSE)
write.csv(avg, file.path(outdir, "summary.csv"), row.names = FALSE)
writeLines(c(R.version.string, vapply(c("limma", "edgeR"),
    function(p) paste(p, utils::packageVersion(p)), character(1))), file.path(outdir, "versions.txt"))
print(avg, digits = 3, row.names = FALSE)
