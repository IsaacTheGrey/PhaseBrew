library(PhaseBrew)

if (requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    set.seed(193)
    sample_data <- expand.grid(time = seq(0, 20, by = 4), genotype = c("b", "wild", "a"),
                               rep = seq_len(3))
    sample_data <- sample_data[sample(nrow(sample_data)), ]
    group <- factor(sample_data$genotype, levels = c("unused", "b", "a", "wild"))
    time <- sample_data$time
    counts <- matrix(rpois(64 * length(time), 60), nrow = 64,
                     dimnames = list(paste0("g", seq_len(64)), NULL))
    counts[1, ] <- 0
    counts[2, group != "a"] <- 0
    counts[3, group == "a"] <- round(80 * 2^cos(2 * pi * time[group == "a"] / 24))
    batch <- data.frame(batch = factor(sample_data$rep))
    multi <- compare_rhythms(counts, time, group, reference = "wild", covariates = batch)
    stopifnot(identical(unique(multi$comparison), c("b", "a")),
              nrow(multi) == 2 * nrow(counts), all(multi$reference == "wild"),
              all(multi$status[multi$gene == "g1"] == "filtered"),
              multi$status[multi$gene == "g2" & multi$comparison == "b"] == "filtered",
              is.finite(multi$p_diff[multi$gene == "g2" & multi$comparison == "a"]))
    for (g in c("a", "b")) {
        i <- group %in% c(g, "wild")
        pair <- compare_rhythms(counts[, i], time[i], group[i], reference = "wild",
                                covariates = batch[i, , drop = FALSE])
        cols <- setdiff(names(pair), "q_diff")
        combined <- multi[multi$comparison == g, cols]
        rownames(combined) <- NULL
        stopifnot(isTRUE(all.equal(pair[, cols], combined)))
    }
    valid <- is.finite(multi$p_diff)
    stopifnot(identical(multi$q_diff[valid], p.adjust(multi$p_diff[valid], "BH")),
              all(is.na(multi$q_diff[!valid])))
    err <- function(...) inherits(try(compare_rhythms(counts, time, group, ...),
                                      silent = TRUE), "try-error")
    stopifnot(err(), err(reference = "unused"), err(reference = "wild", donor = "animal"),
              err(reference = "wild", covariates = batch[-1L, , drop = FALSE]))
    if (requireNamespace("statmod", quietly = TRUE)) {
        donor <- paste(time, sample_data$rep)
        blocked <- compare_rhythms(counts, time, group, reference = "wild", donor = donor)
        i <- group %in% c("a", "wild")
        pair <- compare_rhythms(counts[, i], time[i], group[i], reference = "wild",
                                donor = donor[i])
        stopifnot(isTRUE(all.equal(blocked$p_diff[blocked$comparison == "a"], pair$p_diff)))
    }
}
