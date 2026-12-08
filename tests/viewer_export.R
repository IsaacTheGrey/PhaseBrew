library(PhaseBrew)
if (requireNamespace("jsonlite", quietly = TRUE)) {
    times <- c(0, 0, 3, 6, 9, 12, 16, 20, 24)
    x <- rbind('a,"1"' = cos(2*pi*times/24), b = sin(2*pi*times/24))
    x[2, 1] <- NA
    fit <- fit_rhythm_profiles(x, times)
    for (view in c("elapsed", "phase")) {
        p <- tempfile()
        export_platycycle(fit, rownames(x), p, view)
        values <- utils::read.csv(file.path(p, "expression.csv"), check.names = FALSE)
        meta <- utils::read.csv(file.path(p, "metadata.csv"))
        cfg <- jsonlite::read_json(file.path(p, "config.json"))
        stopifnot(identical(cfg$kind, paste0("phasebrew_", view)),
                  identical(cfg$name, paste("PhaseBrew", view)),
                  identical(names(values)[-1], meta$sample_id),
                  identical(values$gene_id, rownames(x)), identical(cfg$group_by, "trace"),
                  sum(meta$trace == "Specimens") == length(times),
                  is.na(values[2L, "specimen_1"]))
        prof <- gene_profile(fit, "b")
        yy <- if (view == "phase") prof$phase_curve$value else prof$elapsed_curve$value
        stopifnot(isTRUE(all.equal(as.numeric(values[2, grepl("^curve_", names(values))]), yy)))
        unlink(p, recursive = TRUE)
    }
}

if (requireNamespace("jsonlite", quietly = TRUE)) {
    # Default CSV readers infer column types even for quoted fields. Protect
    # numeric-looking IDs and missing tokens for platycycle's string lookup.
    x <- rbind("001" = cos(times), "1" = sin(times), "NA" = sin(times + 1))
    colnames(x) <- c("NA", "01", paste0("s", 3:ncol(x)))
    fit <- fit_rhythm_profiles(x, times)
    for (genes in list(c("001","1"), c("NA","1"))) {
        p <- tempfile()
        export_platycycle(fit, genes, p)
        rows <- utils::read.csv(file.path(p, "expression.csv"), check.names = FALSE)
        labels <- utils::read.csv(file.path(p, "metadata.csv"))$replicate
        stopifnot(identical(rows$gene_id, paste0("gene:", genes)),
                  identical(labels[seq_along(times)], paste0("specimen:", colnames(x))))
        unlink(p, recursive = TRUE)
    }
}
