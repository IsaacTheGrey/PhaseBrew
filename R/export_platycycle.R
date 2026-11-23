export_platycycle <- function(fit, genes, directory, view = c("elapsed", "phase"),
                              period = fit$periods[1L], time_unit = "hours") {
    view <- match.arg(view)
    if (!inherits(fit, "phaseweave_profile_fit"))
        stop("Supply a fit from fit_rhythm_profiles().")
    if (!is.character(genes) || !length(genes) || anyNA(genes) ||
        any(!nzchar(genes)) || anyDuplicated(tolower(genes)))
        stop("Select genes with unique, nonempty IDs (case-insensitive in platycycle).")
    if (!is.character(time_unit) || length(time_unit) != 1L || is.na(time_unit) ||
        !nzchar(time_unit)) stop("Supply a nonempty time unit.")
    if (!is.character(directory) || length(directory) != 1L || is.na(directory) ||
        !nzchar(directory) || file.exists(directory) || !dir.exists(dirname(directory)))
        stop("Supply a new output directory within an existing folder.")
    if (!requireNamespace("jsonlite", quietly = TRUE))
        stop("Install jsonlite to export viewer configuration.")
    directory <- file.path(normalizePath(dirname(directory)), basename(directory))
    stage <- tempfile(".phaseweave-", tmpdir = dirname(directory))
    if (!dir.create(stage)) stop("Could not stage the export.")
    on.exit(unlink(stage, recursive = TRUE))

    # Stream genes to a wide CSV to bound memory when browsing a large panel.
    expr_path <- file.path(stage, "expression.csv")
    con <- file(expr_path, "wt", encoding = "UTF-8")
    on.exit(if (!is.null(con)) close(con), add = TRUE, after = FALSE)
    for (i in seq_along(genes)) {
        profile <- gene_profile(fit, genes[i], period = period)
        obs <- profile$samples
        axis <- if (view == "elapsed") "time" else "phase"
        curve <- if (view == "elapsed") profile$elapsed_curve else profile$phase_curve
        points <- if (view == "elapsed") obs$elapsed_value else obs$phase_value
        if (i == 1L) {
            grid <- curve[[axis]]
            ids <- c(paste0("specimen_", seq_len(nrow(obs))),
                     paste0("curve_", seq_along(grid)))
            # Preserve actual specimen IDs separately. Synthetic columns are
            # prediction grid values and receive their own viewer trace.
            md <- data.frame(sample_id = ids, timepoint = c(obs[[axis]], grid),
                             replicate = c(obs$sample_id, rep("fit", length(grid))),
                             trace = rep(c("Specimens", "Fitted curve"), c(nrow(obs), length(grid))))
            utils::write.csv(md, file.path(stage, "metadata.csv"), row.names = FALSE)
            utils::write.table(t(c("gene_id", ids)), con, sep = ",", row.names = FALSE,
                               col.names = FALSE, qmethod = "double")
        } else if (!identical(grid, curve[[axis]])) {
            stop("These genes have different prediction grids.")
        }
        id <- paste0('"', gsub('"', '""', genes[i], fixed = TRUE), '"')
        vals <- c(points, curve$value)
        # Keep missing measurements empty so Dataset.gene_time_course omits them.
        line <- paste(ifelse(is.na(vals), "", sprintf("%.16g", vals)), collapse = ",")
        writeLines(paste(id, line, sep = ","), con, useBytes = TRUE)
    }
    close(con)
    con <- NULL
    config <- list(kind = paste0("phaseweave_", view), name = paste("PhaseWeave", view),
                   period = unname(period), time_unit = time_unit,
                   expression_file = "expression.csv", metadata_file = "metadata.csv",
                   normalization = "none", group_by = "trace",
                   value_label = if (fit$method == "voom") "Model-scale expression (log2 CPM)"
                                 else "Model-scale expression")
    jsonlite::write_json(config, file.path(stage, "config.json"), auto_unbox = TRUE,
                         pretty = TRUE, digits = NA)
    if (file.exists(directory) || !file.rename(stage, directory)) stop("Could not publish the export.")
    invisible(directory)
}
