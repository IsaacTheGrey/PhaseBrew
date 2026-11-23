# Common count-model fit for rhythmicity and differential rhythmicity.
.pw_voom_covariates <- function(covariates, n) {
    design <- .pw_nuisance(covariates, n)
    colnames(design) <- paste0("cov", seq_len(ncol(design)) - 1L)
    colnames(design)[1L] <- "intercept"
    design
}

.pw_voom_fit <- function(counts, design, donor = NULL, filter_low = TRUE) {
    if (!requireNamespace("limma", quietly = TRUE) ||
        !requireNamespace("edgeR", quietly = TRUE)) {
        stop("Install the Bioconductor packages limma and edgeR for count models.")
    }
    counts <- as.matrix(.pw_count_matrix(counts))
    if (any(counts != floor(counts))) stop("Supply raw whole-number RNA-seq counts.")
    if (any(colSums(counts) == 0)) stop("Every specimen must have a positive library size.")
    genes <- rownames(counts)
    if (is.null(genes)) genes <- as.character(seq_len(nrow(counts)))
    rownames(counts) <- .pw_ids(genes, "Gene IDs", TRUE)
    if (!is.logical(filter_low) || length(filter_low) != 1L || is.na(filter_low))
        stop("filter_low must be TRUE or FALSE.")
    if (nrow(design) != ncol(counts) || any(!is.finite(design)))
        stop("design must have a finite numeric row for every specimen.")
    if (qr(design)$rank < ncol(design))
        stop("The design is rank deficient. Check phase coverage and confounded predictors.")
    residual_df <- nrow(design) - ncol(design)
    if (residual_df < 2L)
        stop("Provide at least two residual degrees of freedom for the voom trend.")

    correlation <- 0
    if (!is.null(donor)) {
        donor <- factor(.pw_ids(donor, "Donor IDs"))
        if (length(donor) != ncol(counts)) stop("Supply one donor ID per specimen.")
        if (nlevels(donor) == length(donor)) donor <- NULL
    }
    if (!is.null(donor)) {
        if (nlevels(donor) < 2L || length(donor) - nlevels(donor) < 2L || residual_df < 3L)
            stop("Consensus donor correlation requires multiple donors, at least two repeat observations, and three residual degrees of freedom.")
        donor_design <- stats::model.matrix(~ 0 + donor)
        if (qr(cbind(design, donor_design))$rank == ncol(design))
            stop("Donor effects are already included in the fixed design.")
    }

    dge <- edgeR::DGEList(counts)
    keep <- if (filter_low) edgeR::filterByExpr(dge, design = design) else rowSums(counts) > 0
    out <- list(genes = genes, keep = unname(keep), fit = NULL, weights = NULL,
                donor = donor, correlation = correlation)
    if (!any(keep)) return(out)
    if (sum(keep) < 2L) stop("Voom needs at least two retained genes to estimate a trend.")
    if (any(colSums(counts[keep, , drop = FALSE]) == 0))
        stop("A specimen has zero counts across all retained genes.")
    dge <- edgeR::normLibSizes(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
    v <- limma::voom(dge, design, plot = FALSE)
    if (!is.null(donor)) {
        if (!requireNamespace("statmod", quietly = TRUE))
            stop("Install statmod to estimate within-donor correlation.")
        correlation <- limma::duplicateCorrelation(v, design, block = donor)$consensus.correlation
        if (!is.finite(correlation)) stop("Within-donor correlation could not be estimated.")
        v <- limma::voom(dge, design, block = donor, correlation = correlation, plot = FALSE)
    }
    fit <- limma::lmFit(v, design, block = donor, correlation = correlation)
    out$fit <- limma::eBayes(fit)
    out$weights <- v$weights
    out$correlation <- correlation
    out
}

detect_rhythms_voom <- function(counts, time, periods = 24, covariates = NULL,
                                donor = NULL, filter_low = TRUE) {
    if (!(is.matrix(counts) || inherits(counts, "Matrix")))
        stop("Supply a genes-by-specimens count matrix.")
    if (!is.numeric(time) || !is.null(dim(time)) || length(time) != ncol(counts) ||
        any(!is.finite(time))) stop("Supply one finite numeric time per specimen.")
    if (!is.numeric(periods) || !is.null(dim(periods)) || !length(periods) ||
        any(!is.finite(periods) | periods <= 0) || anyDuplicated(periods))
        stop("periods must be distinct positive finite numbers in the units of time.")
    nuisance <- .pw_voom_covariates(covariates, length(time))
    pairs <- lapply(periods, function(period) {
        angle <- 2 * pi * ((time %% period) / period)
        basis <- cbind(cos(angle), sin(angle))
        basis[abs(basis) < 10 * .Machine$double.eps] <- 0
        basis
    })
    design <- cbind(nuisance, do.call(cbind, unname(pairs)))
    colnames(design) <- c(colnames(nuisance), as.vector(rbind(
        paste0("cos", seq_along(periods)), paste0("sin", seq_along(periods)))))
    model <- .pw_voom_fit(counts, design, donor, filter_low)
    tables <- lapply(seq_along(periods), function(i) {
        period <- unname(periods[i])
        ans <- data.frame(gene = model$genes, period = period, amplitude = NA_real_,
                          phase = NA_real_, F = NA_real_, p_voom = NA_real_,
                          q_voom = NA_real_, status = "filtered", stringsAsFactors = FALSE)
        if (is.null(model$fit)) return(ans)
        cols <- ncol(nuisance) + (i - 1L) * 2L + 1:2
        tab <- limma::topTable(model$fit, coef = cols, number = Inf, sort.by = "none")
        beta <- model$fit$coefficients[, cols, drop = FALSE]
        keep <- model$keep
        ans$F[keep] <- tab$F
        ans$p_voom[keep] <- tab$P.Value
        amplitude <- sqrt(rowSums(beta^2))
        ans$amplitude[keep] <- amplitude
        cycle_fraction <- atan2(beta[, 2L], beta[, 1L]) / (2 * pi)
        phase <- ((cycle_fraction %% 1) * period) %% period
        phase[amplitude <= 16 * .Machine$double.eps *
                  pmax(1, abs(model$fit$coefficients[, 1L]))] <- NA_real_
        ans$phase[keep] <- phase
        ans$status[keep] <- "ok"
        ans
    })
    out <- do.call(rbind, tables)
    tested <- is.finite(out$p_voom)
    out$q_voom[tested] <- stats::p.adjust(out$p_voom[tested], "BH")
    attr(out, "donor_correlation") <- model$correlation
    out
}
