# Common count-model fit for rhythmicity and differential rhythmicity.
.pb_voom_covariates <- function(covariates, n) {
    design <- .pb_nuisance(covariates, n)
    colnames(design) <- paste0("cov", seq_len(ncol(design)) - 1L)
    colnames(design)[1L] <- "intercept"
    design
}

.pb_voom_fit <- function(counts, design, n_harmonic, donor = NULL, filter_low = TRUE,
                         keep_expression = FALSE, allow_fractional = FALSE) {
    if (!requireNamespace("limma", quietly = TRUE) ||
        !requireNamespace("edgeR", quietly = TRUE)) {
        stop("Install the Bioconductor packages limma and edgeR for count models.")
    }
    counts <- as.matrix(.pb_count_matrix(counts))
    if (!is.logical(allow_fractional) || length(allow_fractional) != 1L ||
        !is.null(dim(allow_fractional)) || is.na(allow_fractional))
        stop("allow_fractional must be TRUE or FALSE.")
    if (!allow_fractional && any(counts != floor(counts)))
        stop("Supply raw whole-number RNA-seq counts or set allow_fractional = TRUE for fractional read assignments.")
    if (any(colSums(counts) == 0)) stop("Every specimen must have a positive library size.")
    genes <- rownames(counts)
    if (is.null(genes)) genes <- as.character(seq_len(nrow(counts)))
    rownames(counts) <- .pb_ids(genes, "Gene IDs", TRUE)
    if (!is.logical(filter_low) || length(filter_low) != 1L || is.na(filter_low))
        stop("filter_low must be TRUE or FALSE.")
    if (nrow(design) != ncol(counts) || any(!is.finite(design)))
        stop("design must have a finite numeric row for every specimen.")
    nuisance <- seq_len(ncol(design) - n_harmonic)
    if (qr(design)$rank < ncol(design) ||
        .pb_clock_rank(design[, -nuisance, drop = FALSE],
                       qr(design[, nuisance, drop = FALSE])) < n_harmonic)
        stop("The design is rank deficient. Check phase coverage and confounded predictors.")
    residual_df <- nrow(design) - ncol(design)
    if (residual_df < 2L)
        stop("Provide at least two residual degrees of freedom for the voom trend.")

    correlation <- 0
    if (!is.null(donor)) {
        donor <- factor(.pb_ids(donor, "Donor IDs"))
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
    if (keep_expression) out$expression <- v$E
    out$weights <- v$weights
    out$correlation <- correlation
    out
}

# Upper bound on squared floating-point residuals from fitting a response of
# this weighted energy. Use the same scale for detection, contrasts and plots.
.pb_roundoff_ss <- function(energy, n) (max(16, n) * .Machine$double.eps)^2 * energy

.pb_donor_chol <- function(model) {
    if (is.null(model$donor) || is.null(model$correlation) || model$correlation == 0) return(NULL)
    donors <- as.character(model$donor)
    correlation <- outer(donors, donors, "==") * model$correlation
    diag(correlation) <- 1
    chol(correlation)
}

.pb_clock_basis <- function(time, periods) {
    pairs <- lapply(periods, function(period) {
        angle <- 2 * pi * .pb_phase_fraction(time, period)
        basis <- cbind(cos(angle), sin(angle))
        basis[abs(basis) < 10 * .Machine$double.eps] <- 0
        basis
    })
    basis <- do.call(cbind, unname(pairs))
    colnames(basis) <- as.vector(rbind(paste0("cos", seq_along(periods)),
                                       paste0("sin", seq_along(periods))))
    basis
}

.pb_clock_design <- function(time, n, periods, covariates, scale_nuisance = TRUE) {
    if (!is.numeric(time) || !is.null(dim(time)) || length(time) != n ||
        any(!is.finite(time))) stop("Supply one finite numeric time per specimen.")
    if (!is.numeric(periods) || !is.null(dim(periods)) || !length(periods) ||
        any(!is.finite(periods) | periods <= 0) || anyDuplicated(periods))
        stop("periods must be distinct positive finite numbers in the units of time.")
    nuisance <- .pb_voom_covariates(covariates, n)
    if (scale_nuisance) nuisance <- .pb_scale_nuisance(nuisance)
    cbind(nuisance, .pb_clock_basis(time, periods))
}

detect_rhythms_voom <- function(counts, time, periods = 24, covariates = NULL,
                                donor = NULL, filter_low = TRUE, allow_fractional = FALSE) {
    if (!(is.matrix(counts) || inherits(counts, "Matrix")))
        stop("Supply a genes-by-specimens count matrix.")
    design <- .pb_clock_design(time, ncol(counts), periods, covariates)
    n_nuisance <- ncol(design) - 2L * length(periods)
    model <- .pb_voom_fit(counts, design, 2L * length(periods), donor, filter_low,
                          keep_expression = TRUE, allow_fractional = allow_fractional)
    if (!is.null(model$fit)) {
        # Measure the numerical RSS floor on the same scale as the fitted GLS.
        # Conditioning can amplify a roundoff residual into a sizable coefficient.
        weighted <- model$expression * sqrt(model$weights)
        chol_cor <- .pb_donor_chol(model)
        energy <- if (is.null(chol_cor)) rowSums(weighted^2) else
            colSums(backsolve(chol_cor, t(weighted), transpose = TRUE)^2)
        roundoff_ss <- .pb_roundoff_ss(energy, ncol(counts))
    }
    tables <- lapply(seq_along(periods), function(i) {
        period <- unname(periods[i])
        ans <- data.frame(gene = model$genes, period = period, amplitude = NA_real_,
                          phase = NA_real_, F = NA_real_, p_voom = NA_real_,
                          q_voom = NA_real_, status = "filtered", stringsAsFactors = FALSE)
        if (is.null(model$fit)) return(ans)
        cols <- n_nuisance + (i - 1L) * 2L + 1:2
        # Nest the fits under the same gene-specific weights and donor covariance.
        # The extra residual sum of squares is the conditional two-df numerator.
        reduced <- limma::lmFit(model$expression, design[, -cols, drop = FALSE],
                                weights = model$weights, block = model$donor,
                                correlation = model$correlation)
        full <- model$fit
        rss_full <- full$sigma^2 * full$df.residual
        rss_reduced <- reduced$sigma^2 * reduced$df.residual
        stat <- pmax(0, rss_reduced - rss_full) / (2 * full$s2.post)
        beta <- full$coefficients[, cols, drop = FALSE]
        keep <- model$keep
        amplitude <- sqrt(rowSums(beta^2))
        negligible <- rss_reduced <= roundoff_ss | amplitude <= 16 * .Machine$double.eps *
            pmax(1, abs(full$coefficients[, 1L]))
        # Perfectly flat profiles can have tiny nonzero RSS and posterior
        # variance from floating-point arithmetic alone.
        stat[which(negligible)] <- 0
        ans$F[keep] <- stat
        ans$p_voom[keep] <- stats::pf(stat, 2, full$df.total, lower.tail = FALSE)
        ans$amplitude[keep] <- amplitude
        cycle_fraction <- atan2(beta[, 2L], beta[, 1L]) / (2 * pi)
        phase <- ((cycle_fraction %% 1) * period) %% period
        phase[which(negligible)] <- NA_real_
        ans$phase[keep] <- phase
        ans$status[keep] <- ifelse(is.finite(ans$p_voom[keep]), "ok", "nonestimable")
        ans
    })
    out <- do.call(rbind, tables)
    tested <- is.finite(out$p_voom)
    out$q_voom[tested] <- stats::p.adjust(out$p_voom[tested], "BH")
    attr(out, "donor_correlation") <- model$correlation
    out
}
