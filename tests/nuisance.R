library(PhaseWeave)

# The offset is exact in binary, so both versions encode identical biology.
set.seed(2)
time <- 0:23
wave <- 2 * pi * time / 24
value <- round(4096 * (cos(wave) + rnorm(24, sd = 0.2))) / 4096
centered <- data.frame(value)
offset <- data.frame(value = 1e8 + value)
y <- rbind(gene = value + rnorm(24, sd = 0.2), incomplete = rnorm(24))
y[2, c(2, 5, 10)] <- NA_real_
close_enough <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-9))
detect <- function(covs) detect_rhythms(y, time, covariates = covs, permutations = 99L)
detected <- detect(offset)
stopifnot(close_enough(detected, detect(centered)),
          all(detected$status == "no_exchangeable_times"),
          all(is.na(detected$p_omnibus)), all(is.na(detected$p_rank)))
for (i in seq_len(nrow(y))) {
    response <- y[i, ]
    expected <- anova(lm(response ~ value), lm(response ~ value + cos(wave) + sin(wave)))
    stopifnot(close_enough(detected$p_harmonic[i], expected[2, "Pr(>F)"]))
}
profile <- function(covs) gene_profile(fit_rhythm_profiles(y, time, covariates = covs), "incomplete")
stopifnot(close_enough(profile(centered), profile(offset)),
          close_enough(check_design(time, covariates = centered)$coverage,
                       check_design(time, covariates = offset)$coverage))

# A specimen missing this gene can have an extreme covariate value. Fit the
# observed range, then use the same transformation to predict other specimens.
outlier <- centered
outlier$value[2] <- -1e8
incomplete <- profile(outlier)
oracle <- lm(y["incomplete", ] ~ value + cos(wave) + sin(wave), data = outlier)
stopifnot(close_enough(incomplete$components, profile(centered)$components),
          close_enough(incomplete$samples$fitted, unname(predict(oracle, newdata = outlier))))

# Near-collinear nuisance columns can be redundant for fitting but still
# distinguish samples for permutation, including on a gene's complete cases.
batch <- rep(0:2, 8)
covs <- data.frame(batch, fine = batch + seq_along(time) * 1e-12)
stopifnot(all(detect(covs)$status == "no_exchangeable_times"),
          all(detect(data.frame(batch))$status == "ok"))

if (requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    counts <- matrix(rpois(40 * 24, 200), 40)
    group <- rep(c("a", "b"), 12)
    voom <- function(covs) detect_rhythms_voom(counts, time, covariates = covs)
    differential <- function(covs) compare_rhythms(counts, time, group, covariates = covs)
    stopifnot(close_enough(voom(offset), voom(centered)),
              close_enough(differential(offset), differential(centered)))

    # Subsetting can remove the original reference level as well as an
    # interior level. Each contrast system spans the same three groups.
    batches <- factor(rep(c("B", "C", "D"), 8), levels = c("A", "B", "absent", "C", "D"))
    control <- data.frame(batch = droplevels(batches))
    helmert <- batches
    contrasts(helmert) <- contr.helmert(levels(batches))
    count_profile <- function(covs) {
        model <- fit_rhythm_profiles(counts, time, covariates = covs, method = "voom")
        gene_profile(model, "1")$samples$fitted
    }
    for (x in list(batches, ordered(batches, levels = levels(batches)), helmert)) {
        subset <- data.frame(batch = x)
        stopifnot(close_enough(voom(subset), voom(control)),
                  close_enough(differential(subset), differential(control)),
                  close_enough(count_profile(subset), count_profile(control)))
    }

    # A user-specified one-dimensional contrast among three observed levels
    # still fits just one slope. Other covariates can remain truly confounded.
    coding <- c(A = -7, B = 0, absent = 6, C = 2, D = 5)
    trend <- batches
    attr(trend, "contrasts") <- matrix(coding, dimnames = list(names(coding), "trend"))
    dose <- unname(coding[as.character(batches)])
    stopifnot(close_enough(voom(data.frame(trend)), voom(data.frame(dose))),
              inherits(try(voom(data.frame(trend, dose)), silent = TRUE), "try-error"))
}
