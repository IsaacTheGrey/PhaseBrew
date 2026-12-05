library(PhaseWeave)

x <- cbind(A = c(2.5, 2.5, 0), B = c(0, 3, 5))
rownames(x) <- c("first", "second", "third")
total <- colSums(x)
expected <- log2(sweep(x, 2, total, "/") * 1e6 + 0.25)
details <- normalize_counts(x, 0.25, return_details = TRUE)
stopifnot(identical(normalize_counts(x, 0.25), expected),
          identical(details$expression, expected),
          identical(names(details), c("expression", "samples")),
          identical(names(details$samples), c("sample", "library_size", "norm_factor",
                    "effective_library_size", "top_gene", "top_fraction")),
          identical(details$samples$sample, colnames(x)),
          identical(details$samples$top_gene, c("first", "third")),
          identical(details$samples$top_fraction, c(0.5, 0.625)),
          identical(details$samples$norm_factor, c(1, 1)),
          identical(details$samples$effective_library_size, unname(total)))

unnamed <- normalize_counts(unname(x), return_details = TRUE)
stopifnot(identical(unnamed$samples$sample, c("1", "2")),
          identical(unnamed$samples$top_gene, c("1", "3")),
          is.null(dimnames(unnamed$expression)))
for (value in list(NA, 1, c(TRUE, FALSE), matrix(TRUE))) {
    stopifnot(inherits(try(normalize_counts(x, return_details = value),
                           silent = TRUE), "try-error"))
}
stopifnot(inherits(try(normalize_counts(x, method = "other"), silent = TRUE), "try-error"),
          inherits(try(normalize_counts(cbind(x, 0)), silent = TRUE), "try-error"))

if (requireNamespace("edgeR", quietly = TRUE)) {
    # A shift in the largest feature's share affects the library size, while
    # the remaining features have shared abundances across the libraries.
    counts <- cbind(A = c(2:13, 30), B = c(4:15, 400), C = c(3:14, 45)) + 0.25
    rownames(counts) <- paste0("g", seq_len(nrow(counts)))
    sizes <- colSums(counts)
    factors <- edgeR::normLibSizes(counts, method = "TMM")
    expected <- log2(sweep(counts, 2, sizes * factors, "/") * 1e6 + 0.5)
    result <- normalize_counts(counts, method = "TMM", return_details = TRUE)
    stopifnot(identical(result$expression, expected),
              identical(result$samples$norm_factor, unname(factors)),
              identical(result$samples$effective_library_size, unname(sizes * factors)),
              all(result$samples$top_gene == "g13"),
              identical(result$samples$top_fraction, unname(counts["g13", ] / sizes)),
              any(abs(factors - 1) > 0.1))
    for (small in list(counts[, 1, drop = FALSE], counts[1, , drop = FALSE])) {
        stopifnot(all(normalize_counts(small, method = "TMM",
                                      return_details = TRUE)$samples$norm_factor == 1))
    }
    # edgeR can warn and fall back to a neutral TMM factor with no overlap.
    disjoint <- diag(3)
    separate <- suppressWarnings(normalize_counts(disjoint, method = "TMM", return_details = TRUE))
    stopifnot(identical(separate$samples$norm_factor,
                        suppressWarnings(edgeR::normLibSizes(disjoint, method = "TMM"))))

    if (requireNamespace("Matrix", quietly = TRUE)) {
        sparse <- Matrix::Matrix(counts, sparse = TRUE)
        stopifnot(identical(normalize_counts(sparse, method = "TMM", return_details = TRUE),
                            result))
    }
}
