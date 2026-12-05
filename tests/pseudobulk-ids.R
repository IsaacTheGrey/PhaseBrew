library(PhaseWeave)

# Separators, escape sequences and suffixes can appear in either original label.
samples <- c("D1|T", "D1", "D1%7CT", "D1", "D1|T", "D1", "D1", "100%", "plain")
types <- c("CD4", "T|CD4", "CD4", "T%7CCD4", "CD4", "T|CD4", "T|CD4.1", "B", "\u03b1")
cells <- paste0("cell", seq_along(samples))
meta <- data.frame(id = factor(samples), time = match(samples, unique(samples)),
                   type = factor(types), row.names = cells)
counts <- matrix(seq_len(2L * length(cells)), nrow = 2L,
                 dimnames = list(c("gene1", "gene2"), cells))
ids <- c("D1%7CT|CD4", "D1|T%7CCD4", "D1%257CT|CD4", "D1|T%257CCD4",
         "D1%7CT|CD4", "D1|T%7CCD4", "D1|T%7CCD4.1", "100%25|B", "plain|\u03b1")

check_groups <- function(x, selected, min_cells = 1L) {
    # Independently reorder metadata and counts.
    result <- pseudobulk_counts(x[, selected, drop = FALSE], meta[rev(selected), ],
                                "id", "time", "type", min_cells = min_cells)
    representatives <- selected[!duplicated(ids[selected])]
    size <- vapply(representatives, function(i) sum(ids[selected] == ids[i]), integer(1))
    representatives <- representatives[size >= min_cells]
    stopifnot(identical(colnames(result$counts), ids[representatives]),
              identical(rownames(result$samples), ids[representatives]),
              identical(result$samples$sample_id, samples[representatives]),
              identical(result$samples$cell_type, types[representatives]),
              identical(result$samples$n_cells, size[size >= min_cells]))
    for (i in representatives) {
        group_cells <- selected[samples[selected] == samples[i] & types[selected] == types[i]]
        expected <- rowSums(counts[, group_cells, drop = FALSE])
        stopifnot(all(result$counts[, ids[i]] == expected))
    }
}
fixtures <- list(counts)
if (requireNamespace("Matrix", quietly = TRUE)) {
    fixtures[[2L]] <- Matrix::Matrix(counts, sparse = TRUE)
}
for (x in fixtures) {
    check_groups(x, seq_along(cells))
    check_groups(x, rev(seq_along(cells)))
    check_groups(x, c(5L, 3L, 1L, 7L))
    check_groups(x, seq_along(cells), min_cells = 2L)
}
single <- pseudobulk_counts(counts, meta, "id", "time")
stopifnot(identical(colnames(single$counts), unique(samples)))

rejects <- function(metadata) {
    inherits(try(pseudobulk_counts(counts, metadata, "id", "time", "type"),
                 silent = TRUE), "try-error")
}
for (field in names(meta)) {
    dup <- meta
    dup$other <- meta[[field]]
    names(dup)[ncol(dup)] <- field
    stopifnot(rejects(dup))
    wide <- meta
    wide[[field]] <- I(cbind(seq_along(cells), rev(seq_along(cells))))
    stopifnot(rejects(wide))
    wide[[field]] <- I(array(seq_along(cells), dim = c(length(cells), 1L, 1L)))
    stopifnot(rejects(wide))
}
bad <- meta
bad$id <- addNA(factor(c(NA_character_, samples[-1L])))
stopifnot(rejects(bad))

# Unused metadata can still contain duplicate column names or matrices.
extras <- meta
extras$A <- extras$B <- I(cbind(1:length(cells), 1:length(cells)))
names(extras)[ncol(extras)] <- "A"
stopifnot(!rejects(extras))
