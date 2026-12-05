.pw_count_matrix <- function(counts) {
    if (inherits(counts, "Matrix")) {
        if (!requireNamespace("Matrix", quietly = TRUE)) {
            stop("Install Matrix to use a Matrix count object.")
        }
        if (!inherits(counts, "dMatrix")) {
            stop("Supply a numeric Matrix with gene counts.")
        }
        if (!inherits(counts, "sparseMatrix")) {
            counts <- as.matrix(counts)
        }
    }
    sparse <- inherits(counts, "sparseMatrix")
    if (!sparse && !(is.matrix(counts) && is.numeric(counts))) {
        stop("counts must be a numeric genes-by-observations matrix.")
    }
    if (!nrow(counts) || !ncol(counts)) {
        stop("counts must have at least one gene and one column.")
    }
    values <- if (sparse) counts@x else counts
    if (any(!is.finite(values)) || any(values < 0)) {
        stop("counts must contain finite nonnegative values.")
    }
    counts
}

.pw_ids <- function(x, label, unique_required = FALSE) {
    if (is.null(x) || !is.atomic(x) || !is.null(dim(x)) || anyNA(x)) {
        stop(label, " must be a vector of nonmissing identifiers.")
    }
    x <- as.character(x)
    if (anyNA(x) || any(!nzchar(trimws(x))) || (unique_required && anyDuplicated(x))) {
        stop(label, " contains missing, empty, or duplicated identifiers.")
    }
    x
}

pseudobulk_counts <- function(counts, cell_data, sample_col = "sample_id",
                             time_col = "time", cell_type_col = NULL,
                             min_cells = 1L) {
    counts <- .pw_count_matrix(counts)
    cells <- .pw_ids(colnames(counts), "Column names of counts", TRUE)
    if (!is.data.frame(cell_data)) {
        stop("cell_data must be a data.frame with cell identifiers as row names.")
    }
    if (!is.numeric(min_cells) || length(min_cells) != 1L ||
        !is.finite(min_cells) || min_cells < 1 || min_cells != floor(min_cells)) {
        stop("min_cells must be one positive integer.")
    }
    cols <- list(sample_col, time_col)
    if (!is.null(cell_type_col)) cols <- c(cols, list(cell_type_col))
    valid <- vapply(cols, function(x) {
        is.character(x) && is.null(dim(x)) && length(x) == 1L && !is.na(x) &&
            nzchar(x) && sum(names(cell_data) == x, na.rm = TRUE) == 1L
    }, logical(1))
    if (!all(valid) || anyDuplicated(unlist(cols))) {
        stop("Supply distinct metadata column names that each occur exactly once in cell_data.")
    }
    idx <- match(cells, rownames(cell_data))
    if (length(cells) != nrow(cell_data) || anyNA(idx)) {
        stop("cell_data row names must match the set of counts column names.")
    }
    sample_id <- .pw_ids(cell_data[[sample_col]], "Sample IDs")[idx]
    time <- cell_data[[time_col]]
    if (!is.numeric(time) || !is.null(dim(time)) || any(!is.finite(time))) {
        stop("Each cell must have a finite numeric collection time.")
    }
    time <- time[idx]
    if (any(time != time[match(sample_id, sample_id)])) {
        stop("A sample ID has multiple times. Use a unique ID per collection.")
    }

    group_key <- sample_id
    cell_type <- NULL
    if (!is.null(cell_type_col)) {
        cell_type <- .pw_ids(cell_data[[cell_type_col]], "Cell types")[idx]
        group_key <- paste(match(sample_id, unique(sample_id)),
                           match(cell_type, unique(cell_type)), sep = "/")
    }
    first <- !duplicated(group_key)
    group <- match(group_key, group_key[first])
    samples <- data.frame(sample_id = sample_id[first], time = time[first],
                          stringsAsFactors = FALSE)
    ids <- samples$sample_id
    if (!is.null(cell_type)) {
        samples$cell_type <- cell_type[first]
        escape_label <- function(x) {
            x <- gsub("%", "%25", x, fixed = TRUE)
            gsub("|", "%7C", x, fixed = TRUE)
        }
        ids <- paste(escape_label(ids), escape_label(samples$cell_type), sep = "|")
    }
    samples$n_cells <- tabulate(group, nrow(samples))
    keep <- samples$n_cells >= min_cells
    if (!any(keep)) stop("No observed groups meet min_cells.")
    if (inherits(counts, "sparseMatrix")) {
        membership <- Matrix::sparseMatrix(i = seq_along(group), j = group,
                                            x = 1, dims = c(length(group), length(ids)))
        totals <- counts %*% membership
    } else {
        # Sum in double precision even when the source stores integer counts.
        storage.mode(counts) <- "double"
        totals <- t(rowsum(t(counts), group, reorder = FALSE))
    }
    dimnames(totals) <- list(rownames(counts), ids)
    rownames(samples) <- ids
    list(counts = totals[, keep, drop = FALSE], samples = samples[keep, , drop = FALSE])
}

normalize_counts <- function(counts, prior_count = 0.5,
                             method = c("library_size", "TMM"), return_details = FALSE) {
    counts <- .pw_count_matrix(counts)
    method <- match.arg(method)
    if (!is.logical(return_details) || length(return_details) != 1L ||
        !is.null(dim(return_details)) || is.na(return_details))
        stop("return_details must be TRUE or FALSE.")
    if (!is.numeric(prior_count) || length(prior_count) != 1L ||
        !is.finite(prior_count) || prior_count <= 0) {
        stop("prior_count must be one finite positive number, in CPM units.")
    }
    sizes <- if (inherits(counts, "sparseMatrix")) Matrix::colSums(counts) else colSums(counts)
    if (any(!is.finite(sizes) | sizes <= 0)) stop("Every library must have a positive finite total.")
    counts <- as.matrix(counts)
    factors <- rep(1, ncol(counts))
    if (method == "TMM") {
        if (!requireNamespace("edgeR", quietly = TRUE))
            stop("Install the Bioconductor package edgeR for TMM normalization.")
        factors <- edgeR::normLibSizes(counts, lib.size = sizes, method = "TMM")
    }
    effective <- sizes * factors
    if (any(!is.finite(effective) | effective <= 0))
        stop("Normalization produced an invalid effective library size. Check library totals and shared expressed genes.")
    cpm <- sweep(counts, 2L, effective, "/") * 1e6
    expression <- log2(cpm + prior_count)
    if (!return_details) return(expression)

    top <- apply(counts, 2L, which.max)
    sample <- colnames(counts)
    genes <- rownames(counts)
    if (is.null(sample)) sample <- as.character(seq_len(ncol(counts)))
    if (is.null(genes)) genes <- as.character(seq_len(nrow(counts)))
    samples <- data.frame(sample, library_size = sizes, norm_factor = factors,
                          effective_library_size = effective, top_gene = genes[top],
                          top_fraction = counts[cbind(top, seq_along(top))] / sizes,
                          row.names = NULL, stringsAsFactors = FALSE)
    list(expression = expression, samples = samples)
}
