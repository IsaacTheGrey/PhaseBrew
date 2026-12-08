# Run from the repository root with the original GSM3290582 CT14 count CSV.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L)
    stop("Supply the CT14 .csv.gz path and optionally the GSE157077 bulk TSV path.")
source("inst/benchmarks/liver-transfer/helpers.R")
load_liver_functions()
bulk_path <- if (length(args) == 2L) args[2L] else
    system.file("extdata", "GSE157077_mouse_scn_control.tsv", package = "tauFisher",
                mustWork = TRUE)
markers <- read.csv("inst/benchmarks/taufisher-scn/results/markers.csv")

# Accumulate full library sizes while retaining only the frozen marker rows.
read_panel <- function(path, genes) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    cells <- scan(text = readLines(con, n = 1L), what = character(), sep = ",", quiet = TRUE)
    depth <- numeric(length(cells))
    panel <- matrix(NA_integer_, length(genes), length(cells), dimnames = list(genes, cells))
    repeat {
        lines <- readLines(con, n = 64L)
        if (!length(lines)) break
        sep <- regexpr(",", lines, fixed = TRUE)
        ids <- toupper(gsub('"', '', substring(lines, 1L, sep - 1L), fixed = TRUE))
        rows <- strsplit(substring(lines, sep + 1L), ",", fixed = TRUE)
        for (i in seq_along(rows)) {
            counts <- as.integer(rows[[i]])
            stopifnot(length(counts) == length(cells), !anyNA(counts))
            depth <- depth + counts
            if (ids[i] %in% genes) panel[ids[i], ] <- counts
        }
    }
    stopifnot(!anyNA(panel), all(depth > 0), !anyDuplicated(cells))
    list(counts = panel, depth = depth)
}
query <- read_panel(args[1L], unique(markers$gene))
expr <- log2(1e6 * sweep(query$counts, 2L, query$depth, "/") + 0.5)
# Combining all non-panel genes in one row retains the exact library totals.
counts <- rbind(query$counts, other_genes = query$depth - colSums(query$counts))

# Match the published pooled benchmark's preparation of the independent reference.
bulk <- read.delim(bulk_path)
bulk <- bulk[complete.cases(bulk[, -1L]), ]
symbol <- toupper(bulk$ID)
train <- rowsum(as.matrix(bulk[, -1L]), group = symbol)
train <- train / as.numeric(table(symbol)[rownames(train)])
reference <- normalize_counts(train)
cell_reference <- log1p(1e4 * sweep(train[rownames(query$counts), , drop = FALSE],
                                     2L, colSums(train), "/"))
zt <- as.integer(do.call(rbind, strsplit(colnames(train), "_", fixed = TRUE))[, 2L])
for (panel in unique(markers$panel)) {
    genes <- markers$gene[markers$panel == panel]
    detected <- colSums(query$counts[genes, , drop = FALSE] > 0)
    fit <- infer_phase(expr, genes, method = "within_specimen",
                       reference_expression = reference, reference_time = zt)
    guarded <- infer_cell_phase(counts, genes, cell_reference, zt)
    ok <- fit$status == "ok"
    print(data.frame(panel, cells = length(detected), median_detected = median(detected),
                     at_least_three = sum(detected >= 3L), estimable = sum(ok),
                     estimable_below_three = sum(ok & detected < 3L),
                     scored_after_screening = sum(guarded$status == "ok")), row.names = FALSE)
}
