# Run from the package checkout after generating the two prediction tables.
args <- commandArgs(trailingOnly = TRUE)
bench <- "inst/benchmarks"
liver_dir <- file.path(bench, "taufisher", "results")
scn_dir <- file.path(bench, "taufisher-scn", "results")
output <- if (length(args)) args[[1L]] else file.path(liver_dir, "paired-errors.png")
liver <- read.csv(file.path(liver_dir, "predictions.csv"))
liver <- subset(liver, method == "tauFisher" | panel == "PhaseBrew")
scn <- read.csv(file.path(scn_dir, "predictions.csv"))
scn <- subset(scn, method == "tauFisher" | panel == "phase-balanced")

paired <- function(method, sample, error) {
    x <- data.frame(method, sample, error)
    stopifnot(!anyDuplicated(x[c("sample", "method")]))
    reshape(x, idvar = "sample", timevar = "method", direction = "wide")
}
liver_pair <- function(experiment, diet) {
    d <- liver[liver$experiment == experiment & liver$target_diet == diet, ]
    paired(d$method, d$sample, d$abs_error_h)
}
panels <- list(
    "Liver RNA-seq\nHeld-out replicates" = liver_pair("held_out_replicate_RNA", "NC"),
    "Liver RNA-seq\nChow to high fat" = liver_pair("held_out_diet_RNA", "HFD"),
    "Liver microarray\nNormal chow" = liver_pair("external_array", "NC"),
    "Liver microarray\nHigh fat" = liver_pair("external_array", "HFD"),
    "SCN pseudobulk\nPooled by collection time" = paired(scn$method, scn$profile, scn$error_h)
)
stopifnot(identical(unname(vapply(panels, nrow, integer(1L))), c(18L, 18L, 18L, 18L, 12L)))

png(output, width = 1680, height = 1140, res = 175, bg = "white")
par(mfrow = c(2, 3), mar = c(2.3, 2.4, 3.2, 0.6), oma = c(2.3, 2.5, 0.4, 0.4))
for (label in names(panels)) {
    d <- panels[[label]]
    plot(NA, xlim = c(0, 12), ylim = c(0, 12), asp = 1, axes = FALSE,
         xlab = "", ylab = "", main = label, cex.main = 0.96)
    at <- seq(0, 12, 3)
    abline(h = at, v = at, col = "grey90", lwd = 0.6)
    abline(0, 1, col = "grey45", lty = 2)
    axis(1, at = at, cex.axis = 0.8)
    axis(2, at = at, cex.axis = 0.8, las = 1)
    points(d$error.PhaseBrew, d$error.tauFisher, pch = 21, cex = 0.85,
           col = "#18586B", bg = adjustcolor("#428CA1", alpha.f = 0.48))
    points(d[["error.PhaseBrew within-specimen"]], d$error.tauFisher, pch = 2,
           cex = 1.10, col = "#A94916")
}
plot.new()
text(0.03, 0.91, "Absolute circular error", adj = 0, font = 2)
legend("topleft", inset = c(0, 0.16), legend = c("Calibrated", "Within specimen"),
       pch = c(21, 2), col = c("#18586B", "#A94916"), pt.bg = c("#9CC1CC", NA),
       bty = "n", cex = 0.88)
text(0.03, 0.29, paste("Each symbol is one paired target.",
                       "The dashed line is equal error.",
                       "Below it, tauFisher was closer",
                       "to the collection time.", sep = "\n"), adj = 0, cex = 0.88)
mtext("PhaseBrew error (hours)", side = 1, outer = TRUE, line = 0.65)
mtext("tauFisher error (hours)", side = 2, outer = TRUE, line = 0.75)
invisible(dev.off())
