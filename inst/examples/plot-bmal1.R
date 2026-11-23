# Generate a clock-gene figure from the public GSE108688 liver RNA-seq study.
# Run from the package root or with PhaseWeave installed. compareRhythms
# supplies the count matrix locally without downloading raw sequence files.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "Bmal1-profile.png"
if (file.exists("R/gene_plot.R")) {
    for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
} else {
    library(PhaseWeave)
}
data("high_fat_diet_rnaseq", package = "compareRhythms")
normal <- grepl("^NC_ZT", colnames(high_fat_diet_rnaseq))
counts <- high_fat_diet_rnaseq[, normal, drop = FALSE]
time <- as.numeric(sub("^NC_ZT([0-9]+)_.*$", "\\1", colnames(counts)))
fit <- fit_rhythm_profiles(counts, time, periods = 24, method = "voom")
profile <- gene_profile(fit, "ENSMUSG00000055116.6")
png(out, width = 1200, height = 760, res = 144)
par(mar = c(4.6, 4.8, 3.3, 1.3))
plot(profile, view = "phase", time_unit = "hours",
     main = "Bmal1 expression in mouse liver", xlab = "Zeitgeber time (hours)",
     ylab = "Expression (voom log2 CPM)", xaxt = "n")
axis(1, at = seq(0, 24, by = 4))
legend("bottomright", legend = c("Normal-chow specimens", "24-hour fit"),
       col = c("#633F20", "#1D5F73"), pt.bg = "#DEA35C",
       pch = c(21, NA), lty = c(NA, 1), lwd = c(NA, 2), bty = "n")
dev.off()
