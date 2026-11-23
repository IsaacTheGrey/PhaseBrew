# Run with Rscript from the package root, or with PhaseWeave installed.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "design-planning-output"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (file.exists("R/simulate_design.R")) {
    for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
} else {
    library(PhaseWeave)
}

periods <- c(daily = 24, lunar = 29.53 * 24)
days <- seq(0, 55, by = 5)
twilight <- 24 * ((days / 29.53) %% 1)
# 48 independent specimens per candidate schedule. Visit days have the
# same first and last calendar dates. Times and phase errors are in hours.
visits <- function(days, hours) as.vector(t(outer(days * 24, hours, "+")))
plans <- list(
    "12 days, 4 phases" = visits(days, c(0, 6, 12, 18)),
    "6 days, duplicate specimens" = rep(visits(seq(0, 55, by = 11), c(0, 6, 12, 18)), each = 2),
    "Daily phase tracks lunar phase" = rep(days * 24 + twilight +
                                          cos(seq_along(days)) * 1.5, each = 4)
)
res <- simulate_design(plans, periods, n_sim = 100, n_genes = 300,
                       amplitude = c(0.55, 0.7), dispersion = 0.2,
                       dropout = 0.1, seed = 197)
write.csv(res$summary, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(res$by_period, file.path(out, "by-period.csv"), row.names = FALSE)
pdf(file.path(out, "power.pdf"), width = 8, height = 3.2)
plot(res, metric = "power")
dev.off()
