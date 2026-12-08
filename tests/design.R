library(PhaseBrew)

# Replicates and off-grid times retain their observed units and gaps.
d <- check_design(c(0, 0, 4.5, 12), periods = 24)
stopifnot(identical(class(d), "phasebrew_design"), d$model$n_samples == 4, d$model$n_times == 3,
          d$coverage$n_phases == 3, d$coverage$gap_start == 12,
          d$coverage$gap_end == 0, d$coverage$largest_gap == 12,
          d$coverage$phase_rank == 2, d$coverage$joint_rank_gain == 2,
          all(d$phases$phase == c(0, 0, 4.5, 12)), nrow(d$alias) == 0)

# A fixed collection phase and a binary phase/batch confound must be diagnosed.
s <- check_design(c(0, 24, 48))
stopifnot(s$coverage$phase_rank == 0L, s$coverage$largest_gap == 24,
          s$coverage$status == "insufficient_phase_coverage")
t <- rep(c(0, 6, 12, 18), each = 3)
m <- data.frame(time = t, batch = factor(t == 6 | t == 12))
b <- check_design(m, covariates = "batch")
stopifnot(b$coverage$phase_rank == 2L, b$coverage$adjusted_rank == 1L,
          b$coverage$status == "confounded_with_covariates",
          abs(b$coverage$nuisance_correlation - 1) < 1e-12)
identical_spaces <- check_design(0:11, c(a = 4, b = 4 / 3))
stopifnot(abs(identical_spaces$alias$max_correlation - 1) < 1e-12,
          all(identical_spaces$coverage$joint_rank_gain == 0),
          all(identical_spaces$coverage$status == "aliased_period"))

# Full rank with near-aliasing is distinct from exact aliasing.
near <- check_design(seq(0, 50, by = 2), c(24, 24.1))
stopifnot(near$alias$flagged, all(near$coverage$joint_rank_gain == 2L),
          all(near$coverage$status == "near_alias"))

# Balanced independent coverage of two clocks.
t <- seq(0, 24 * 30 - 3, by = 3)
distinct <- check_design(rep(t, each = 2), c(day = 24, month = 30 * 24))
stopifnot(distinct$alias$max_correlation < 1e-12,
          distinct$model$joint_rank == 5L,
          all(distinct$coverage$status == "estimable"))
stopifnot(inherits(try(check_design(c(1, NA)), silent = TRUE), "try-error"))

# Pooled phase coverage can mask a mutant collected at only two phases.
plan <- expand.grid(time = c(0, 6, 12, 18), replicate = 1:2,
                    genotype = c("WT", "mutA", "mutB"))
plan$time[plan$genotype == "mutB"] <- rep(c(0, 12), 4L)
outline <- check_design(plan, c(day = 24), group = "genotype", reference = "WT")
stopifnot(outline$coverage$status == "estimable",
          identical(outline$comparison$comparison, c("mutA", "mutB")),
          identical(outline$comparison$n_phases_comp, c(4L, 2L)),
          identical(outline$comparison$status, c("estimable", "insufficient_group_coverage")),
          all(outline$comparison$n_ref == 8L), outline$comparison$residual_df[1L] == 10L,
          identical(outline$comparison, check_design(plan$time, c(day = 24),
                    group = plan$genotype, reference = "WT")$comparison),
          inherits(try(check_design(plan, group = "genotype"), silent = TRUE), "try-error"))

# Full rank in both genotypes can hide a large unsampled arc in the mutant.
narrow <- plan[plan$genotype != "mutB", ]
narrow$time[narrow$genotype == "mutA"] <- rep(0:3, 2L)
window <- check_design(narrow, group = "genotype", reference = "WT")
stopifnot(window$comparison$status == "estimable", window$coverage$largest_gap == 6,
          window$comparison$largest_gap_ref == 6, window$comparison$largest_gap_comp == 21)

# A chamber per genotype is confounded even with full phase coverage in both.
ok <- plan[plan$genotype != "mutB", ]
ok$chamber <- as.character(ok$genotype)
stopifnot(check_design(ok, group = "genotype", covariates = "chamber")$comparison$status ==
              "group_confounded_with_covariates")
ok$chamber <- with(ok, genotype == "mutA" & time %in% c(6, 12))
stopifnot(check_design(ok, group = "genotype", covariates = "chamber")$comparison$status ==
              "rhythm_confounded_with_covariates")

# One residual degree of freedom and duplicated nuisance effects fail voom.
few <- data.frame(time = c(0, 6, 12, 18, 0, 6, 12), genotype = rep(c("WT", "mut"), c(4, 3)))
stopifnot(check_design(few, group = "genotype")$comparison$status == "insufficient_residual_df",
          check_design(few$time[1:4])$coverage$status == "insufficient_residual_df")
ok$copy <- ok$replicate
redundant <- check_design(ok, group = "genotype", covariates = c("replicate", "copy"))
stopifnot(redundant$comparison$status == "redundant_covariates",
          redundant$coverage$status == "redundant_covariates")

grDevices::pdf(NULL)
plot(distinct)
stopifnot(identical(plot(distinct, main = "Collection schedule", xlab = "Hours",
                         ylab = "Folded hours", pch = 4, cex = 2, col = "navy"), distinct))
# Base graphics evaluates panel.last after setting the current panel's limits.
limits <- NULL
plot(d, ylim = c(-1, 25), yaxs = "i", panel.last = limits <- graphics::par("usr"))
stopifnot(identical(limits[3:4], c(-1, 25)))
grDevices::dev.off()
