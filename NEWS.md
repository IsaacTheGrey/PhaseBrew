# PhaseWeave 0.3.2

* Four executable vignettes walk through bulk RNA-seq rhythm detection and gene plots, cell-type pseudobulk analysis, marker-based phase prediction, and sampling-design simulation.

# PhaseWeave 0.3.1

* `detect_rhythms_voom()` now uses each gene's precision weights for the full and reduced models in its two-coefficient test, including fits with repeated donors. The earlier calculation used a common coefficient correlation. Recompute voom p-values, BH adjustments, and rankings when upgrading. The fitted coefficients and expression profiles use the same model as in 0.3.0. Numerically flat fitted rhythms now receive F = 0 and p = 1.
* The ensemble obtains permutation tail ranks by partial selection and preserves conservative treatment of ties. Rank statistics use the original observed expression ordering. Power-of-two scaling protects squared norms for very large and very small expression units.
* The sampling simulator gives equivalent plans the same seeded results when their specimen rows are reordered. The comparison plot adapts to narrow devices.
* Gene profiles return a missing fitted value for an unobserved specimen whose nuisance effect cannot be estimated. Harmonic peaks remain available when a change of expression units makes an otherwise well-resolved amplitude very small. The platycycle export preserves identifiers that the viewer would otherwise parse as numbers or missing data.
