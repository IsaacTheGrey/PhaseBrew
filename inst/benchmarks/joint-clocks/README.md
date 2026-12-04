# Can the sampling schedule distinguish daily and lunar rhythms?

Across eight simulated experiments, moving collections across the day allowed the joint model to recover 99.1% of planted gene–clock effects. Restricting collections to nearly matching daily and lunar phases reduced conditional-test sensitivity to 0.3%. Fitting each period separately in that schedule assigned the other clock to 99.4% of genes that had just one true clock.

| Collection schedule | Voom fit | Clock correlation | Sensitivity | Wrong-clock call rate | Mean false discovery proportion |
|---|---|---:|---:|---:|---:|
| Crossed | Joint | 0.243 | 99.1% | 0.9% | 3.1% |
| Crossed | Separate | 0.243 | 97.1% | 4.5% | 5.0% |
| Near-aliased | Joint | 0.992 | 0.3% | 0.0% | 0.0% |
| Near-aliased | Separate | 0.992 | 95.3% | 99.4% | 36.3% |

Each comparison uses two prespecified periods, 24 and 708.72 hours. A joint voom model tests each cosine/sine pair conditional on the other pair. Separate fits test each pair on its own. Clock correlation is the largest canonical correlation between the two harmonic pairs after centering. The near-aliased design still had full rank in every simulation. Its joint fit averaged 0.5 discoveries per experiment, demonstrating the cost of trying to separate two nearly indistinguishable clocks.

## Simulation and metrics

For seeds 1041–1048, each experiment selects 80 of 89 nominal collection times separated by 1/(1/24 − 1/708.72) hours. At these nominal times, the daily and lunar phase fractions coincide. One schedule perturbs each collection by up to one hour, and the other spreads collection times across a 24-hour window using the same uniform variates. Both designs span approximately three lunar cycles. Forty times have one independent specimen and forty have two.

Of 360 genes, 240 are null, 40 have only a daily rhythm, 40 have only a lunar rhythm and 40 have both. The expected log2 abundance adds the two harmonic components, with independent random peak phases and half-amplitudes of 0.40–0.95 for active clocks. Simulated negative-binomial counts include gene-specific dispersion and specimen-specific library depth. Both pipelines test the same genes without expression filtering. BH adjustment covers all 720 gene–period hypotheses per method, seed and schedule.

Sensitivity counts detections among the 160 planted gene–clock effects. Wrong-clock rate counts lunar calls among daily-only genes and daily calls among lunar-only genes, with 80 opportunities per dataset. False discovery proportion includes all unplanted gene–clock calls, and is zero for an empty discovery set. Table values are unweighted means over seeds. These rates describe the specified simulation and will depend on phase coverage, signal size, dispersion and sample count.

## Reproduce

From the package root, run the following command. The [results directory](results) records each seed, means and package versions.

```sh
Rscript --vanilla inst/benchmarks/joint-clocks/run.R joint-clock-results
```
