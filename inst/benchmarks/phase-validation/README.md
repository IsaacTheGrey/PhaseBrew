# Circular phase interval validation

A 90% predictive arc covered the held-out phase in **90.6%** of matched synthetic specimens. Its median width was **2.48 hours** on a 24-hour clock. With a systematic three-hour marker shift in a new batch, coverage fell to **10.1%** while the median interval width stayed similar.

| Scenario | Coverage | Median width (h) | Median absolute circular error (h) |
|---|---:|---:|---:|
| Matched panel | 90.6% | 2.48 | 0.48 |
| Marker phases supplied with jitter | 90.9% | 4.09 | 0.82 |
| Strongest half of markers removed | 90.7% | 4.80 | 0.84 |
| Shifted test batch | 10.1% | 2.42 | 2.97 |

For each of 25 seeded trials, 20 sinusoidal markers generated continuous normalized expression in 30 training, 39 interval-calibration and 60 test specimens at independently drawn uniform phases. Measurement noise varied between specimens. Training samples supplied marker baselines and amplitudes. In the jitter scenario, each marker's expected peak was perturbed once by a Gaussian error with SD two hours before training and calibration. In the dropout scenario the ten highest-amplitude markers were removed from the panel across all splits. Each scenario has 1,500 test predictions, with the same specimens reused across the first three scenarios. Results pool held-out specimens across trials. Per-seed metrics capture variation between calibration cohorts.

The shifted batch was generated with a three-hour lag in all marker peaks relative to the labeled phase. Calibration specimens retained the original panel behavior. Such a shift yields internally consistent markers, so a narrow interval can still miss the true phase. Validation on independent biological batches and labeled specimens with a consistent phase origin is important for interpreting empirical coverage. These simulations benchmark the interval algorithm under specified expression and phase distributions.

From the package source root, run the following command.

```sh
Rscript --vanilla inst/benchmarks/phase-validation/run.R phase-validation-output
```

[Results by seed](results/per-seed.csv) · [Pooled summary](results/summary.csv)
