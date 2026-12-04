# Genome-scale bulk RNA-seq benchmark

At a BH threshold of 0.05, the default 999-permutation ensemble made zero discoveries in three 1%-prevalence experiments. Harmonic regression recovered 73.8% of planted rhythms and voom recovered 83.0% when retaining all 20,000 genes. All methods made zero discoveries in the three global-null datasets. Three null experiments give limited evidence about study-level error rates.

| Method | Sparse datasets | Sensitivity | Mean false discovery proportion | Median elapsed time |
|---|---:|---:|---:|---:|
| Harmonic | 3 | 73.8% | 3.9% | 0.045 s |
| Ensemble, 999 permutations | 3 | 0% | 0% | 4.26 s |
| Voom, all nonzero genes | 3 | 83.0% | 3.1% | 0.95 s |
| Voom, default expression filter | 3 | 68.7% | 2.6% | 0.67 s |

Each sensitivity and false discovery proportion (FDP) is the mean of three study-level values. FDP is defined as zero when there are no discoveries. Times summarize all six timed datasets. The voom filter retained about 15,000 genes per run and excluded most of the low-count stratum. The unfiltered fit recovered 56.7% of the planted low-count rhythms and the filtered fit recovered zero. Thus the preferred filtering policy depends on the expression range of biological interest.

## Permutation resolution

With 20,000 tests, a BH threshold of 0.05, and a p-value floor of 0.001, rank 400 is the earliest possible BH crossing. Only 200 genes are rhythmic in these simulations. The default ensemble had about 133 genes at the p-value floor on average across sparse datasets. Unadjusted null rejection averaged 4.95% at p ≤ 0.05 despite the complete loss of BH discoveries.

A prespecified rerun used 9,999 permutations on the first sparse and first global-null seeds. The floor fell to 0.0001, making rank 40 eligible. In the sparse rerun the ensemble detected 133 rhythmic genes and flagged 2 null genes (66.5% sensitivity, 1.5% FDP). Median runtime over the two runs was 39.14 seconds. The global-null rerun returned zero calls. The following results use the **same single sparse dataset**, seed 6301, with 50 planted rhythms in each group.

| Method | Sinusoids found | Asymmetric waves found | Rhythms with an outlier found | Low-count rhythms found |
|---|---:|---:|---:|---:|
| Harmonic | 48 | 27 | 41 | 25 |
| Ensemble, 9,999 permutations | 46 | 27 | 38 | 22 |
| Voom, all nonzero genes | 50 | 34 | 48 | 31 |
| Voom, default expression filter | 50 | 34 | 48 | 0 |

For this draw, the higher-budget ensemble matched harmonic regression on asymmetric waveforms and fell below unfiltered voom in each stratum. These comparisons depend on waveform, dispersion, biological replication, and the prespecified period. The simulated data contain independent specimens, accurate phase labels, and a single oscillation period.

## Experimental design

Each of six independent simulations has 20,000 genes and 31 specimens collected at 14 irregular times across approximately two 24-hour cycles. At three timepoints there is one specimen, at five there are two, and at six there are three. The allocation is shuffled. The counts follow gene-specific negative-binomial distributions with dispersion between 0.07 and 0.22 and specimen-specific library depths. The period is known.

Three seeds plant exactly 200 rhythms. The other three seeds generate a global null. Four equally sized strata represent different challenges. Each stratum contains 50 rhythmic genes in the sparse simulations and zero in the global null.

- **Sinusoid.** Clean gene expression follows a cosine on the log scale.
- **Asymmetric.** Expression declines linearly for 80% of the cycle and rises for 20% on the log scale.
- **Outlier.** Independently of collection phase, one random specimen per gene has a sixfold increase in expected count. This affects both the cycling and null genes in the stratum.
- **Low count.** Baseline means are drawn between 1.5 and 6 counts, compared with 20 to 250 in the other groups. Rhythmic genes follow a sinusoid.

The peak-to-mean amplitude on the log2 scale ranges from 0.9 to 1.5 for the planted waves. All four strata are tested together. The tables retain truth for genes removed by the optional voom filter. This makes sensitivity the fraction detected among all 200 planted genes.

## Reproduce

Run the following command from the source checkout.

```sh
Rscript --vanilla inst/benchmarks/genome-scale/run.R genome-scale-output
```

The script writes gene-stratum and overall summaries for each seed, elapsed wall time, and software versions. A second argument of `permutation` or `voom` runs that part separately. Seeds 6301–6303 generate the sparse experiments and 7301–7303 generate the global-null experiments. Timing includes normalization and model fitting and varies with hardware and load.

The harmonic and ensemble methods use the same log2-CPM input transformation. The ensemble combines a first-harmonic F statistic, rank-transformed harmonic evidence, and model-averaged Bayesian evidence. The voom analysis applies TMM normalization, observation weights, and variance moderation. One voom analysis includes all nonzero genes and the other uses the default low-expression filter. Each pipeline uses its reported per-gene BH-adjusted p-values at 0.05. See the [recorded results](results).
