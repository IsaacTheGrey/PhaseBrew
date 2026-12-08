# Comparison with RAIN, JTK_CYCLE and dryR

Three simulated count datasets each contained two genotypes, six collection times four hours apart, three independent specimens per genotype and time, and 220 genes. Counts followed negative binomial distributions with gene-specific abundance and dispersion and specimen-specific library depth. Each dataset had 100 flat genes and 20 genes in each of six classes. The classes had a shared sinusoid, a shared sinusoid with a genotype mean difference, a six-hour phase shift, loss of a rhythm, gain of a rhythm, or a shared asymmetric rhythm. All fitted periods were fixed at 24 hours.

## Detecting a rhythm within wild type

Each method saw the same 18 wild-type specimens and 220 genes per dataset. PhaseBrew voom used raw counts. The PhaseBrew ensemble (999 permutations), RAIN (`method = "independent"`, three replicates) and MetaCycle's JTK_CYCLE implementation used the same TMM-normalized log-CPM matrix. Each method used its own gene-level rhythm p-values and BH at 0.05 within each dataset. Across the three datasets, 300 of the 660 gene profiles were rhythmic in wild type.

| Method | True calls / 300 | False calls / 360 |
| --- | ---: | ---: |
| PhaseBrew voom | 280 | 7 |
| PhaseBrew ensemble | 257 | 8 |
| RAIN | 275 | 25 |
| JTK_CYCLE | 248 | 4 |

## Comparing rhythmicity between genotypes

Both methods received the original counts for all 36 specimens. Across the three datasets, 180 genes had different rhythms between genotypes, and 480 had unchanged rhythms. Genes with only a mean shift counted as unchanged. PhaseBrew tested the two harmonic interaction coefficients at BH 0.05 per dataset. For dryR we counted genes whose selected model encoded a rhythm in just one genotype or distinct rhythms in both, with a winning BIC weight of at least 0.9. The dryR weight measures support for a model among its candidates. The chosen threshold has no direct FDR interpretation.

| Method and decision | True calls / 180 | False calls / 480 |
| --- | ---: | ---: |
| PhaseBrew interaction, BH ≤ 0.05 | 142 | 7 |
| dryR differential model, BIC weight ≥ 0.9 | 120 | 3 |

These counts describe three runs on one balanced schedule with one cycle, independent specimens and mainly first-harmonic effects. They do not measure performance on Platynereis tissues, arbitrary waveforms, confounded collections or endogenous free-running periods. Each method's calls and tradeoffs depend on its decision threshold.

## Reproduction

Run this command from the package checkout after installing PhaseBrew and the dependencies listed at the top of the script. It writes the score for every gene and cohort, a summary and package versions to the selected directory. The checked-in files record the summary and software versions.

```sh
Rscript --vanilla inst/benchmarks/lab-methods/run.R lab-methods-output
```
