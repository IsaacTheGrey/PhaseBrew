# Comparing 48-specimen schedules

Three candidate studies each allocate 48 independent specimens over approximately two lunar cycles. The first samples four daily phases on 12 calendar days. The second samples the same four daily phases on six days, with two specimens per time. The third allocates four specimens per collection on 12 days with daily collection hour tracking lunar phase.

| Schedule | Mean observed specimens | Power | Power MCSE | Mean false discovery proportion |
|---|---:|---:|---:|---:|
| 12 days, four daily phases | 42.97 | 84.65% | 0.43 percentage points | 4.17% |
| Six days, four daily phases, two replicates | 42.97 | 84.53% | 0.44 percentage points | 4.54% |
| Daily collection hour tracks lunar phase | 42.97 | 0.05% | 0.02 percentage points | 3.50% |

Each schedule was evaluated in 100 paired simulated experiments, with 10% specimen loss, 300 genes, mean baseline count 100, dispersion 0.2, daily amplitude 0.55 and lunar amplitude 0.70 on the log2 scale. Each clock has 60 planted gene effects. Some genes carry both clocks. The test family contains 600 gene-period hypotheses at BH 0.05. Simulated specimens are independent, the periods are known and stable, and loss is independent of expression. The difference between the first two schedules was small under these assumptions. The third schedule produced few discoveries even though all 100 fits completed.

Run `Rscript --vanilla inst/examples/design-planning/run.R design-planning-output` from the package root with limma and edgeR installed. The script generates the input schedules, the summary and per-period tables, and the power plot. Phase error in the per-period table is in hours for both clocks. The simulator reuses the same random stream across candidates within each iteration for a paired comparison.

[Schedule summary](summary.csv) · [Results by period](by-period.csv)
