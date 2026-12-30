# TASK-B-RECHECK-03 plan

Written on 29 December 2026 before the recheck script was run. All underlying Task B performance
values were already known, so nothing here is confirmatory. The label-convention problem (R6) and
the registration blocks (R7) had been noticed while reading committed tables, and R9 while reading
the figure data, before this plan was written. Those three items document a finding; they do not
test a blind prediction. The run uses committed artifacts only and fits no new expression model.

| ID | Question | Method | Decision rule fixed in advance |
|---|---|---|---|
| R1 | Do stored metrics follow from stored predictions? | Separate implementation: midrank Mann–Whitney AUC, step AP, trapezoidal PR, confusion counts | Any absolute difference above 1e-9 is a reconciliation failure |
| R2 | Is performance carried by a few donors, folds or repeats? | Fold, repeat and donor-mean metrics; donors misranked or misclassified in any repeat; AUC after removing the ten smallest-margin donors | Descriptive |
| R3 | Is there optimism between inner validation and outer testing? | Pooled inner log loss of the selected policy versus outer log loss, per outer fold | Mean outer minus inner gap, with sign count. A positive gap with declining outer AUC supports overfitting |
| R4 | Are selected features stable? | Nogueira stability index and mean pairwise Jaccard across 15 outer fits | Index above 0.75 excellent, 0.40–0.75 intermediate, below 0.40 poor (published benchmarks) |
| R5 | What does error-free classification of 148 donors support? | Exact two-sided 95% Clopper–Pearson limits per class | Report in place of the degenerate bootstrap interval |
| R6 | Which class do stored threshold metrics and coefficients describe? | Compare `sensitivity` with both per-class recalls in every tracked Task B row; compare coefficient signs with limma signs | Any row matching healthy recall only is a label-convention failure against the declared `adjacent_normal` positive class |
| R7 | Does registration order alias with class? | Numeric component of the donor code against class; design rank with a block indicator | Exact separation is reported as a second alias. Codes are administrative identifiers, not observed batches |
| R8 | Within each class, does registration order track scores or technical summaries? | Spearman correlation of code with native out-of-fold log odds, handling score, array median, array IQR, PC1 and PC2; Holm adjustment over all 12 tests | Exploratory. Holm P below 0.05 is a drift signal; its absence does not exclude batch effects |
| R9 | Are the ROC and PR coordinate matches in the earlier figure audit informative? | Compare coordinates from arbitrary perfectly separated scores | If identical, only the calibration panel identifies the prediction source |
