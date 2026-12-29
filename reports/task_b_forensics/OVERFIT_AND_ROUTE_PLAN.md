# Plan for TASK-B-GAP-03: overfitting and preprocessing routes

Written on 29 December 2026 and committed before any value below was computed. Known beforehand: all
stored out-of-fold results, the inner-to-outer loss gaps in TASK-B-RECHECK-03, and the plate balance in
CEL-HEADER-03. Not known: any training score, any plate-held-out score, any random-panel score, and any
direct comparison of joint and training-only quantile references.

Everything uses the GSE44076 perfect-match cache, the 15 stored outer folds and seed 44076. The label is
exactly aliased with acquisition, so no result here concerns cancer biology on its own. Nothing is
selected for later use.

1. **Reproduction gate.** Refit the NEST-CAL-B-02 native policy, including its inner tuning. If any
   held-out probability differs from the stored value by more than 1e-6, stop and report the
   difference before reading the other parts.
2. **Training against held-out performance.** For the native policy and for the composition-residualized
   policy of DEV-PM-01, score the training donors with the same fitted model. Report AUC, balanced
   accuracy, log loss and Brier score for both sides, by fold. Overfitting is called *material* if the
   mean held-out AUC is more than 0.02 below the training AUC, or balanced accuracy more than 0.05
   below. A smaller positive loss gap is ordinary optimism. When both sides sit at the ceiling the
   verdict is that these data cannot show overfitting through ranking, not that none exists.
3. **Plate held out.** Train on two hybridisation plates and score the third, with tuning inside the
   training plates. This tests array-processing transfer inside one laboratory and one week.
4. **Isolated effect of joint normalisation.** Keep folds, tuned parameters, gene ranking rule and
   classifier fixed. Change only the quantile reference: training donors, all 148 Task B donors, all
   246 arrays, or no reference (within-sample ranks). Report held-out metrics and the largest change
   in any probability. This isolates the reference step. It does not reproduce RMA summarisation.
5. **Specificity of the panel.** Draw 200 random five-gene panels without replacement from all mapped
   genes, and 200 from genes outside the stress list, the composition markers and the 101 high-confidence
   genes. Fit L2 logistic regression with C = 1 in the five folds of repeat 0. Report the distribution
   of held-out AUC. High AUC for random panels means that separation is diffuse, and that a perfect
   score is weak evidence for the particular genes in the published panel.
6. **Univariate extent.** Count genes with AUC of at least 0.90, 0.95 and 0.99 in either direction over
   all 148 donors. Descriptive only.
