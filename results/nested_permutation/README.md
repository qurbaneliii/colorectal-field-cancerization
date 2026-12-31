# Permutation test of the full nested procedure

Status: **COMPLETE** for Tasks B and C (1,000 permutations each). Task A is NOT RUN.

| Task | Observed macro-F1 | Null mean | Highest null score | p value |
|---|---:|---:|---:|---:|
| B, healthy or adjacent | 1.000 | 0.493 | 0.628 | 0.000999 |
| C, tumor or adjacent | 0.990 | 0.496 | 0.632 | 0.000999 |

0.000999 is the smallest p value that 1,000 permutations can give.

**What it does not show:** the Task B label is also the collection method. The result shows an association with that
label. It does not validate Task B or show field cancerization.

- Protocol: [`reports/nested_permutation_protocol.md`](../../reports/nested_permutation_protocol.md), committed before the run.
- Run: [GitHub Actions 52727398250](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/52727398250)
  on commit `1ff67f8`, 30 December 2026. The files here are its artifact `nested-permutation-result`, unchanged
  (zip SHA-256 `83ef2f03435fe808ee42da362fc6ee9a26e2643e451220d12c1127a5c0017685`).
- `*_scores.csv`: one row per permutation. Row 0 is the observed labels.
