# Limitations

**The question changed after the first result.** This study began as a classifier study. The confounding question
was posed after the near-perfect result was known, and no plan was registered. The second-stage protocol
was fixed before scoring, but by the same author who knew the earlier results.

**The primary tests cover related, not identical, questions.** Three of the four comparisons concern adenoma, polyps or
previous cancer. None compares active cancer with healthy donors.

**Groups are small.** Unpaired comparisons had 8 to 16 donors per group, and "not shown" must not be read as "absent".
Age differed between groups in GSE315715 and was not available per sample in GSE76987, GSE23194 or GSE23011. Patient numbers in GSE76987 suggest that the
two groups may have been enrolled at different times.

**Key metadata are missing.** Collection method, bowel segment and treatment are not in the public record of GSE97689.
GSE161023 does not record collection method per sample. Neoadjuvant treatment is not recorded for GSE90627.

**The position analysis is post hoc.** It uses marker genes in place of recorded anatomy and assumes a
linear relation. The deposited GSE90627 matrix is filtered: 86% of the tumor-direction genes were measured, but only
71% of the Tier 1 genes and 75% of the stress genes, both below our 80% limit. The Tier 1 result and the stress
adjustment in that cohort are therefore less certain.

**Marker sets are imperfect.** The stress and depth genes are curated lists and can also respond to biology. Bulk tissue
mixes epithelial, stromal and immune cells, and adjustment by marker genes is approximate.

**The search may have missed studies.** Screening relied on repository descriptions, and part of the ArrayExpress result was not
read.

**The tumor benchmarks have their own limits.** GSE41258 lacks one panel gene, had been analyzed before, and showed
low specificity at the fixed threshold. In GSE106582 the sex-linked genes did not fully match the recorded sex (ROC-AUC 0.948), so a few records or samples may be wrong.

The findings are cross-sectional. They do not establish causation, progression over time or clinical use.
