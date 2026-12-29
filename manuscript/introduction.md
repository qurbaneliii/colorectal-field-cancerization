# Introduction

Field cancerization describes molecular change that extends beyond a visible neoplasm into
tissue that looks normal. Expression differences have been reported in colorectal mucosa around tumors
[1, 2, 3], and across cancers tissue next to a tumor differs from both healthy
tissue and tumor [4]. If the signal were specific to cancer, it could show how tumors
arise and where risk persists.

The comparison is hard to make cleanly. Healthy mucosa is often taken by biopsy during colonoscopy.
Mucosa from cancer patients is often cut from a surgical specimen, after anesthesia and a period
without blood supply, and may include deeper layers of the bowel wall. If every case is surgical and
every control is a biopsy, disease and collection method are the same variable, and no
statistical adjustment can separate them. A study of 424 patients reported in a preprint that sampling method,
sampling under anesthetic and bowel site all change expression in normal colorectal mucosa [5].

Bowel position is a second problem. The proximal and distal colon express different genes
[6, 7]. A sample taken beside a tumor and one taken far from it also come from different places along
the bowel, so a gradient with distance from the tumor can partly be a gradient along the bowel.

GSE44076 is a widely available cohort with healthy, adjacent and tumor tissue [2]. We first used it
to build a classifier of healthy versus adjacent mucosa, which performed almost perfectly in
internal validation. Every healthy sample was a colonoscopy biopsy and every adjacent sample a
surgical margin. That result led to the question of this paper: how much of the reported field signal in normal
colorectal mucosa remains when collection method and bowel position are taken into account?

We address it in four steps. We quantify how far collection-related genes explain the GSE44076
result. We search public archives for comparisons that collection method cannot explain. We test
two fixed signatures in the cohorts that qualify. Finally, we examine bowel position, stress genes and
stray tumor cells as explanations for what remains.
