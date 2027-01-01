# Text for the OSF registration

For the OSF template **Secondary Data Preregistration**. One block per question, ready to paste. **Nothing was submitted.** Only the owner can do that.

- Fields that only you can fill in start with `[OWNER: ...]`. Replace them before you submit. They are: authors, dates of access, previous work, prior
  knowledge, integrity statement, contributors, license and use of AI.
- The questions follow version 1 of the published template (van den Akker and others, 2021), read in the R package `preregr`. OSF refuses automated reading, so the live
  form was **not** checked. Titles or order may differ slightly.
- After submitting, send the link of the registration. It is stored in `results/protocol_v2/REGISTRATION.txt`; until then the programs refuse real data. An embargo is possible.

| Identifier | Value |
|---|---|
| Commit of the frozen files | `0c5b85598285c06b048ed35d8c740b1e18d6831a` |
| Commit that added the freeze | `4c77796a3d1accd6e8e5ab9192be994e541e3efc` |
| SHA-256 of `results/protocol_v2/FREEZE.json` | `7fc569527cb6b84dd99a140c46cd6dfb94f7d9c7d25ff34ed82b60f79ab59b1c` |

## General fields of OSF

### Description
```text
Post hoc secondary analysis of public data. We estimate how much of the known expression shift near rectal tumors (GSE90627) remains after subtracting the difference between healthy rectum and sigmoid colon in people without cancer (GSE66407; replication in SRP068609). The near-far shift was known before this registration; the healthy datasets had not been opened.

The full protocol is docs/PROTOCOL_V2.md in https://github.com/qurbaneliii/colorectal-field-cancerization. Commit of the frozen files: 0c5b85598285c06b048ed35d8c740b1e18d6831a. Commit that added the freeze: 4c77796a3d1accd6e8e5ab9192be994e541e3efc. SHA-256 of results/protocol_v2/FREEZE.json, which lists the hashes of 49 files and 20 data files: 7fc569527cb6b84dd99a140c46cd6dfb94f7d9c7d25ff34ed82b60f79ab59b1c. If this text and the protocol differ, the protocol counts.
```

### Contributors
```text
[OWNER: yourself and any contributors]
```

### License
```text
[OWNER: your choice]
```

### Subjects
```text
Medicine and Health Sciences; Life Sciences (bioinformatics, genomics) [OWNER: choose the closest entries in the list]
```

### Tags
```text
colorectal cancer, field cancerization, bowel position, gene expression, secondary data, post hoc
```

### Use of AI
```text
The protocol, the programs and this text were prepared with an AI assistant (Claude Code) under the direction of the owner of the repository. [OWNER: what you reviewed personally. The form has no field for this; add it to the description if you wish.]
```

## Study information

### 1. Title
*Provide the working title of your study.*
```text
How much of the near-tumor shift in colorectal mucosa can bowel position explain? A post hoc secondary analysis of public gene expression data (GSE90627, GSE66407, SRP068609, GSE319878)
```

### 2. Authors
*Name the authors of this preregistration.*
```text
[OWNER: name, ORCID iD, affiliation; further contributors, if any]
```

### 3. Research questions
*List each research question included in this study.*
```text
Overall question: How much of the transcriptomic difference attributed to field cancerization in normal-appearing colorectal mucosa can be accounted for by tissue procurement and bowel anatomy, when both are measured in people without cancer?

RQ1 (primary). In patients with rectal cancer (GSE90627), a tumor-direction score is higher in mucosa 1 cm from the tumor than in mucosa farther away. How much of this shift remains after subtracting the difference between healthy rectum and healthy sigmoid colon, measured with the same score in people without cancer?

RQ2 (secondary). Are genes that change with delay after resection, or between resection and biopsy, over-represented in the known difference between tumor-adjacent and healthy mucosa (GSE44076)?

RQ3 (secondary). In which direction do four published position genes (HOXB13, HOXD10, HOXD13, PRAC1) differ between healthy rectum and sigmoid?
```

### 4. Hypotheses
*Provide specific, testable hypotheses, the statistical framework, the direction and a rationale.*
```text
Framework: estimation with 95% confidence intervals (frequentist). All analyses are post hoc, not confirmatory, because the main cohorts were analyzed before this registration and the near-minus-far shift was known (+0.0351, standard error 0.0072, 32 patients).

H1, anatomy (primary, treated as estimation, not as a test): the difference between healthy rectum and sigmoid predicts the sign and the size of the near-minus-far shift. Estimand: residual = mean near-minus-far shift in GSE90627 minus the mean difference, rectum minus sigmoid, in GSE66407. Rationale: the near sample lies lower in the bowel than the far sample, and gene expression differs between bowel segments, so position alone could produce a shift.

H2, procurement (secondary, directional): genes that rise or fall with delay after resection, and genes that differ between resection and biopsy, change in the same direction in adjacent against healthy mucosa. Rationale: adjacent samples came from surgery and healthy samples from biopsies.

H3, residual: a gradient near the tumor remains beyond H1 and H2. This registration can estimate what remains after H1 in one cohort. It cannot show the cause. A remaining shift would NOT confirm field cancerization, because treatment before surgery, stray tumor cells, ischemia, inflammation, sampling depth and position inside the rectum were not measured.

We already expect H1 to fail in part: earlier data suggest that the score falls toward the rectum (see "Prior knowledge").
```

## Data description

### 5. Dataset
*Name and describe the datasets and the subsets you plan to use.*
```text
All data are public, de-identified gene expression data from human colorectal tissue. All are cross-sectional except SRP068609 (two visits) and GSE37175 (four times after resection).

1. GSE90627 (tumor cohort, analyzed before): 32 patients with rectal cancer, Agilent array. Used: mucosa 1 cm from the tumor (near) and at the proximal resection end, 6 to 30 cm away (far). Tumor samples are used only for a check of the score scale.

2. GSE66407 (primary healthy dataset, unopened): people with normal endoscopy, whole mucosa biopsies, Affymetrix HG-U219. Used: 43 arrays of 15 people; 14 people have both rectum and sigmoid. Arrays of patients with inflammatory bowel disease are not used.

3. SRP068609 (replication, unopened): healthy people in a crossover trial of lignan and placebo, RNA-seq of separated epithelium. 17 people with rectum (10 to 12 cm) and sigmoid (30 to 35 cm). Stroma of 14 people is described only.

4. GSE319878 (third scenario, unopened): 57 people without cancer, whole mucosa biopsies, RNA-seq of rectum and left colon.

5. For checks and secondary analyses: GSE44076 (98 patients with tumor and adjacent mucosa, healthy donors; analyzed before), TCGA COAD and READ tumor and normal samples from recount3 (41 and 9 patients; unopened), GSE37175 (15 patients, delay after resection; signature used before), GSE97689, GSE76987 and GSE315715 (analyzed before).
```

### 6. Openness of data
*Specify the extent to which the data are open, and any barriers.*
```text
All datasets are openly available without an application. GEO and SRA records state no licence. No controlled-access data are used or requested.
```

### 7. Access to data
*How can the data be accessed?*
```text
GEO: https://www.ncbi.nlm.nih.gov/geo/ with accessions GSE90627, GSE66407, GSE319878, GSE44076, GSE37175, GSE97689, GSE76987 and GSE315715. SRA study SRP068609 and TCGA through recount3: https://rna.recount.bio/

The address, size and SHA-256 hash of each of the 20 data files are in results/protocol_v2/FREEZE.json in https://github.com/qurbaneliii/colorectal-field-cancerization. The command "python experiments/protocol_v2/freeze.py download FOLDER" fetches the files and compares them with these hashes.
```

### 8. Date(s) data were accessed
*Specify the date of download or access for each author.*
```text
Files of cohorts analyzed before (GSE90627, GSE97689, GSE76987, GSE315715): downloaded by 29 December 2026 and analyzed from that day.

Files of the unopened datasets (GSE66407, SRP068609, GSE319878, TCGA from recount3): downloaded and hashed on 1 January 2027. Their expression values have not been read. The programs refuse to open them until the link of this registration is stored in the repository.

The downloads were made by the AI assistant (Claude Code) that works on the repository under my direction.

[OWNER: confirm that you have not opened the expression data of GSE66407, SRP068609, GSE319878 or the TCGA files yourself. Add the month in which you first used GSE44076.]
```

### 9. Data collection
*Link to or describe the data collection procedure.*
```text
GSE90627: surgical specimens, frozen; paper https://pmc.ncbi.nlm.nih.gov/articles/PMC5617410/. Treatment before surgery and the height of the tumor are not reported.

GSE66407: endoscopic biopsies in RNAlater; GEO record only, no paper found. Controls came to endoscopy for other complaints.

SRP068609: endoscopic biopsies with epithelium and stroma separated; papers https://pmc.ncbi.nlm.nih.gov/articles/PMC6669062/ and https://pmc.ncbi.nlm.nih.gov/articles/PMC5111881/

GSE319878: forceps biopsies at colonoscopy, frozen; paper https://pmc.ncbi.nlm.nih.gov/articles/PMC13249093/. The sample code S of the left colon may mean sigmoid (our inference).

GSE37175: surgical specimens left for increasing times; paper https://pmc.ncbi.nlm.nih.gov/articles/PMC3538764/
```

### 10. Data codebook
*Link to a codebook or other documentation.*
```text
There is no codebook. The GEO and SRA sample records describe the samples. The planned samples, with person, site, visit, treatment and distance, are listed in experiments/protocol_v2/samples.csv, the samples of the scale check in anchors.csv, and the genes in genes.csv, all in https://github.com/qurbaneliii/colorectal-field-cancerization.
```

## Variables

### 11. Manipulated variables
*Identify any manipulated variables.*
```text
Not applicable: we manipulate nothing. SRP068609 comes from a crossover trial of lignan and placebo. Both bowel sites of a visit share the same treatment and period, so we subtract the sites within a visit. Placebo visits alone are a sensitivity analysis.
```

### 12. Measured variables
*Identify outcomes, predictors and covariates, and how an index is built.*
```text
Outcome: tumor-direction score. It uses 162 genes (82 higher and 80 lower in tumor than in adjacent mucosa in GSE44076) that all platforms measure. In each sample the genes are ranked within a fixed background of 9,128 common genes. The score is the mean percentile, reversed for the falling genes. Range 0 to 1.

Predictor: sampling site. Near or far from the tumor (GSE90627); rectum, sigmoid or left colon (people without cancer).

Covariates: none in the primary analysis. We do not adjust for position genes, because published directions of these genes conflict.

Secondary outcomes: log2 expression of HOXB13, HOXD10, HOXD13 and PRAC1, set to the detection floor when below it. Floor on arrays: the 95th percentile of olfactory receptor genes in each array. Floor in RNA-seq: 10 reads.
```

### 13. Inclusion and exclusion criteria
*Which units are included or excluded, and what is the expected sample size?*
```text
Included: people with both sites of a comparison. Each person counts once. Duplicate samples of one person, visit and site are averaged; sites are subtracted within a visit; visits are averaged.

Excluded: visits with one site only; RNA-seq samples with fewer than one million counted reads; in GSE66407 all patients with bowel inflammation.

Expected sample size: GSE90627 32 patients; GSE66407 14 people; SRP068609 17 people; GSE319878 57 people. A comparison with fewer than five people gets no interval and is called inconclusive.
```

### 14. Missing data
*What is known about missing data, and how will you deal with it?*
```text
Gene values: the data tables hold no empty cells (checked by structure; no value was looked at). A common gene that is missing in one dataset is dropped from all. If a dataset measures less than 95% of the score genes, its analysis stops and is reported as not possible.

People: incomplete pairs are left out. Nothing is imputed. Expected sample sizes stay as above.

Not recorded at all: treatment before surgery and tumor height (GSE90627), height of the rectal biopsies and sex (GSE66407).
```

### 15. Outliers
*How will you define and treat outliers? Give the final expected sample size.*
```text
No sample is removed as a statistical outlier. Known irregularities are kept in the primary analysis and tested in fixed sensitivity analyses: one person in GSE66407 whose biopsy numbers are out of order, and people whose samples disagree in sex-linked genes.

Final expected sample size: 32 patients and 14 people without cancer (primary); 17 (replication); 57 (third scenario).
```

### 16. Sampling weights
*Are there sampling weights, and will you use them?*
```text
Not applicable. The datasets have no sampling weights and we use none.
```

## Knowledge of data

### 17. Previous work
*List earlier work based on the datasets, for every co-author.*
```text
This project is public at https://github.com/qurbaneliii/colorectal-field-cancerization. It analyzed GSE44076, GSE90627, GSE97689, GSE76987 and GSE315715 before this registration. Variables: the tumor-direction score, position genes, stress genes and genes of sampling depth. An earlier protocol for these cohorts was frozen in the repository on 29 December 2026. It was not registered publicly. The manuscript is not submitted.

GSE66407, SRP068609, GSE319878 and the TCGA files were not analyzed in this project.

[OWNER: list any other publication, preprint, talk or poster of yours, and of each co-author, that used these datasets, or write "none".]
```

### 18. Prior knowledge
*What prior knowledge do you have that may be relevant? Answer for every author.*
```text
THE ANALYSIS IS NOT BLIND AND IS POST HOC. Known before this registration:

1. The near-minus-far shift in GSE90627 is +0.0351 (standard error 0.0072, 32 patients). The margin below was chosen with this knowledge.

2. The score is lower in healthy left than in right colon (-0.019, 10 of 10 people, GSE76987). Near adenomas it tends to be lower in rectum than in colon (GSE315715, AUC 0.30, 95% CI 0.06 to 0.59). Both suggest that the score falls toward the rectum, so the outcome "not explained" is partly expected. It would repeat what is known and would not confirm a tumor-related gradient.

3. From 5 cm to 1 cm the score rises by 0.021 while position genes hardly move. This was seen after the fact and is described only.

4. HOXD10 and HOXD13 rise toward the tumor, HOXB13 little, PRAC1 not at all. After adjustment for these genes the shift is not resolved in GSE90627 and depends on one patient in GSE97689.

5. Stress genes (+0.036, 95% CI 0.013 to 0.060) and genes of sampling depth (+0.036, 0.007 to 0.066) also rise toward the tumor in GSE90627.

6. Procurement: the gene statistics of adjacent against healthy mucosa (GSE44076) are known. The delay signature of GSE37175 separated these groups only weakly (AUC 0.630). A published study found one gene that changes with a delay of 45 to 90 minutes.

7. SRP068609: a published table for 10 of its 17 people shows HOXD9 to HOXD12 five to six times higher in sigmoid than in rectum. We have seen no other expression value and no score of GSE66407, SRP068609 or GSE319878.

The full list is in docs/PHASE2_SEARCH.md, section "Results already known".

[OWNER: confirm this for yourself and add anything else you know about these data. Answer separately for each co-author.]
```

## Analyses

### 19. Statistical model
*Describe the statistical model for each hypothesis.*
```text
H1 (one primary analysis). Residual = mean near-minus-far shift (GSE90627) minus mean healthy difference, rectum minus sigmoid (GSE66407), with one value per person. The 95% interval contains the standard errors of both means (Welch-Satterthwaite t). Secondary: percent explained = 100 x healthy difference / shift, with Fieller's interval.

Scenarios, because the height of the tumors is unknown: far sample in the rectum (difference zero by assumption), in the sigmoid (primary), in the left colon (GSE319878). The sigmoid-based result is repeated with SRP068609, and as the plain average of both healthy datasets. No common effect is assumed, and heterogeneity is not estimated from two studies.

Comparable units: (a) a known change of 0.5 log2 in every score gene must move the score 0.80 to 1.25 times as much as in GSE90627; (b) the difference between tumor and normal mucosa on the same platform (GSE44076 for HG-U219, TCGA for RNA-seq) must be 0.67 to 1.5 times that of GSE90627. The score genes were selected on GSE44076, so that difference is first divided by 1.019, the inflation estimated by selecting the genes again in random halves of its patients. If a check fails, the healthy difference is also rescaled, and the outcome counts only if both versions agree.

H2. Mean moderated t of adjacent against healthy mucosa (GSE44076, stored), signed by the expected direction of each gene, compared with 10,000 random gene sets of similar average expression, with a correction for correlation between genes (CAMERA). Two sets: 50 genes up and 50 down with delay (GSE37175), and ten published genes that differ between resection and biopsy. Anesthesia is not analyzed, because no open data separate it from surgery.

Position genes. Paired t interval, rectum minus sigmoid, in GSE66407.

Classifier of the earlier analysis: 200 label permutations that repeat the choice among its three models.
```

### 20. Effect size
*Specify a predicted or minimum effect size of interest.*
```text
Margin for H1: 0.0175 score units. This is half of the known shift, so it asks whether more or less than half remains. It is close to the known difference between healthy left and right colon (0.019) and is 6% of the difference between tumor and normal mucosa (0.313). It was chosen with knowledge of the shift, and without knowledge of any difference between rectum and sigmoid. Margins of one third and two thirds were simulated as alternatives.
```

### 21. Power
*Present the power, or the accuracy that will be obtained.*
```text
Sample sizes are fixed by the public data. Expected half-width of the 95% interval of the primary residual: 0.017, 0.021 or 0.027 for a low, middle or high spread between people, against a shift of 0.035. At least 0.015 comes from GSE90627 alone.

Simulated outcomes of the primary analysis at the middle spread (20,000 studies each). If position explains 0, 50 or 100% of the shift, "inconclusive" is the most likely outcome (64%, 91%, 66%). If the score falls toward the rectum, "not explained" is the most likely outcome: 83% for a healthy difference of -0.010 and 98% for -0.019. At this spread "explained" needs a healthy difference of at least +0.038.
```

### 22. Inference criteria
*What criteria will you use? One- or two-tailed? Correction for multiple tests?*
```text
Two-sided 95% intervals. The outcome of H1 is the first rule that applies: (1) over-explained: the whole interval of the residual is below zero; (2) not explained: it is above 0.0175; (3) partly explained: the intervals of the residual and of the healthy difference are both above zero; (4) explained: the whole interval of the residual is below 0.0175; (5) inconclusive: everything else.

If the second healthy dataset, or the analysis from raw arrays, says the opposite (not explained against explained or over-explained), the overall outcome is inconclusive. The report leads with the estimates and intervals; the label comes second.

Secondary tests: ten, with Holm correction (three healthy differences, four position genes, two gene sets, one classifier). A test that cannot be run counts as P = 1. Everything else is described without P values.
```

### 23. Assumptions
*What will you do if assumptions are violated or a model does not converge?*
```text
The interval assumes independent people and roughly normal means. In simulations with normal and with heavy-tailed data it held the true value in 94.7 to 95.4% of studies. No other model replaces it.

Key assumption: the far samples come from the sigmoid. This is not recorded, so the other two scenarios are always reported next to it.

If units are not comparable, the rules above apply. Classifier fits that do not converge are counted and reported. Any problem that the protocol does not cover is logged as a deviation with date and reason, and the planned analysis is reported as well.
```

### 24. Sensitivity
*Describe the checks of strength, reliability or robustness.*
```text
Fixed for H1: (1) replication in SRP068609 and the average of both; (2) raw arrays of GSE66407 and GSE44076 processed by one program, because their deposited values were processed differently; (3) a healthy difference in proportion to distance, mean factor 0.56; (4) the healthy difference multiplied by 0.5 to 2; (5) only the nine patients whose far sample lies above 15 cm at any tumor height; (6) stage I patients only, which does not mean untreated; (7) placebo visits only, first visits only; (8) without people whose samples disagree in sex-linked genes; (9) without the person with biopsy numbers out of order.

If the authors of GSE90627 reply before the data are opened, one analysis is added: patients without treatment before surgery or, if only tumor heights are given, patients whose far sample lies above 15 cm; at least 10 patients are needed. A later reply is a deviation. The primary analysis does not change.

For the earlier marker-adjusted analyses: leave-one-patient-out, leave-one-marker-out, robust and bootstrap intervals, and a correction for unreliable markers.
```

### 25. Exploratory analysis
*Describe planned exploration, or how it will be separated.*
```text
Described without tests: stroma of SRP068609, the shift against distance from the tumor, HOXD8, HOXD9 and HOXD12, and how large a procurement effect would have to be to produce the known difference in GSE44076. Anything added later is labeled exploratory.
```

## Statement of integrity

### 26. Integrity statement
*The authors state that they filled out this preregistration to the best of their knowledge and that no other preregistration exists pertaining to the same hypotheses and dataset.*
```text
[OWNER: only you can make this statement. For your information: the repository holds an earlier frozen protocol (reports/phase_iv/03_ANALYSIS_PROTOCOL.md, 29 December 2026) for GSE90627 and other cohorts. It was not registered publicly, and its results are known.]
```
