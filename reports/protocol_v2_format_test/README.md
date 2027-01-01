# Format test of protocol v2 (1 January 2027)

Before the freeze we had to know that the programs can read the real file formats. A script made temporary copies of the data files and wrote random numbers in
place of the expression values. The programs then ran on these copies. The scripts are kept here exactly as they ran. **Do not run them again.**

| File | What it is | SHA-256 |
|---|---|---|
| `mknoise.py` | Makes the copies | `d86d8ed47b0dd367387f90504dda42cf6fd564638cb0dbacf91eea5dca1b2704` |
| `mknoise2.py` | The same with larger random counts; used for SRP068609 only | `4d8bcf8d7f19d841fb1257937a9bfde9f2ddb0c5b5652cdb3333a37ad90a8e58` |
| `noise_run.py`, `noise_run2.py` | Run the programs on the copies | `2531d4851388275f1cda80787c4301fe80989acf5e22da2d221eae2032d278fe`, `474174ef07be2c229b8ad5eaa245f46626ba4a5a51baf10b44e07745958a87ea` |
| `output.txt` | Everything that `mknoise.py` and `mknoise2.py` printed | |

## What the script did with the real files
| Files | Replaced by random numbers | Copied unchanged |
|---|---|---|
| Tables: GSE66407, SRP068609, GSE319878, TCGA COAD and READ (also GSE44076, GSE90627, GSE97689 and GSE37175, which were analyzed before) | Every value | Sample records, column names, row names |
| Raw arrays: the 43 planned arrays of GSE66407 | The intensities | **Everything else in the file**: the header and the other measurements of each array cell |

**The first comment in `mknoise.py` ("never prints or stores a value") is wrong for the raw arrays.** Files of this format also hold the standard deviation and the number of
pixels of every cell, after the intensities. The script left them in the temporary copies. These are real measurements, although not expression values. That the format holds them is
known from the reader in Bioconductor (`affyio`); the files of GSE66407 were not opened again to look.

## What remained
- **Copies:** made from 21:19 UTC, deleted at 21:52 UTC on 1 January 2027, after the freeze at 21:44. None is left.
- **Use of the remaining measurements:** none. The programs read only the intensities (`intensities()` in `experiments/protocol_v2/arrays.py`), and these were random.
- **Printed:** file names, the first two sample names, the first row name, the number of rows and columns, and the count of cells that are not numbers (none in all nine tables). This count is
  the basis of "no empty cells" in the registration. It does not cover GSE76987 and GSE315715.
- **Array headers:** in a separate step, the array type, the number of rows and columns and the program name were read from the headers of all raw arrays of GSE66407.
- **Not calculated from real values:** ranks, means, other summaries, scores. The random numbers depend on fixed seeds and file names only.

## Did anyone see a real value?
No output of the recorded session shows one. On 1 January 2027 we searched its 14 records (the session and its page readers, from 29 December 2026, 13:35 UTC) for a gene of these files next to
a number. There was none. The search goes by pattern and covers this session only.

Published results were read: a table of the 20 strongest genes between sigmoid and rectum for 10 of the 17 people of SRP068609 (Knight 2016, Table 3). None of them is a gene of the score.
