# Superseded results

The independent audit of `876f52c` found defects, so some first-stage results were regenerated in place.
The originals are not lost and were not edited.

- `REGISTER.csv` lists every changed file under `results`, `models` and `data/metadata`, with the SHA-256
  it had at `876f52c` and the reason it changed.
- `876f52c/` holds exact copies of the seven originals that later sealed runs read. The hashes in
  `TASK-B-RECHECK-03`, `TASK-B-GAP-03` and `IKUTA-DEG-03` refer to these copies.
- Every other original is available with `git show 876f52c:<path>`.

Do not cite these files as current results. Two of the sealed runs used the earlier list of 101 field
genes. The current list has 107: the same 101 and AXDND1, GUCY1B1, MTCL1, NXPE2, PALM2AKAP2 and RSRP1.

| Run | Effect of the longer list |
|---|---|
| IKUTA-DEG-03 | None. No gene of either list is in the primary Ikuta table |
| TASK-B-GAP-03 | Not rerun. One of its two random-panel pools excluded the 101 genes, so six more of its genes would now be excluded |
