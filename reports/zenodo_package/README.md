# Zenodo package of protocol v2

Four files for one Zenodo record, prepared on 2 January 2027. **Only the owner uploads and publishes them.** Sizes, SHA-256 and MD5 are in [checksums.csv](checksums.csv).

| File | Source |
|---|---|
| `REGISTRATION.pdf` | Made from [docs/REGISTRATION.md](../../docs/REGISTRATION.md). Its text was compared with the source and is the same. It is kept here, because a new PDF would have other bytes |
| `PROTOCOL_V2.md` | [docs/PROTOCOL_V2.md](../../docs/PROTOCOL_V2.md) |
| `FREEZE.json` | [results/protocol_v2/FREEZE.json](../../results/protocol_v2/FREEZE.json) |
| `colorectal-field-cancerization_6598cbe.zip` | All 1,362 files of the freeze commit `6598cbe43852c29c05e6d10ef80f06aae2cdad7e`, packed with `git archive` (git 2.43.0). Not stored in the repository because of its size. The zip that GitHub offers has other bytes |

In the zip, `docs/REGISTRATION.md` lacks the number of the freeze commit, because a commit cannot contain its own number. The rest of that text is the same.

## Text for the Zenodo form
| Field | Text |
|---|---|
| Do you already have a DOI for this upload? | No |
| Resource type | Publication / Other (Zenodo has no type for registrations) |
| Title | Registration: How much of the near-tumor shift in colorectal mucosa can bowel position explain? A post hoc secondary analysis of public gene expression data (GSE90627, GSE66407, SRP068609, GSE319878) |
| Publication date | The day of publication |
| Creator | Person. Family name: Feyzullayev. Given names: Qurbanəli. Affiliation: Independent researcher |
| Licenses | Creative Commons Attribution 4.0 International, and MIT License |
| Keywords | colorectal cancer; field cancerization; bowel position; gene expression; secondary data; post hoc; registration |
| Language | English |
| Visibility | Public, without embargo |

Description:

> This record registers a post hoc secondary analysis of public data. It follows the questions of the OSF template "Secondary Data Preregistration".
>
> We estimate how much of the known expression shift near rectal tumors (GSE90627) remains after subtracting the difference between healthy rectum and sigmoid colon in people without cancer (GSE66407; replication in SRP068609). The near-far shift was known before this registration; apart from published results, no expression value of the healthy datasets had been viewed or analyzed. A remaining shift would not confirm field cancerization.
>
> Files:
>
> REGISTRATION.pdf: the registration text.
>
> PROTOCOL_V2.md: the full protocol. If the two differ on the analysis, the protocol counts.
>
> FREEZE.json: SHA-256 hashes of 49 files and 20 data files, written before this registration. SHA-256 of this file: d00aba52a8c54ed5f812cf8060916a64bc1b5925d82a831b994e6f5fd0c467aa.
>
> colorectal-field-cancerization_6598cbe.zip: the repository https://github.com/qurbaneliii/colorectal-field-cancerization at commit 6598cbe43852c29c05e6d10ef80f06aae2cdad7e, which added the freeze. Its manuscript files are unfinished drafts.
>
> Licenses: CC BY 4.0 for the registration text and the protocol, MIT for the software in the zip. Material from other sources in the zip keeps its own terms, for example GEO data, config/msigdb_hallmark_v7.5.1.csv (MSigDB, CC BY 4.0) and results/IKUTA-DEG-03 (values from Ikuta et al. 2024, https://doi.org/10.1186/s12943-024-02159-9, CC BY-NC-ND).
>
> The protocol, the programs and the registration text were prepared with an AI assistant (Claude, by Anthropic) under the direction of the author.

## After publication
- Zenodo gives two DOIs. The repository needs the DOI of this version, not the one for all versions.
- Zenodo lets the owner change the files for some time after publication (its help pages say 30 days in one place and 45 in another). The files of this record must not be changed. A correction becomes a new version.
- Before any data are opened, the MD5 values on Zenodo are compared with `checksums.csv`, and again at the end of Phase 4.
