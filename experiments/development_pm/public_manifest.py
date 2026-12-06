"""Prepare public endpoint manifests in two distinct operations for retrospective GSE41258."""
import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
META = ROOT/"data/metadata/gse41258_samples.csv"
SNAPSHOT = ROOT/"results/phase_iii/frozen_preprocessing"


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["assay","labels"])
    parser.add_argument("output",type=Path)
    a=parser.parse_args()
    # The published specimen roster was previously exposed. Only its ID column is used.
    roster=pd.read_csv(SNAPSHOT/"external_frozen_locked_scores.csv",usecols=["sample_id"])
    columns=["geo_accession","patient_id","platform"] if a.mode=="assay" else ["geo_accession","patient_id","tissue_class"]
    meta=pd.read_csv(META,usecols=columns,dtype=str).rename(columns={
        "geo_accession":"sample_id","patient_id":"donor_id","tissue_class":"tissue"})
    frame=roster.merge(meta,on="sample_id",validate="one_to_one")
    if a.mode=="assay":
        members=pd.read_csv(ROOT/"results/ai_audit/gse41258_raw_integrity_members.csv",
                            usecols=["geo_accession","accession","member","gzip_sha256"]).rename(
                                columns={"geo_accession":"sample_id","gzip_sha256":"cel_sha256"})
        frame=frame.merge(members,on="sample_id",validate="one_to_one")
        frame["specimen_id"]=frame.sample_id
        columns=["sample_id","donor_id","specimen_id","accession","platform","member","cel_sha256"]
    else:
        frame["endpoint"]="primary_tumor_vs_normal_colon"
        columns=["sample_id","donor_id","endpoint","tissue"]
    if len(frame)!=233 or frame.donor_id.nunique()!=190:
        raise ValueError("Unexpected retrospective endpoint membership")
    frame[columns].to_csv(a.output,index=False,mode="x")


if __name__=="__main__":
    main()
