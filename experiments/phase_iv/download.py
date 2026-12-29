"""Download the Phase IV inputs and check them against results/phase_iv/FREEZE.json.

Usage: python experiments/phase_iv/download.py CACHE_DIR
GEO sometimes rebuilds series matrix files. A hash mismatch then means the file must be compared
with the frozen one before it is used; it is not accepted silently.
"""
import sys
import urllib.request
from pathlib import Path

from run_analysis import OUTPUT, json, sha256

GEO = "https://ftp.ncbi.nlm.nih.gov/geo"


def url(name: str) -> str:
    if name == "Homo_sapiens.gene_info.gz":
        return f"https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/{name}"
    if name == "GPL17077.txt":
        return ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17077&targ=self"
                "&form=text&view=data")
    accession = name.split("_")[0].split(".")[0]
    folder = f"{accession[:-3]}nnn/{accession}"
    if accession.startswith("GPL"):
        return f"{GEO}/platforms/{folder}/annot/{name}"
    part = "matrix" if name.endswith("series_matrix.txt.gz") else "suppl"
    return f"{GEO}/series/{folder}/{part}/{name}"


def main(cache: Path) -> None:
    cache.mkdir(parents=True, exist_ok=True)
    frozen = json.loads((OUTPUT / "FREEZE.json").read_text(encoding="utf-8"))["input_files"]
    wrong = []
    for name, digest in frozen.items():
        if not (cache / name).exists():
            urllib.request.urlretrieve(url(name), cache / name)
        if sha256(cache / name) != digest:
            wrong.append(name)
    if wrong:
        sys.exit(f"These files differ from the frozen inputs: {', '.join(wrong)}")
    print(f"All {len(frozen)} inputs match the freeze")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
