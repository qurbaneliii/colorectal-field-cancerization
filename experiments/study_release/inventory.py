"""Inventory an exact Git tree. A reference match is not proof of execution."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import subprocess


def git(*args):
    return subprocess.check_output(["git", *args])


def write(path, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def role(path):
    prefix = path.split("/")[0]
    if path.startswith("reports/archive/"):
        return "historical evidence"
    if path.startswith(("results/figures/", "results/tables/", "manuscript/")):
        return "publication candidate"
    return {"results": "research evidence", "models": "model artifact", "data": "data or annotation",
            "reports": "research record", "tests": "test", ".github": "CI",
            "scripts": "entry point", "src": "library", "R": "R pipeline",
            "experiments": "experiment"}.get(prefix, "project configuration or documentation")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    revision = git("rev-parse", args.revision).decode().strip()
    args.output.mkdir(parents=True, exist_ok=True)
    records = git("ls-tree", "-rz", revision).decode().rstrip("\0").split("\0")
    blobs = {p: head.split()[2] for head, p in (r.split("\t", 1) for r in records)}
    # git cat-file reads object bytes, independent of checkout filters.
    cache = {}
    with subprocess.Popen(["git", "cat-file", "--batch"], stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE) as proc:
        for sha in dict.fromkeys(blobs.values()):
            proc.stdin.write((sha + "\n").encode())
            proc.stdin.flush()
            size = int(proc.stdout.readline().split()[-1])
            cache[sha] = proc.stdout.read(size)
            proc.stdout.read(1)
        proc.stdin.close()
    hist = list(csv.DictReader(io.StringIO(cache[blobs["reports/result_artifact_manifest.csv"]].decode("utf-8-sig"))))
    producers = {r["path"]: r["producing_command"] for r in hist}
    text = {p: cache[h] for p, h in blobs.items() if p.endswith((".md", ".py", ".R", ".yaml", ".yml"))}
    rows = []
    for path, sha in blobs.items():
        data = cache[sha]
        refs = [p for p, body in text.items() if path.encode() in body and p != path]
        rows.append(dict(revision=revision, path=path, role=role(path), bytes=len(data),
                         sha256=digest(data), git_blob=sha, historical_producer=producers.get(path, "unverified"),
                         literal_consumers="|".join(refs), review="byte inventory", decision="retain"))
    write(args.output / "inventory.csv", rows)
    reconciliation = []
    for row in hist:
        path = row["path"].replace("\\", "/")
        data = cache.get(blobs.get(path))
        sha = row["sha256"]
        observed = digest(data) if data is not None else ""
        if data is None:
            status = "outside checkout"
        elif observed == sha:
            status = "exact"
        elif b"\0" not in data and sha in (digest(data.replace(b"\r\n", b"\n")),
                                              digest(data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))):
            status = "line endings"
        else:
            status = "different bytes"
        reconciliation.append(dict(path=path, historical_sha256=sha, observed_sha256=observed,
                                   status=status, producer=row["producing_command"], role=role(path)))
    write(args.output / "historical_reconciliation.csv", reconciliation)


if __name__ == "__main__":
    main()
