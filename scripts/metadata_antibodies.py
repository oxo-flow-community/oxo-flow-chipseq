#!/usr/bin/env python3
"""Enumerate the current antibody set from the workflow metadata_file.

The multi-antibody IGV rule needs the distinct non-empty values of the
engine's `antibody` metadata column without re-scanning stale result
directories. This helper accepts the formats the oxo-flow metadata_file
loader supports:

  - TSV (default or .tsv/.txt): tab-delimited, header row required; the
    first column is the sample id and a header column named `antibody`
    holds the antibody value (column position is not fixed);
  - CSV (.csv): comma-delimited, same header rule;
  - JSON (.json): list of objects; each object's `antibody` key is used.

Rows with an empty antibody value (controls/inputs) are skipped. The
output is the sorted unique antibody set, one per line. Missing files,
files without an `antibody` column/key, or tables with zero antibody rows
fail closed with a clear non-zero exit.
"""
import argparse
import csv
import json
import sys
from pathlib import Path


def fail(msg):
    print(f"[chipseq] metadata_antibodies: {msg}", file=sys.stderr)
    sys.exit(1)


def read_tsv_or_csv(path, delimiter):
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter=delimiter))
    if not rows:
        fail(f"{path} is empty (expected a header row with an 'antibody' column)")
    header = [h.strip() for h in rows[0]]
    if "antibody" not in header:
        fail(f"{path} has no 'antibody' header column (headers: {header})")
    col = header.index("antibody")
    values = []
    for lineno, row in enumerate(rows[1:], start=2):
        if not row or all(not c.strip() for c in row):
            continue
        if col >= len(row):
            continue  # empty trailing cell = control / input row
        val = row[col].strip()
        if val:
            values.append(val)
    return values


def read_json(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        fail(f"cannot parse JSON metadata_file {path}: {exc}")
    if not isinstance(data, list):
        fail(f"{path} must be a JSON list of objects")
    values = []
    found_key = False
    for row in data:
        if not isinstance(row, dict):
            fail(f"{path} contains a non-object row")
        if "antibody" in row:
            found_key = True
        val = str(row.get("antibody", "") or "").strip()
        if val:
            values.append(val)
    if not found_key:
        fail(f"{path} has no 'antibody' key in any metadata row")
    return values


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("metadata_file", help="metadata_file TSV/CSV/JSON path")
    args = ap.parse_args()
    path = Path(args.metadata_file)
    if not path.exists():
        fail(f"metadata_file does not exist: {path}")
    suffix = path.suffix.lower()
    if suffix == ".json":
        values = read_json(path)
    else:
        first = ""
        with open(path, "r", encoding="utf-8-sig") as fh:
            for line in fh:
                if line.strip():
                    first = line
                    break
        if suffix == ".csv" or (suffix not in (".tsv", ".txt", "") and "," in first and "\t" not in first):
            delimiter = ","
        elif suffix == ".tsv" or suffix == ".txt" or "\t" in first:
            delimiter = "\t"
        elif "," in first:
            delimiter = ","
        else:
            fail(f"cannot determine delimiter for {path} (expected TSV or CSV with an 'antibody' column)")
        values = read_tsv_or_csv(path, delimiter)
    uniq = sorted(set(values))
    if not uniq:
        fail(f"{path} contains no non-empty antibody values")
    sys.stdout.write("\n".join(uniq) + "\n")


if __name__ == "__main__":
    main()
