#!/usr/bin/env python3
"""Enumerate the current antibody set from the workflow metadata_file.

The multi-antibody IGV rule needs the distinct non-empty values of the
engine's `antibody` metadata column without re-scanning stale result
directories. This helper mirrors the engine's metadata loader:
  - TSV (default, `.tsv`/`.txt`): tab-delimited, header row required; the
    first column is the sample id and a header column named `antibody`
    holds the antibody value (column position is not fixed);
  - CSV (`.csv`): comma-delimited, same header rule;
  - JSON (`.json`): strict UTF-8 without BOM, list of objects, each with
    non-empty `sample` and an `antibody` key; null values anywhere, duplicate
    object keys, non-standard constants, and lone UTF-16 surrogates (escaped
    or raw) are rejected cleanly (matching the engine's strict JSON-to-TOML
    loader);
  - extension dispatch is case-sensitive (`.tsv`/`.txt`/none = tab, `.csv` =
    comma, `.json` = JSON; other extensions unsupported); TSV/CSV ignore
    empty lines and lines starting exactly with `#`;
  - every data row must carry a non-empty sample id; duplicate sample ids
    and inconsistent field counts fail closed.
Rows with an empty antibody value (controls/inputs) are skipped. The output
is the sorted unique antibody set, one per line. Missing files, unsupported
formats, unreadable/invalid-UTF-8 tables, tables without an `antibody`
column/key or with zero non-empty antibody values, and missing
`--expected-samples` ids (when supplied by a workflow-aware caller) fail
closed with a clear non-zero exit.

This helper can validate table shape and the ids it is given, but it does
not know the workflow pair domain; use `scripts/check_metadata_sync.py` as the
fail-closed preflight for pair coverage (the engine itself only warns
META-009/META-011 on missing/extra rows and may drop a missing sample from
multi-antibody grouping).
"""
import argparse
import csv
import io
import json
import sys
from pathlib import Path


def fail(msg):
    print(f"[chipseq] metadata_antibodies: {msg}", file=sys.stderr)
    sys.exit(1)


def metadata_format(path):
    suffix = path.suffix
    if suffix == ".json":
        return "json"
    if suffix == ".csv":
        return "csv"
    if suffix in (".tsv", ".txt", ""):
        return "tab"
    fail(
        f"metadata_file {path} has unsupported extension '{suffix}' "
        "(engine supports .tsv, .txt, .csv, .json, or no extension)"
    )


def check_duplicates(path, sample_ids):
    seen = set()
    dups = []
    for sample_id in sample_ids:
        if sample_id in seen and sample_id not in dups:
            dups.append(sample_id)
        seen.add(sample_id)
    if dups:
        fail(f"{path} has duplicate sample id(s): {', '.join(sorted(dups))}")


def read_tsv_or_csv(path, kind):
    try:
        text = path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeError) as exc:
        fail(f"cannot read metadata_file {path}: {exc}")
    lines = [ln for ln in text.splitlines() if ln != "" and not ln.startswith("#")]
    if not lines:
        fail(f"{path} is empty (expected a header row with an 'antibody' column)")
    delimiter = "," if kind == "csv" else "\t"
    try:
        rows = list(csv.reader(
            io.StringIO("\n".join(lines) + "\n"), delimiter=delimiter, strict=True
        ))
    except csv.Error as exc:
        fail(f"cannot parse metadata_file {path}: {exc}")
    if not rows:
        fail(f"{path} is empty (expected a header row with an 'antibody' column)")
    header = [h.strip() for h in rows[0]]
    if "antibody" not in header:
        fail(f"{path} has no 'antibody' header column (headers: {header})")
    col = header.index("antibody")
    expected_fields = len(header)
    sample_ids = []
    values = []
    for record, row in enumerate(rows[1:], start=2):
        if len(row) != expected_fields:
            fail(
                f"{path} record {record} has {len(row)} fields, expected "
                f"{expected_fields}"
            )
        sample = row[0].strip()
        if not sample:
            fail(f"{path} record {record} has an empty sample id")
        sample_ids.append(sample)
        val = row[col].strip()
        if val:
            values.append(val)
    check_duplicates(path, sample_ids)
    return sample_ids, values


def reject_json_nulls(value, where):
    if value is None:
        raise ValueError(
            "null value at %s (engine JSON->TOML conversion rejects null)" % where
        )
    if isinstance(value, dict):
        for key, child in value.items():
            reject_json_nulls(child, "%s.%s" % (where, key))
    elif isinstance(value, list):
        for item_idx, child in enumerate(value):
            reject_json_nulls(child, "%s[%d]" % (where, item_idx))


def reject_json_surrogates(value, where):
    if isinstance(value, str):
        for ch in value:
            if 0xD800 <= ord(ch) <= 0xDFFF:
                raise ValueError("lone UTF-16 surrogate at %s" % where)
    elif isinstance(value, dict):
        for key, child in value.items():
            reject_json_surrogates(key, "%s key" % where)
            reject_json_surrogates(child, "%s.%s" % (where, key))
    elif isinstance(value, list):
        for item_idx, child in enumerate(value):
            reject_json_surrogates(child, "%s[%d]" % (where, item_idx))


def reject_json_constant(name):
    raise ValueError("non-standard JSON constant %s" % name)


def reject_duplicate_json_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            safe_key = key.encode("unicode_escape").decode("ascii")
            raise ValueError("duplicate key: %s" % safe_key)
        result[key] = value
    return result


def read_json(path):
    try:
        raw = path.read_bytes()
    except OSError as exc:
        fail(f"cannot read JSON metadata_file {path}: {exc}")
    if raw.startswith(b"\xef\xbb\xbf"):
        fail(
            f"JSON metadata_file {path} starts with a UTF-8 BOM; engine "
            "rejects BOM-prefixed JSON"
        )
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        fail(f"cannot read/parse JSON metadata_file {path}: {exc}")
    try:
        data = json.loads(
            text,
            parse_constant=reject_json_constant,
            object_pairs_hook=reject_duplicate_json_keys,
        )
        reject_json_surrogates(data, "metadata")
    except ValueError as exc:
        fail(f"cannot read/parse JSON metadata_file {path}: {exc}")
    if not isinstance(data, list):
        fail(f"{path} must be a JSON list of objects")
    if not data:
        fail(f"{path} is empty (expected a list of objects with 'sample' and 'antibody' keys)")
    sample_ids = []
    values = []
    found_key = False
    for idx, row in enumerate(data, 1):
        if not isinstance(row, dict):
            fail(f"{path} row {idx} is not an object")
        try:
            reject_json_nulls(row, "row %d" % idx)
        except ValueError as exc:
            fail(f"{path}: {exc}")
        sample = row.get("sample")
        if not isinstance(sample, str) or not sample.strip():
            fail(f"{path} row {idx} has a missing or empty 'sample' key")
        sample_ids.append(sample.strip())
        if "antibody" in row:
            found_key = True
            val = str(row.get("antibody")).strip()
            if val:
                values.append(val)
    check_duplicates(path, sample_ids)
    if not found_key:
        fail(f"{path} has no 'antibody' key in any metadata row")
    return sample_ids, values


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("metadata_file", help="metadata_file TSV/CSV/JSON path")
    ap.add_argument(
        "--expected-samples",
        default="",
        help="comma-separated sample ids that must have a metadata row "
             "(optional workflow-aware fail-closed check)",
    )
    args = ap.parse_args()
    path = Path(args.metadata_file)
    if not path.exists():
        fail(f"metadata_file does not exist: {path}")
    if not path.is_file():
        fail(f"metadata_file is not a regular file: {path}")
    kind = metadata_format(path)
    if kind == "json":
        sample_ids, values = read_json(path)
    else:
        sample_ids, values = read_tsv_or_csv(path, kind)
    if args.expected_samples:
        expected = [s.strip() for s in args.expected_samples.split(",") if s.strip()]
        missing = [s for s in expected if s not in set(sample_ids)]
        if missing:
            fail(
                f"{path} is missing metadata rows for required sample(s): "
                f"{', '.join(missing)}"
            )
    uniq = sorted(set(values))
    if not uniq:
        fail(f"{path} contains no non-empty antibody values")
    sys.stdout.write("\n".join(uniq) + "\n")


if __name__ == "__main__":
    main()
