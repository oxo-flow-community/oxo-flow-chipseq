#!/usr/bin/env python3
"""Enumerate the current antibody set from the workflow metadata_file.

The multi-antibody IGV rule needs the distinct non-empty values of the
engine's `antibody` metadata column without re-scanning stale result
directories. This helper mirrors supported engine metadata behavior with
conservative fail-closed validation:
  - TSV (default, `.tsv`/`.txt`): tab-delimited, header row required; the
    first column is the sample id and a header column named `antibody`
    holds the antibody value (column position is not fixed);
  - CSV (`.csv`): comma-delimited, same header rule;
  - JSON (`.json`): strict UTF-8 without BOM, list of objects, each with
    non-empty `sample` and an `antibody` key; null values anywhere, duplicate
    object keys, non-standard constants, lone UTF-16 surrogates (escaped or
    raw), non-finite numbers, integers outside signed 64-bit range, and
    container nesting deeper than 64 levels are rejected cleanly (catching
    `RecursionError`). JSON `antibody` values must be strings, booleans
    (formatted lowercase `true`/`false` like the engine), or signed 64-bit
    integers; JSON floating-point numbers (including raw `-0`, which the
    engine treats as float `-0.0`), arrays, and objects are rejected
    conservatively (the engine accepts float antibodies and is canonical for
    their formatting). This is a conservative fail-closed subset; the engine
    is the canonical metadata validator and may accept additional edge forms;
  - antibody string values (TSV/CSV cells and JSON strings) must also match
    the engine's multi-antibody wildcard-planning safe default character set
    `^[A-Za-z0-9._/-]+$` (the engine states this set in its planning error).
    Values containing spaces, colons, quotes, trailing newlines, non-ASCII
    letters, etc. pass metadata loading but fail multi-antibody planning with
    rc!=0, so they are rejected here up front; leading/trailing whitespace is
    therefore never silently stripped into a different value. The engine
    enforces the set only when it binds metadata antibody values to the
    `antibody` wildcard while planning the multi-antibody fan-out (rule-path
    interpolation), so this check is conservative (a single-antibody run
    could accept such a label); renaming the antibody to `[A-Za-z0-9._/-]`
    characters always satisfies both. Loader asymmetry: on the JSON path the
    engine binds the exact string this helper sees (both reject unsafe
    values); the engine's TSV/CSV loader trims trailing whitespace of cells
    (spaces, tabs, CR/LF/CRLF, `\\x0b`/`\\x0c`/`\\x85`/U+2028/U+2029) while
    preserving internal newlines and rejecting `\\x1c`-`\\x1f`/NUL anywhere
    (probed on 0.38.0). This helper reads cells verbatim (LF-only row split,
    no trim), so on the TSV/CSV path it is strictly more conservative on
    trailing-whitespace values (an engine run could plan a trimmed label
    where this helper fails closed) and equal on unsafe interior bytes: no
    helper-accept/engine-reject direction remains on that path;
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
import math
import re
import sys
from pathlib import Path

MAX_JSON_DEPTH = 64
JSON_INT_MIN = -(1 << 63)
JSON_INT_MAX = (1 << 63) - 1

# The engine's multi-antibody wildcard planner interpolates each distinct
# antibody value into rule paths and validates it against its safe default
# character set. Engine 0.38.0 states the set directly in its planning error
# ("Wildcard 'antibody' has value ... outside the safe default character set
# (^[A-Za-z0-9._/-]+$)"). Values outside it pass metadata loading but fail
# planning with rc!=0, so this helper rejects them up front too. The engine
# enforces the set only when it binds metadata antibody values to the
# `antibody` wildcard while planning the multi-antibody fan-out (rule-path
# interpolation), so single-antibody runs could proceed where this helper
# refuses — a deliberate conservative-subset trade-off. Matching uses
# fullmatch (a \Z anchor): a `$`-anchored match would admit one trailing
# newline, which the engine rejects. Because no whitespace is in the set,
# leading/trailing whitespace can no longer be silently stripped into a
# different (engine-accepted) value. Empty values stay allowed (rows without
# an antibody are skipped). This is unconditional and conservative; the
# helper is documented as a conservative fail-closed subset.
ANTIBODY_SAFE_RE = re.compile(r"[A-Za-z0-9._/-]+")


def check_antibody_charset(value, where):
    """Fail closed on antibody strings the engine's wildcard planner rejects."""
    if value and not ANTIBODY_SAFE_RE.fullmatch(value):
        raise ValueError(
            "string %r is outside the engine's safe default character set "
            "^[A-Za-z0-9._/-]+$ (multi-antibody wildcard planning rejects "
            "it; use only A-Z a-z 0-9 . _ / - characters)" % (value,)
        )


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
    # Match the engine's line model: only CR, LF and CRLF terminate rows
    # (probed on 0.38.0: bare-CR and CRLF tables parse; \x1c/\x1d/\x1e/\x0b/
    # \x0c/\x85/U+2028/U+2029 inside a cell do NOT split rows). read_text()
    # already translated CRLF/CR to LF (universal newlines), so split on LF
    # only. Never use str.splitlines(): it also splits on \x1c-\x1e, \x0b,
    # \x0c, \x85 and U+2028/U+2029, which silently dropped a trailing \x1c
    # (etc.) from an antibody cell before the charset guard ran while the
    # engine rejected that value.
    lines = [ln for ln in text.split("\n") if ln != "" and not ln.startswith("#")]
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
        val = row[col]
        if val:
            try:
                check_antibody_charset(val, "record %d" % record)
            except ValueError as exc:
                fail(f"{path} antibody column {exc}")
            values.append(val)
    check_duplicates(path, sample_ids)
    return sample_ids, values


def _path_key(loc, key):
    if isinstance(key, str) and key and all(
        ch.isalnum() or ch in "_-" for ch in key
    ):
        return "%s.%s" % (loc, key)
    return "%s[%r]" % (loc, key)


def validate_json_document(value, where="metadata"):
    """Iterative conservative validation: depth, nulls, types, surrogates."""
    stack = [(value, 1, where)]
    while stack:
        item, depth, loc = stack.pop()
        if depth > MAX_JSON_DEPTH:
            raise ValueError(
                "JSON nesting exceeds helper limit %d at %s (conservative "
                "fail-closed limit; engine is canonical)"
                % (MAX_JSON_DEPTH, loc)
            )
        if item is None:
            raise ValueError(
                "null value at %s (engine JSON->TOML conversion rejects null)"
                % loc
            )
        if isinstance(item, str):
            for ch in item:
                if 0xD800 <= ord(ch) <= 0xDFFF:
                    raise ValueError("lone UTF-16 surrogate at %s" % loc)
            continue
        if isinstance(item, bool):
            continue
        if isinstance(item, int):
            if item < JSON_INT_MIN or item > JSON_INT_MAX:
                raise ValueError(
                    "JSON integer at %s is outside signed 64-bit range "
                    "(helper conservative limit; engine is canonical)" % loc
                )
            continue
        if isinstance(item, float):
            if not math.isfinite(item):
                raise ValueError(
                    "non-finite JSON number at %s (engine rejects number out "
                    "of range; helper conservative limit)" % loc
                )
            continue
        if isinstance(item, dict):
            for key, child in item.items():
                for ch in key:
                    if 0xD800 <= ord(ch) <= 0xDFFF:
                        raise ValueError(
                            "lone UTF-16 surrogate at %s key" % loc
                        )
                stack.append((child, depth + 1, _path_key(loc, key)))
            continue
        if isinstance(item, list):
            for item_idx, child in enumerate(item):
                stack.append((child, depth + 1,
                              "%s[%d]" % (loc, item_idx)))
            continue
        raise ValueError("unsupported JSON value at %s" % loc)


def json_antibody_text(value, where):
    """Convert a supported JSON antibody scalar; reject floats/containers."""
    if isinstance(value, str):
        try:
            check_antibody_charset(value, where)
        except ValueError as exc:
            raise ValueError("`antibody` at %s %s" % (where, exc))
        return value or None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        if value < JSON_INT_MIN or value > JSON_INT_MAX:
            raise ValueError(
                "`antibody` integer at %s is outside signed 64-bit range "
                "(helper conservative limit; engine is canonical)" % where
            )
        return str(value)
    if isinstance(value, float):
        raise ValueError(
            "`antibody` at %s is a JSON floating-point number; the "
            "conservative helper accepts only strings, booleans, or signed "
            "64-bit integers (use a JSON string to pin a float-like label; "
            "engine is canonical for float formatting)" % where
        )
    if isinstance(value, list):
        kind = "array"
    elif isinstance(value, dict):
        kind = "object"
    else:
        kind = type(value).__name__
    raise ValueError(
        "`antibody` at %s must be a string, boolean, or signed 64-bit "
        "integer (got JSON %s; helper rejects this type conservatively, and "
        "the engine rejects arrays/objects in multi-antibody planning)"
        % (where, kind)
    )


def parse_json_integer(token):
    # Python json decodes raw -0 as int 0, while the engine treats it
    # as float -0.0; preserve that classification so floats stay rejected.
    if token == "-0":
        return -0.0
    return int(token)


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
            parse_int=parse_json_integer,
            object_pairs_hook=reject_duplicate_json_keys,
        )
    except ValueError as exc:
        fail(f"cannot read/parse JSON metadata_file {path}: {exc}")
    except RecursionError:
        fail(
            f"cannot read/parse JSON metadata_file {path}: JSON nesting "
            f"exceeds helper limit {MAX_JSON_DEPTH} or parser recursion limit "
            "(conservative fail-closed limit; engine is canonical)"
        )
    try:
        validate_json_document(data, "metadata")
    except ValueError as exc:
        fail(f"cannot read/parse JSON metadata_file {path}: {exc}")
    except RecursionError:
        fail(
            f"cannot read/parse JSON metadata_file {path}: JSON traversal "
            f"exceeded recursion limit (helper conservative limit "
            f"{MAX_JSON_DEPTH}; engine is canonical)"
        )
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
        sample = row.get("sample")
        if not isinstance(sample, str) or not sample.strip():
            fail(f"{path} row {idx} has a missing or empty 'sample' key")
        sample_ids.append(sample.strip())
        if "antibody" in row:
            found_key = True
            try:
                val = json_antibody_text(row.get("antibody"), "row %d" % idx)
            except ValueError as exc:
                fail(f"{path} row {idx} has invalid {exc}")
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
