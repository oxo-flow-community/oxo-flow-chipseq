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
    is the canonical metadata validator and may accept additional edge forms.
    Known helper-looser metadata-semantics limit (out of this helper's
    scope): a control/non-IP sample carrying a non-empty antibody label that
    no IP sample shares passes this helper while the engine fails
    multi-antibody planning (missing consensus input);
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
    values); the engine's TSV/CSV loader trims leading AND trailing Unicode
    whitespace of cells (spaces, tabs, CR/LF, `\\x0b`/`\\x0c`/`\\x85`/NBSP/
    U+2028/U+2029, etc.) while keeping interior characters and rejecting
    `\\x1c`-`\\x1f`/NUL anywhere (probed on 0.38.0). This helper reads cell
    values verbatim (no trim): for cell values it rejects strictly a superset
    of what the engine's safe set rejects, so every cell value it accepts is
    also safe for the engine. It additionally refuses, conservatively,
    duplicate `antibody` headers (the engine binds the last column), single-
    antibody unusual labels and bare-CR + `#` comment tables. This is a
    conservative fail-closed preflight subset, not a complete parity proof
    for every table layout (the engine remains canonical);
  - extension dispatch is case-sensitive (`.tsv`/`.txt`/none = tab, `.csv` =
    comma, `.json` = JSON; other extensions unsupported); TSV/CSV ignore
    empty lines and `#` comment lines quote-aware (a `#` line inside a
    multi-line quoted field is data, not a comment; comments must be
    LF/CRLF-terminated — bare-CR row endings combined with `#` comments fail
    closed because the engine's comments end only at LF, and a trailing `#`
    comment without a final newline fails closed because the engine's CSV
    parser treats EOF inside a comment as a record); tabular rows split on
    CR/LF only (never on `\\x1c`-`\\x1e`/`\\x0b`/U+2028 etc.); header names
    are trimmed with Rust White_Space (excludes `\\x1c`-`\\x1f`) and must
    contain exactly one `antibody` column;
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


# Rust `str::trim()` (engine csv Trim::All on headers) trims Unicode
# White_Space, which is Python str.isspace() MINUS U+001C-U+001F: Python's
# str.strip() would also strip \x1c-\x1f from a header, so a header like
# "antibody\x1c" would look like `antibody` here while the engine keeps
# `antibody\x1c` and fails multi-antibody planning (no `antibody` column).
RUST_WHITESPACE = (
    "\u0009\u000a\u000b\u000c\u000d\u0020\u0085\u00a0"
    "\u1680\u2000\u2001\u2002\u2003\u2004\u2005\u2006"
    "\u2007\u2008\u2009\u200a\u2028\u2029\u202f\u205f"
    "\u3000"
)


def trim_header_name(text):
    """Trim header whitespace using Rust White_Space semantics (no \\x1c-\\x1f)."""
    return text.strip(RUST_WHITESPACE)


def _quote_state_after_line(line, delimiter, state):
    """Advance CSV quote state across one physical line (no LF included)."""
    i = 0
    n = len(line)
    while i < n:
        ch = line[i]
        if state == "quoted":
            if ch == '"':
                if i + 1 < n and line[i + 1] == '"':
                    i += 2
                    continue
                state = "after_quote"
                i += 1
                continue
            i += 1
            continue
        if state == "after_quote":
            state = "start" if ch == delimiter else "plain"
            i += 1
            continue
        if state == "start":
            if ch == '"':
                state = "quoted"
            elif ch != delimiter:
                state = "plain"
            i += 1
            continue
        # state == "plain"
        if ch == delimiter:
            state = "start"
        i += 1
    if state == "quoted":
        return "quoted"
    return "start"


def table_lines_without_comments(text, delimiter):
    """Filter blank lines and '#' comments quote-aware over LF-normalized text.

    Returns (kept_lines, eof_comment_without_newline). Comment lines are
    physical lines starting with '#' at a record start outside quoted fields
    (the engine's CSV comment model; comments end at LF and bare-CR comments
    are refused before this call). Quote state is tracked across lines so a
    '#' line inside a multi-line quoted field is kept as data — dropping it
    would silently change the quoted cell's value versus the engine. A
    trailing '#' comment line with no final newline is reported because the
    engine's CSV parser treats EOF inside a comment as a record and fails.
    """
    kept = []
    state = "start"
    unterminated_comment = False
    chunks = text.split("\n")
    for idx, line in enumerate(chunks):
        if state == "start" and line.startswith("#"):
            if idx == len(chunks) - 1:
                unterminated_comment = True
            continue
        if line == "" and state != "quoted":
            continue
        kept.append(line)
        state = _quote_state_after_line(line, delimiter, state)
    return kept, unterminated_comment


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
        # Decode bytes directly so CR characters are still distinguishable
        # (CRLF, bare CR and LF are normalized below explicitly).
        text = path.read_bytes().decode("utf-8-sig")
    except (OSError, UnicodeError) as exc:
        fail(f"cannot read metadata_file {path}: {exc}")
    # F5: the engine's CSV `InComment` state ends ONLY at '\n'. On a table with
    # bare-CR row endings, a '#' comment line swallows all following rows until
    # a '\n' (or EOF) — or breaks record field counts — so the engine fails
    # planning where a CR-normalizing reader would report OK. Fail closed on
    # bare-CR line endings combined with '#' comment lines.
    if re.search(r"\r(?!\n)", text) and any(
            ln.startswith("#") for ln in re.split(r"\r\n|\r|\n", text)):
        fail(
            f"{path} has '#' comment lines on a table with bare-CR line "
            "endings; the engine ends comments only at LF, which can swallow "
            "rows — use LF or CRLF line endings (or remove the comments)"
        )
    # LF-only row model (CRLF/CR normalized to LF explicitly above). Never use
    # str.splitlines(): it also splits on \x1c-\x1e, \x0b, \x0c, \x85 and
    # U+2028/U+2029, which would silently drop a trailing \x1c from a cell.
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    delimiter = "," if kind == "csv" else "\t"
    # R4-1/R4-2: strip blank lines and '#' comments quote-aware (a '#' line
    # inside a multi-line quoted field is data, not a comment; a trailing
    # '#' comment with no final newline is refused because the engine's CSV
    # parser treats EOF inside a comment as a record and fails).
    lines, unterminated_comment = table_lines_without_comments(text, delimiter)
    if unterminated_comment:
        fail(
            f"{path} ends with a '#' comment line without a final newline; "
            "the engine's CSV parser treats EOF inside a comment as a record "
            "— add a final newline or remove the trailing comment"
        )
    if not lines:
        fail(f"{path} is empty (expected a header row with an 'antibody' column)")
    try:
        rows = list(csv.reader(
            io.StringIO("\n".join(lines) + "\n"), delimiter=delimiter, strict=True
        ))
    except csv.Error as exc:
        fail(f"cannot parse metadata_file {path}: {exc}")
    if not rows:
        fail(f"{path} is empty (expected a header row with an 'antibody' column)")
    header = [trim_header_name(h) for h in rows[0]]
    if "antibody" not in header:
        fail(f"{path} has no 'antibody' header column (headers: {header})")
    # F3: the engine inserts every column into its row map keyed by the
    # trimmed header name, so the LAST 'antibody' column wins; header.index()
    # would validate only the first. Fail closed on duplicate headers.
    if header.count("antibody") > 1:
        fail(
            f"{path} has duplicate 'antibody' header columns (after trimming "
            "header whitespace); the engine binds only the last one — remove "
            "the duplicate column"
        )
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
