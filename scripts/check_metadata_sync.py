#!/usr/bin/env python3
"""Fail-closed sync and coverage check for the metadata_file tables.

`main.oxoflow` declares the metadata table twice:
  * `[workflow] metadata_file` drives the engine's `{meta.antibody}` binding;
  * `[config] metadata_file` is passed to the IGV shell rules because rule
    shells cannot read `[workflow]` values.
The two paths must stay identical, the table must exist, expose an `antibody`
column/key, and its sample ids must exactly cover the workflow sample domain
(`pair_ids` plus every `pair_id`/`experiment`/`control` value in `[[pairs]]`).
The table is required for every run, including `multi_antibody = false`, since
the engine validates the metadata binding at plan time (missing/extra rows
emit META-009 / META-011 warnings or fail planning). Run this before a run
(and after editing either table or using a profile):

    python3 scripts/check_metadata_sync.py [main.oxoflow]

The default workflow is `<repo>/main.oxoflow`; an explicit relative argument
is resolved against the current working directory. `metadata_file` values are
resolved relative to the workflow file's directory. Exit code 0 means the
paths match, the table is readable and exposes antibody, sample ids cover the
workflow domain, and `multi_antibody = true` has at least one non-empty
antibody value; non-zero prints an actionable error.
"""
import csv
import io
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def block(text, name):
    match = re.search(
        r"(?ms)^[ \t]*\[%s\][ \t]*(?:#[^\n]*)?\n(.*?)(?=^[ \t]*\[|\Z)"
        % re.escape(name),
        text,
    )
    return match.group(1) if match else ""


def table_blocks(text, name):
    return re.findall(
        r"(?ms)^[ \t]*\[\[%s\]\][ \t]*(?:#[^\n]*)?\n(.*?)(?=^[ \t]*\[|\Z)"
        % re.escape(name),
        text,
    )


def scan_quoted(text, start, where):
    quote = text[start]
    i = start + 1
    while i < len(text):
        if quote == '"' and text[i] == "\\":
            i += 2
            continue
        if text[i] == quote:
            return text[start:i + 1], i + 1
        i += 1
    raise SystemExit("ERROR: %s has an unterminated quoted string" % where)


def parse_quoted_value(raw, section):
    """Parse a single-line TOML string value plus optional trailing comment."""
    raw = raw.strip()
    if not raw or raw[0] not in "\"'":
        raise SystemExit(
            "ERROR: [%s] value must be a quoted TOML string, got: %s"
            % (section, raw or "<empty>")
        )
    quote = raw[0]
    out = []
    i = 1
    while i < len(raw):
        ch = raw[i]
        if quote == '"' and ch == "\\":
            i += 1
            if i >= len(raw):
                break
            esc = raw[i]
            simple = {
                '"': '"',
                "\\": "\\",
                "n": "\n",
                "t": "\t",
                "r": "\r",
                "b": "\b",
                "f": "\f",
            }
            if esc in simple:
                out.append(simple[esc])
            elif esc in ("u", "U"):
                width = 4 if esc == "u" else 8
                digits = raw[i + 1:i + 1 + width]
                if len(digits) != width or any(
                    c not in "0123456789abcdefABCDEF" for c in digits
                ):
                    raise SystemExit(
                        "ERROR: [%s] value has an invalid \\%s escape"
                        % (section, esc)
                    )
                out.append(chr(int(digits, 16)))
                i += width
            else:
                raise SystemExit(
                    "ERROR: [%s] value has an unsupported escape \\%s"
                    % (section, esc)
                )
            i += 1
        elif ch == quote:
            rest = raw[i + 1:].strip()
            if rest and not rest.startswith("#"):
                raise SystemExit(
                    "ERROR: [%s] value has trailing characters: %s"
                    % (section, rest)
                )
            return "".join(out)
        else:
            out.append(ch)
            i += 1
    raise SystemExit(
        "ERROR: [%s] value has an unterminated quoted string" % section
    )


def parse_toml_string_list(content, where):
    values = []
    i = 0
    while i < len(content):
        ch = content[i]
        if ch.isspace() or ch == ",":
            i += 1
            continue
        if ch == "#":
            nl = content.find("\n", i)
            i = len(content) if nl < 0 else nl + 1
            continue
        if ch in "\"'":
            token, i = scan_quoted(content, i, where)
            values.append(parse_quoted_value(token, where))
            continue
        raise SystemExit(
            "ERROR: %s has an invalid list entry near: %s"
            % (where, content[i:i + 30])
        )
    return values


def parse_assigned_strings(chunk, key, where):
    found = []
    pattern = r"^[ \t]*%s[ \t]*=(.*)$" % re.escape(key)
    for line in chunk.splitlines():
        match = re.match(pattern, line)
        if match:
            found.append(parse_quoted_value(match.group(1), where))
    return found


def parse_config_array(text, key):
    matched = re.search(
        r"(?ms)^[ \t]*%s[ \t]*=\s*\[([^\]]*)\]" % re.escape(key),
        block(text, "config"),
    )
    if not matched:
        raise SystemExit(
            "ERROR: [config] %s list not found; cannot verify workflow sample ids"
            % key
        )
    return parse_toml_string_list(matched.group(1), "[config] %s" % key)


def workflow_sample_domain(text):
    pair_ids = parse_config_array(text, "pair_ids")
    if not pair_ids:
        raise SystemExit(
            "ERROR: [config] pair_ids is empty; cannot verify metadata row coverage"
        )
    expected = set(pair_ids)
    blocks = table_blocks(text, "pairs")
    if not blocks:
        raise SystemExit(
            "ERROR: no [[pairs]] entries found; cannot verify metadata row coverage"
        )
    for idx, chunk in enumerate(blocks, 1):
        where = "[[pairs]] block %d" % idx
        pair_id = parse_assigned_strings(chunk, "pair_id", where)
        if len(pair_id) != 1 or not pair_id[0]:
            raise SystemExit(
                "ERROR: %s must declare exactly one non-empty pair_id" % where
            )
        expected.add(pair_id[0])
        for key in ("experiment", "control"):
            values = parse_assigned_strings(chunk, key, where)
            if len(values) > 1:
                raise SystemExit(
                    "ERROR: %s declares %s more than once" % (where, key)
                )
            for value in values:
                if value:
                    expected.add(value)
    return sorted(expected)


def workflow_multi_antibody(text):
    matched = re.search(
        r"(?m)^[ \t]*multi_antibody[ \t]*=\s*(true|false)\b",
        block(text, "config"),
    )
    return bool(matched and matched.group(1) == "true")


def metadata_paths(text):
    out = {}
    for section in ("workflow", "config"):
        found = []
        for line in block(text, section).splitlines():
            match = re.match(r"^[ \t]*metadata_file[ \t]*=(.*)$", line)
            if match:
                value = parse_quoted_value(match.group(1), section)
                if not value:
                    raise SystemExit(
                        "ERROR: [%s] metadata_file must not be empty" % section
                    )
                found.append(value)
        if len(found) != 1:
            raise SystemExit(
                "ERROR: expected exactly one metadata_file in [%s], found %d"
                % (section, len(found))
            )
        out[section] = found[0]
    return out


def workflow_path(argv):
    if len(argv) <= 1:
        return (ROOT / "main.oxoflow").resolve()
    path = Path(argv[1]).expanduser()
    if not path.is_absolute():
        path = Path.cwd() / path
    return path.resolve()


def check_duplicate_ids(resolved, sample_ids):
    seen = set()
    dups = []
    for sample_id in sample_ids:
        if sample_id in seen and sample_id not in dups:
            dups.append(sample_id)
        seen.add(sample_id)
    if dups:
        raise SystemExit(
            "ERROR: metadata_file %s has duplicate sample id(s): %s"
            % (resolved, ", ".join(sorted(dups)))
        )


def parse_json_metadata(resolved):
    try:
        data = json.loads(resolved.read_text(encoding="utf-8-sig"))
    except (OSError, UnicodeError, ValueError) as exc:
        raise SystemExit(
            "ERROR: cannot read/parse JSON metadata_file %s: %s" % (resolved, exc)
        )
    if not isinstance(data, list):
        raise SystemExit(
            "ERROR: JSON metadata_file %s must be a list of objects" % resolved
        )
    if not data:
        raise SystemExit(
            "ERROR: JSON metadata_file %s is empty (expected a list of objects with `sample` and `antibody` keys)"
            % resolved
        )
    sample_ids = []
    antibody_values = []
    has_antibody = False
    for idx, row in enumerate(data, 1):
        if not isinstance(row, dict):
            raise SystemExit(
                "ERROR: JSON metadata_file %s row %d is not an object"
                % (resolved, idx)
            )
        sample = row.get("sample")
        if not isinstance(sample, str) or not sample.strip():
            raise SystemExit(
                "ERROR: JSON metadata_file %s row %d has a missing or empty `sample` key"
                % (resolved, idx)
            )
        sample_ids.append(sample.strip())
        if "antibody" in row:
            has_antibody = True
            value = row.get("antibody")
            if value is not None and str(value).strip():
                antibody_values.append(str(value).strip())
    check_duplicate_ids(resolved, sample_ids)
    return {
        "sample_ids": sample_ids,
        "antibody_values": antibody_values,
        "has_antibody": has_antibody,
    }


def parse_tabular_metadata(resolved):
    try:
        text = resolved.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeError) as exc:
        raise SystemExit(
            "ERROR: cannot read metadata_file %s: %s" % (resolved, exc)
        )
    first = ""
    for line in io.StringIO(text):
        if line.strip():
            first = line
            break
    if not first:
        raise SystemExit(
            "ERROR: metadata_file %s is empty (expected a header row with an 'antibody' column)"
            % resolved
        )
    # Delimiter selection mirrors scripts/metadata_antibodies.py (suffix first).
    suffix = resolved.suffix.lower()
    if suffix == ".csv" or (
        suffix not in (".tsv", ".txt", "") and "," in first and "\t" not in first
    ):
        delimiter = ","
    elif suffix == ".tsv" or suffix == ".txt" or "\t" in first:
        delimiter = "\t"
    elif "," in first:
        delimiter = ","
    else:
        raise SystemExit(
            "ERROR: cannot determine delimiter for %s (expected TSV or CSV with an 'antibody' column)"
            % resolved
        )
    try:
        rows = list(csv.reader(io.StringIO(text), delimiter=delimiter))
    except csv.Error as exc:
        raise SystemExit(
            "ERROR: cannot parse metadata_file %s: %s" % (resolved, exc)
        )
    if not rows:
        raise SystemExit(
            "ERROR: metadata_file %s is empty (expected a header row with an 'antibody' column)"
            % resolved
        )
    header = [h.strip() for h in rows[0]]
    if "antibody" not in header:
        raise SystemExit(
            "ERROR: metadata_file %s has no `antibody` column/key (headers: %s)"
            % (resolved, header)
        )
    antibody_col = header.index("antibody")
    sample_ids = []
    antibody_values = []
    for lineno, row in enumerate(rows[1:], start=2):
        if not row or all(not cell.strip() for cell in row):
            continue
        sample = row[0].strip() if row else ""
        if not sample:
            raise SystemExit(
                "ERROR: metadata_file %s row %d has an empty sample id"
                % (resolved, lineno)
            )
        sample_ids.append(sample)
        if antibody_col < len(row):
            value = row[antibody_col].strip()
            if value:
                antibody_values.append(value)
    check_duplicate_ids(resolved, sample_ids)
    return {
        "sample_ids": sample_ids,
        "antibody_values": antibody_values,
        "has_antibody": True,
    }


def check_metadata_table(resolved):
    if resolved.suffix.lower() == ".json":
        return parse_json_metadata(resolved)
    return parse_tabular_metadata(resolved)


def main():
    path = workflow_path(sys.argv)
    if not path.is_file():
        raise SystemExit("ERROR: workflow file does not exist: %s" % path)
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise SystemExit(
            "ERROR: cannot read workflow file %s: %s" % (path, exc)
        )
    paths = metadata_paths(text)
    wf_path = paths["workflow"]
    if paths["config"] != wf_path:
        raise SystemExit(
            "ERROR: [workflow] metadata_file (%s) and [config] metadata_file (%s) "
            "differ; update both tables to the same path"
            % (wf_path, paths["config"])
        )
    resolved = Path(wf_path)
    if not resolved.is_absolute():
        resolved = (path.parent / resolved).resolve()
    if not resolved.is_file():
        raise SystemExit("ERROR: metadata_file does not exist: %s" % resolved)
    table = check_metadata_table(resolved)
    if not table["has_antibody"]:
        raise SystemExit(
            "ERROR: metadata_file %s has no `antibody` column/key "
            "(no JSON row defines an `antibody` key)" % resolved
        )
    expected = workflow_sample_domain(text)
    actual = set(table["sample_ids"])
    missing = sorted(set(expected) - actual)
    extra = sorted(actual - set(expected))
    if missing or extra:
        raise SystemExit(
            "ERROR: metadata_file %s rows do not match workflow sample ids: "
            "missing [%s]; extra [%s] (rows must cover pair_ids and every "
            "[[pairs]] pair_id/experiment/control value exactly; missing/extra "
            "rows cause engine META-009/META-011 warnings)"
            % (resolved, ", ".join(missing), ", ".join(extra))
        )
    if workflow_multi_antibody(text) and not table["antibody_values"]:
        raise SystemExit(
            "ERROR: metadata_file %s has multi_antibody = true in [config] "
            "but no non-empty antibody values" % resolved
        )
    print(
        "OK: [workflow] and [config] metadata_file match (%s), expose antibody, "
        "and cover %d workflow sample ids" % (wf_path, len(expected))
    )


if __name__ == "__main__":
    main()
