#!/usr/bin/env python3
"""Fail-closed sync and coverage check for the metadata_file tables.

`main.oxoflow` declares the metadata table twice:
  * `[workflow] metadata_file` drives the engine's `{meta.antibody}` binding;
  * `[config] metadata_file` is passed to the IGV shell rules because rule
    shells cannot read `[workflow]` values.
The two paths must stay identical, the table must exist, expose an `antibody`
column/key, and satisfy the engine's pair-coverage lookup:
  * a pair is covered when its `pair_id` row exists; or
  * when the `pair_id` row is absent, when rows exist for its experiment and
    control samples (a pair with no control only needs its experiment row).
Metadata rows outside the pair_id/experiment/control domain of `[[pairs]]`
are rejected (the engine emits META-011 for them). The table is required for
every run, including `multi_antibody = false`: the engine fails planning on a
missing/empty table or missing `antibody` column/key / JSON `sample` key, but
only warns META-009/META-011 for missing/extra rows (and may drop a missing
sample from multi-antibody grouping). This helper is the fail-closed preflight
for paths, formats, and coverage. Run it before a run (and after editing
either table or using a profile):

    python3 scripts/check_metadata_sync.py [main.oxoflow]

The default workflow is `<repo>/main.oxoflow`; an explicit relative argument
is resolved against the current working directory. `metadata_file` values are
resolved relative to the workflow file's directory. Table parsing mirrors the
engine: extension dispatch is case-sensitive (`.tsv`/`.txt`/no extension =
tab, `.csv` = comma, `.json` = JSON, other extensions unsupported), and
tabular parsing ignores empty lines plus lines starting with `#`. Exit code 0 means the
paths match, the table is readable and exposes antibody, pair coverage and
extra-row checks pass, and `multi_antibody = true` has at least one non-empty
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


def parse_assigned_strings(chunk, key, where):
    found = []
    pattern = r"^[ \t]*%s[ \t]*=(.*)$" % re.escape(key)
    for line in chunk.splitlines():
        match = re.match(pattern, line)
        if match:
            found.append(parse_quoted_value(match.group(1), where))
    return found


def workflow_pairs(text):
    blocks = table_blocks(text, "pairs")
    if not blocks:
        raise SystemExit(
            "ERROR: no [[pairs]] entries found; cannot verify metadata coverage"
        )
    pairs = []
    for idx, chunk in enumerate(blocks, 1):
        where = "[[pairs]] block %d" % idx
        pair_id = parse_assigned_strings(chunk, "pair_id", where)
        if len(pair_id) != 1 or not pair_id[0]:
            raise SystemExit(
                "ERROR: %s must declare exactly one non-empty pair_id" % where
            )
        values = {}
        for key in ("experiment", "control"):
            found = parse_assigned_strings(chunk, key, where)
            if len(found) > 1:
                raise SystemExit(
                    "ERROR: %s declares %s more than once" % (where, key)
                )
            values[key] = found[0] if found else ""
        pairs.append({
            "pair_id": pair_id[0],
            "experiment": values["experiment"],
            "control": values["control"],
        })
    return pairs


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


def metadata_format(path):
    """Mirror the engine's case-sensitive extension dispatch."""
    suffix = path.suffix
    if suffix == ".json":
        return "json"
    if suffix == ".csv":
        return "csv"
    if suffix in (".tsv", ".txt", ""):
        return "tab"
    raise SystemExit(
        "ERROR: metadata_file %s has unsupported extension '%s' "
        "(engine supports .tsv, .txt, .csv, .json, or no extension)"
        % (path, suffix)
    )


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


def parse_tabular_metadata(resolved, kind):
    try:
        text = resolved.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeError) as exc:
        raise SystemExit(
            "ERROR: cannot read metadata_file %s: %s" % (resolved, exc)
        )
    # Engine parity: empty lines and lines starting exactly with `#` are
    # ignored; whitespace-only or indented `#` lines are records.
    lines = [ln for ln in text.splitlines() if ln != "" and not ln.startswith("#")]
    if not lines:
        raise SystemExit(
            "ERROR: metadata_file %s is empty (expected a header row with an 'antibody' column)"
            % resolved
        )
    delimiter = "," if kind == "csv" else "\t"
    try:
        rows = list(csv.reader(
            io.StringIO("\n".join(lines) + "\n"), delimiter=delimiter, strict=True
        ))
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
    expected_fields = len(header)
    sample_ids = []
    antibody_values = []
    for record, row in enumerate(rows[1:], start=2):
        if len(row) != expected_fields:
            raise SystemExit(
                "ERROR: metadata_file %s record %d has %d fields, expected %d"
                % (resolved, record, len(row), expected_fields)
            )
        sample = row[0].strip()
        if not sample:
            raise SystemExit(
                "ERROR: metadata_file %s record %d has an empty sample id"
                % (resolved, record)
            )
        sample_ids.append(sample)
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
    kind = metadata_format(resolved)
    if kind == "json":
        return parse_json_metadata(resolved)
    return parse_tabular_metadata(resolved, kind)


def pair_coverage(pairs, actual_ids):
    uncovered = []
    allowed = set()
    for pair in pairs:
        pid = pair["pair_id"]
        exp = pair["experiment"]
        ctl = pair["control"]
        for value in (pid, exp, ctl):
            if value:
                allowed.add(value)
        if pid in actual_ids:
            continue
        needed = [value for value in (exp, ctl) if value]
        if needed and all(value in actual_ids for value in needed):
            continue
        if needed:
            alternative = " + ".join(needed)
        else:
            alternative = "experiment/control"
        uncovered.append("%s (pair_id row or %s)" % (pid, alternative))
    extra = sorted(actual_ids - allowed)
    return uncovered, extra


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
    pairs = workflow_pairs(text)
    actual = set(table["sample_ids"])
    uncovered, extra = pair_coverage(pairs, actual)
    if uncovered or extra:
        raise SystemExit(
            "ERROR: metadata_file %s does not cover workflow pairs: "
            "uncovered [%s]; extra [%s] (each pair needs its pair_id row, or "
            "its experiment and control rows when pair_id is absent; extra "
            "rows outside pair_id/experiment/control trigger engine "
            "META-011 warnings)"
            % (resolved, "; ".join(uncovered), ", ".join(extra))
        )
    if workflow_multi_antibody(text) and not table["antibody_values"]:
        raise SystemExit(
            "ERROR: metadata_file %s has multi_antibody = true in [config] "
            "but no non-empty antibody values" % resolved
        )
    print(
        "OK: [workflow] and [config] metadata_file match (%s), expose antibody, "
        "and cover %d workflow pairs" % (wf_path, len(pairs))
    )


if __name__ == "__main__":
    main()
