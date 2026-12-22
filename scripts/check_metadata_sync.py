#!/usr/bin/env python3
"""Fail-closed sync check for the duplicated metadata_file path.

`main.oxoflow` declares the multi-antibody metadata table twice:
  * `[workflow] metadata_file` drives the engine's `{meta.antibody}` binding;
  * `[config] metadata_file` is passed to the IGV shell rules because rule
    shells cannot read `[workflow]` values.
The two paths must stay identical and the table must exist. Run this before a
multi-antibody run (and after editing either table or using a profile):

    python3 scripts/check_metadata_sync.py [main.oxoflow]

The default workflow is `<repo>/main.oxoflow`; an explicit relative argument
is resolved against the current working directory. `metadata_file` values are
resolved relative to the workflow file's directory. Exit code 0 means both
paths match and the metadata table exists and exposes an `antibody`
column/key; non-zero prints an actionable error.
"""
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


def parse_quoted_value(raw, section):
    """Parse a single-line TOML string value plus optional trailing comment."""
    raw = raw.strip()
    if not raw or raw[0] not in "\"'":
        raise SystemExit(
            "ERROR: [%s] metadata_file must be a quoted TOML string, got: %s"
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
                        "ERROR: [%s] metadata_file has an invalid \\%s escape"
                        % (section, esc)
                    )
                out.append(chr(int(digits, 16)))
                i += width
            else:
                raise SystemExit(
                    "ERROR: [%s] metadata_file has an unsupported escape \\%s"
                    % (section, esc)
                )
            i += 1
        elif ch == quote:
            rest = raw[i + 1:].strip()
            if rest and not rest.startswith("#"):
                raise SystemExit(
                    "ERROR: [%s] metadata_file has trailing characters: %s"
                    % (section, rest)
                )
            return "".join(out)
        else:
            out.append(ch)
            i += 1
    raise SystemExit(
        "ERROR: [%s] metadata_file has an unterminated quoted string" % section
    )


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


def check_metadata_table(resolved):
    suffix = resolved.suffix.lower()
    if suffix == ".json":
        try:
            data = json.loads(resolved.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            raise SystemExit(
                "ERROR: cannot read/parse JSON metadata_file %s: %s" % (resolved, exc)
            )
        if not isinstance(data, list):
            raise SystemExit(
                "ERROR: JSON metadata_file %s must be a list of objects" % resolved
            )
        if not data:
            raise SystemExit(
                "ERROR: JSON metadata_file %s is empty (expected a list of objects with an `antibody` key)"
                % resolved
            )
        has_ab = False
        for idx, row in enumerate(data):
            if not isinstance(row, dict):
                raise SystemExit(
                    "ERROR: JSON metadata_file %s row %d is not an object"
                    % (resolved, idx)
                )
            if "antibody" in row:
                has_ab = True
        return has_ab
    try:
        with resolved.open(encoding="utf-8-sig") as fh:
            header = fh.readline().rstrip("\r\n")
    except OSError as exc:
        raise SystemExit("ERROR: cannot read metadata_file %s: %s" % (resolved, exc))
    sep = "\t" if "\t" in header else ","
    cols = [c.strip().strip('"') for c in header.split(sep)]
    return "antibody" in cols


def main():
    path = workflow_path(sys.argv)
    if not path.is_file():
        raise SystemExit("ERROR: workflow file does not exist: %s" % path)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise SystemExit("ERROR: cannot read workflow file %s: %s" % (path, exc))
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
    if not check_metadata_table(resolved):
        raise SystemExit(
            "ERROR: metadata_file %s has no `antibody` column/key" % resolved
        )
    print(
        "OK: [workflow] and [config] metadata_file match (%s) and expose antibody"
        % wf_path
    )


if __name__ == "__main__":
    main()
