#!/usr/bin/env python3
"""Fail-closed sync check for the duplicated metadata_file path.

`main.oxoflow` declares the multi-antibody metadata table twice:
  * `[workflow] metadata_file` drives the engine's `{meta.antibody}` binding;
  * `[config] metadata_file` is passed to the IGV shell rules because rule
    shells cannot read `[workflow]` values.
The two paths must stay identical and the table must exist. Run this before a
multi-antibody run (and after editing either table or using a profile):

    python3 scripts/check_metadata_sync.py [main.oxoflow]

Exit code 0 means both paths match and the metadata table exists and exposes
an `antibody` column/key; non-zero prints an actionable error.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def block(text, name):
    match = re.search(r"(?ms)^\[%s\]\s*\n(.*?)(?=^\[|\Z)" % re.escape(name), text)
    return match.group(1) if match else ""


def metadata_paths(text):
    out = {}
    for section in ("workflow", "config"):
        found = re.findall(
            r'(?m)^\s*metadata_file\s*=\s*"([^"]+)"\s*$', block(text, section)
        )
        if len(found) != 1:
            raise SystemExit(
                "ERROR: expected exactly one metadata_file in [%s], found %d"
                % (section, len(found))
            )
        out[section] = found[0]
    return out


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "main.oxoflow"
    if not path.is_absolute():
        path = (ROOT / path).resolve()
    text = path.read_text(encoding="utf-8")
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

    # Header check: TSV/CSV first line must contain an antibody column; JSON
    # metadata formats expose an antibody key (the IGV helper also accepts
    # CSV/JSON; the engine binding needs TSV with a header row).
    suffix = resolved.suffix.lower()
    if suffix == ".json":
        try:
            data = json.loads(resolved.read_text(encoding="utf-8"))
        except ValueError as exc:
            raise SystemExit("ERROR: cannot parse JSON metadata_file %s: %s" % (resolved, exc))
        rows = data if isinstance(data, list) else [data]
        has_ab = any(
            isinstance(r, dict) and "antibody" in r for r in rows
        )
    else:
        try:
            with resolved.open(encoding="utf-8") as fh:
                header = fh.readline().rstrip("\r\n")
        except OSError as exc:
            raise SystemExit("ERROR: cannot read metadata_file %s: %s" % (resolved, exc))
        sep = "\t" if "\t" in header else ","
        cols = [c.strip().strip('"') for c in header.split(sep)]
        has_ab = "antibody" in cols
    if not has_ab:
        raise SystemExit(
            "ERROR: metadata_file %s has no `antibody` column/key" % resolved
        )
    print(
        "OK: [workflow] and [config] metadata_file match (%s) and expose antibody"
        % wf_path
    )


if __name__ == "__main__":
    main()
