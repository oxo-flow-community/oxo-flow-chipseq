#!/usr/bin/env python3
"""Write a MultiQC config with library-aware sample-name cleaning.

MultiQC's static extra_fn_clean_exts cannot know the configured library ids.
For a single-library run, strip that library suffix from sample names (e.g.
`S1_REP1.Lb` -> `S1_REP1`, preserving single-library upstream presentation).
For a multi-library run, keep the `.{library}` suffix so per-library FastQC /
samtools sections show distinct libraries (`S1_REP1.Lb`, `S1_REP1.Lb2`)
instead of collapsing them to one sample name.

Usage: multiqc_config_with_library.py --base assets/multiqc_config.yml \
           --out "$SCRATCH/multiqc_config.yml" --libraries "Lb"|"Lb,Lb2"
"""
import argparse
import re
from pathlib import Path


def parse_libs(text):
    cleaned = text.strip().strip("[]").replace('"', "").replace("'", "")
    parts = [p.strip() for p in re.split(r"[,\s]+", cleaned) if p.strip()]
    seen, out = set(), []
    for p in parts:
        if p not in seen:
            seen.add(p)
            out.append(p)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--libraries", default="")
    args = ap.parse_args()
    libs = parse_libs(args.libraries)
    text = Path(args.base).read_text(encoding="utf-8")
    if len(libs) == 1:
        lib = libs[0]
        pattern = r"\." + re.escape(lib) + r"(?=[._]|$)"
        yaml_pattern = pattern.replace("'", "''")
        lines = text.splitlines(keepends=True)
        start = None
        for i, ln in enumerate(lines):
            if ln.rstrip("\n") == "extra_fn_clean_exts:":
                start = i
                break
        block = [f"  - type: regex\n", f"    pattern: '{yaml_pattern}'\n"]
        if start is None:
            lines.append("\nextra_fn_clean_exts:\n")
            lines.extend(block)
        else:
            end = len(lines)
            for j in range(start + 1, len(lines)):
                stripped = lines[j].strip()
                if stripped and not lines[j].startswith((" ", "\t")) and not stripped.startswith("#"):
                    end = j
                    break
            lines[end:end] = block
        text = "".join(lines)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
