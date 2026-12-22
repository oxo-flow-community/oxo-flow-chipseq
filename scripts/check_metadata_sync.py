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
missing table, a missing `antibody` column/key / JSON `sample` key, or a
zero-row/empty table (no row defines the `antibody` column); this helper
rejects zero-row/empty tables fail-closed as well. The engine only warns
META-009/META-011 for missing/extra rows (and may drop a missing sample from
multi-antibody grouping). This helper is the fail-closed preflight for paths,
formats, coverage, and the effective `multi_antibody` toggle. Run it before a
run (and after editing either table or using a profile):

    python3 scripts/check_metadata_sync.py [main.oxoflow] [--profile NAME]

The default workflow is `<repo>/main.oxoflow`; an explicit relative argument
is resolved against the current working directory. `metadata_file` values are
resolved relative to the workflow file's directory. `--profile NAME` mirrors
the engine profile loader: NAME is a bare profile name resolved only at
`<workflow_dir>/profiles/NAME.toml` (preferred) or `NAME.oxoflow`; path/cwd
forms are rejected. Profile TOML is validated, and workflow `[workflow]
profile_mode` is honored (`fill` keeps workflow-declared keys and lets the
profile fill only undeclared keys; `override` applies profile values, falling
back to the workflow value when the profile omits the key). Without
`--profile`, only the workflow file is read and profile overrides are not
applied. Table parsing mirrors the engine: extension dispatch is
case-sensitive (`.tsv`/`.txt`/no extension = tab, `.csv` = comma, `.json` =
JSON, other extensions unsupported), tabular parsing ignores empty lines plus
lines starting with `#`, and JSON is strict UTF-8 without BOM, rejects null
values, and rejects duplicate keys (matching the engine's JSON-to-TOML
loader). Exit code 0 means the paths match, the table is readable and exposes
antibody, pair coverage and extra-row checks pass, and the effective
`multi_antibody = true` has at least one non-empty antibody value; non-zero
prints an actionable error.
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
        pids = parse_assigned_strings(chunk, "experiment", where)
        if len(pids) != 1:
            raise SystemExit(
                "ERROR: %s must declare exactly one experiment (engine parse "
                "requires the field)" % where
            )
        controls = parse_assigned_strings(chunk, "control", where)
        if len(controls) > 1:
            raise SystemExit(
                "ERROR: %s declares control more than once" % where
            )
        pairs.append({
            "pair_id": pair_id[0],
            "experiment": pids[0],
            "control": controls[0] if controls else "",
        })
    return pairs


def workflow_multi_antibody(text):
    matches = re.findall(
        r"(?m)^[ \t]*multi_antibody[ \t]*=\s*(.*)$", block(text, "config")
    )
    if not matches:
        return None
    if len(matches) > 1:
        raise SystemExit(
            "ERROR: [config] declares multi_antibody more than once"
        )
    raw = matches[0].strip()
    if "#" in raw:
        raw = raw.split("#", 1)[0].strip()
    if raw not in ("true", "false"):
        raise SystemExit(
            "ERROR: [config] multi_antibody must be true or false, got: %s" % raw
        )
    return raw == "true"


def workflow_profile_mode(text):
    found = parse_assigned_strings(block(text, "workflow"), "profile_mode", "[workflow]")
    if len(found) > 1:
        raise SystemExit(
            "ERROR: [workflow] declares profile_mode more than once"
        )
    if not found:
        return "fill"
    if found[0] not in ("fill", "override"):
        raise SystemExit(
            "ERROR: [workflow] profile_mode must be 'fill' or 'override', got '%s'"
            % found[0]
        )
    return found[0]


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


def parse_cli(argv):
    workflow_arg = None
    profile_arg = None
    i = 1
    while i < len(argv):
        arg = argv[i]
        if arg == "--profile":
            if i + 1 >= len(argv):
                raise SystemExit("ERROR: --profile requires a name or path")
            profile_arg = argv[i + 1]
            i += 2
        elif arg.startswith("--profile="):
            profile_arg = arg.split("=", 1)[1]
            if not profile_arg:
                raise SystemExit("ERROR: --profile requires a name or path")
            i += 1
        elif arg.startswith("-"):
            raise SystemExit("ERROR: unknown option: %s" % arg)
        else:
            if workflow_arg is not None:
                raise SystemExit("ERROR: unexpected extra argument: %s" % arg)
            workflow_arg = arg
            i += 1
    return workflow_arg, profile_arg


def workflow_path(workflow_arg):
    if workflow_arg is None:
        return (ROOT / "main.oxoflow").resolve()
    path = Path(workflow_arg).expanduser()
    if not path.is_absolute():
        path = Path.cwd() / path
    return path.resolve()


class TomlParseError(Exception):
    pass


def _toml_line_col(text, index):
    line = text.count("\n", 0, index) + 1
    last = text.rfind("\n", 0, index)
    col = index - (last + 1) + 1
    return line, col


def _toml_error(text, index, message):
    line, col = _toml_line_col(text, index)
    raise TomlParseError(
        "TOML parse error at line %d, column %d: %s" % (line, col, message)
    )


def _toml_skip_inline_ws(text, i):
    while i < len(text) and text[i] in " \t\r":
        i += 1
    return i


def _toml_skip_ws(text, i):
    while i < len(text):
        ch = text[i]
        if ch in " \t\r\n":
            i += 1
        elif ch == "#":
            nl = text.find("\n", i)
            i = len(text) if nl < 0 else nl + 1
        else:
            break
    return i


def _toml_parse_string(text, i):
    quote = text[i]
    triple = text.startswith(quote * 3, i)
    simple = {
        '"': '"', "\\": "\\", "n": "\n", "t": "\t",
        "r": "\r", "b": "\b", "f": "\f",
    }
    if triple:
        delim = quote * 3
        i += 3
        out = []
        while i < len(text):
            if text.startswith(delim, i):
                return "".join(out), i + 3
            ch = text[i]
            if quote == '"' and ch == "\\":
                if i + 1 >= len(text):
                    _toml_error(text, i, "unterminated escape")
                esc = text[i + 1]
                if esc in simple:
                    out.append(simple[esc])
                    i += 2
                    continue
                if esc in ("u", "U"):
                    width = 4 if esc == "u" else 8
                    digits = text[i + 2:i + 2 + width]
                    if len(digits) != width or any(
                        c not in "0123456789abcdefABCDEF" for c in digits
                    ):
                        _toml_error(text, i, "invalid unicode escape")
                    out.append(chr(int(digits, 16)))
                    i += 2 + width
                    continue
                if esc in ("\n", "\r", " ", "\t"):
                    i += 2
                    while i < len(text) and text[i] in " \t\r\n":
                        i += 1
                    continue
                _toml_error(text, i, "unsupported escape \\%s" % esc)
            out.append(ch)
            i += 1
        _toml_error(text, i, "unterminated multiline string")
    i += 1
    out = []
    while i < len(text):
        ch = text[i]
        if ch in "\r\n":
            _toml_error(text, i, "newline in string")
        if quote == '"' and ch == "\\":
            if i + 1 >= len(text):
                _toml_error(text, i, "unterminated escape")
            esc = text[i + 1]
            if esc in simple:
                out.append(simple[esc])
                i += 2
                continue
            if esc in ("u", "U"):
                width = 4 if esc == "u" else 8
                digits = text[i + 2:i + 2 + width]
                if len(digits) != width or any(
                    c not in "0123456789abcdefABCDEF" for c in digits
                ):
                    _toml_error(text, i, "invalid unicode escape")
                out.append(chr(int(digits, 16)))
                i += 2 + width
                continue
            _toml_error(text, i, "unsupported escape \\%s" % esc)
        if ch == quote:
            return "".join(out), i + 1
        out.append(ch)
        i += 1
    _toml_error(text, i, "unterminated string")


def _toml_parse_key(text, i):
    i = _toml_skip_inline_ws(text, i)
    parts = []
    while True:
        if i >= len(text):
            _toml_error(text, i, "expected key")
        if text[i] in "\"'":
            part, i = _toml_parse_string(text, i)
        else:
            start = i
            while i < len(text) and (text[i].isalnum() or text[i] in "_-"):
                i += 1
            if i == start:
                _toml_error(text, i, "expected key")
            part = text[start:i]
        parts.append(part)
        i = _toml_skip_inline_ws(text, i)
        if i < len(text) and text[i] == ".":
            i += 1
            i = _toml_skip_inline_ws(text, i)
            continue
        break
    return ".".join(parts), i


def _toml_parse_scalar(text, i):
    start = i
    while i < len(text) and text[i] not in " \t\r\n,]}#":
        i += 1
    token = text[start:i]
    if not token:
        _toml_error(text, start, "missing value")
    if token in ("true", "false"):
        return token == "true", i
    if re.match(r"^[+-]?(inf|nan)$", token):
        return token, i
    if re.match(r"^[+-]?(?:0x[0-9A-Fa-f_]+|0o[0-7_]+|0b[01_]+)$", token):
        return token, i
    if re.match(r"^[+-]?\d[\d_]*(?:\.\d[\d_]*)?(?:[eE][+-]?\d[\d_]*)?$", token):
        clean = token.replace("_", "")
        try:
            if any(c in clean for c in ".eE"):
                return float(clean), i
            return int(clean), i
        except ValueError:
            _toml_error(text, start, "invalid number %s" % token)
    if re.match(
        r"^\d{4}-\d{2}-\d{2}(?:[T ]\d{2}:\d{2}:\d{2}(?:\.\d+)?(?:Z|[+-]\d{2}:\d{2})?)?$",
        token,
    ) or re.match(r"^\d{2}:\d{2}:\d{2}(?:\.\d+)?$", token):
        return token, i
    _toml_error(text, start, "invalid value %s" % token)


def _toml_parse_value(text, i):
    i = _toml_skip_inline_ws(text, i)
    if i >= len(text):
        _toml_error(text, i, "missing value")
    ch = text[i]
    if ch in "\"'":
        return _toml_parse_string(text, i)
    if ch == "[":
        i += 1
        values = []
        while True:
            i = _toml_skip_ws(text, i)
            if i >= len(text):
                _toml_error(text, i, "unterminated array")
            if text[i] == "]":
                return values, i + 1
            value, i = _toml_parse_value(text, i)
            values.append(value)
            i = _toml_skip_ws(text, i)
            if i >= len(text):
                _toml_error(text, i, "unterminated array")
            if text[i] == ",":
                i += 1
                continue
            if text[i] == "]":
                return values, i + 1
            _toml_error(text, i, "expected ',' or ']' in array")
    if ch == "{":
        i += 1
        table = {}
        while True:
            i = _toml_skip_ws(text, i)
            if i >= len(text):
                _toml_error(text, i, "unterminated inline table")
            if text[i] == "}":
                return table, i + 1
            key, i = _toml_parse_key(text, i)
            i = _toml_skip_inline_ws(text, i)
            if i >= len(text) or text[i] != "=":
                _toml_error(text, i, "expected '=' after key")
            i += 1
            value, i = _toml_parse_value(text, i)
            if key in table:
                _toml_error(text, i, "duplicate key '%s'" % key)
            table[key] = value
            i = _toml_skip_ws(text, i)
            if i >= len(text):
                _toml_error(text, i, "unterminated inline table")
            if text[i] == ",":
                i += 1
                continue
            if text[i] == "}":
                return table, i + 1
            _toml_error(text, i, "expected ',' or '}' in inline table")
    return _toml_parse_scalar(text, i)


def parse_profile_toml(text):
    root = {}
    current = root
    i = 0
    while True:
        i = _toml_skip_ws(text, i)
        if i >= len(text):
            return root
        if text[i] == "[":
            start = i
            is_array = text.startswith("[[", i)
            if is_array:
                end = text.find("]]", i + 2)
                if end < 0:
                    _toml_error(text, i, "unclosed array-table header")
                name = text[i + 2:end].strip()
                i = end + 2
            else:
                end = text.find("]", i + 1)
                if end < 0:
                    _toml_error(text, i, "unclosed table header")
                name = text[i + 1:end].strip()
                i = end + 1
            if not name or not re.match(r"^[A-Za-z0-9_.-]+$", name):
                _toml_error(text, start, "invalid table name")
            if is_array:
                table = {}
                existing = root.get(name)
                if existing is None:
                    root[name] = [table]
                elif isinstance(existing, list):
                    existing.append(table)
                else:
                    _toml_error(text, start, "table '%s' conflicts with key" % name)
                current = table
            else:
                if name in root:
                    _toml_error(text, start, "duplicate table [%s]" % name)
                table = {}
                root[name] = table
                current = table
            i = _toml_skip_inline_ws(text, i)
            if i < len(text) and text[i] == "#":
                nl = text.find("\n", i)
                i = len(text) if nl < 0 else nl + 1
            elif i < len(text):
                if text[i] in "\r\n":
                    i += 1
                else:
                    _toml_error(text, i, "unexpected characters after table header")
            continue
        key_start = i
        key, i = _toml_parse_key(text, i)
        i = _toml_skip_inline_ws(text, i)
        if i >= len(text) or text[i] != "=":
            _toml_error(text, i, "expected '=' after key '%s'" % key)
        i += 1
        value, i = _toml_parse_value(text, i)
        if key in current:
            _toml_error(text, key_start, "duplicate key '%s'" % key)
        current[key] = value
        i = _toml_skip_inline_ws(text, i)
        if i < len(text) and text[i] == "#":
            nl = text.find("\n", i)
            i = len(text) if nl < 0 else nl + 1
        elif i < len(text):
            if text[i] in "\r\n":
                i += 1
            else:
                _toml_error(text, i, "unexpected characters after value")


def resolve_profile(arg, workflow_file):
    profiles_dir = workflow_file.parent / "profiles"
    available = []
    if profiles_dir.is_dir():
        available = sorted({
            path.stem for path in profiles_dir.iterdir()
            if path.is_file() and path.suffix in (".toml", ".oxoflow")
        })
    if (
        not arg
        or "/" in arg
        or "\\" in arg
        or arg in (".", "..")
        or Path(arg).is_absolute()
    ):
        avail_text = " (available profiles: %s)" % ", ".join(available) if available else ""
        raise SystemExit(
            "ERROR: profile '%s' not found in profiles/ directory%s"
            % (arg, avail_text)
        )
    if not profiles_dir.is_dir():
        raise SystemExit(
            "ERROR: profile '%s' not found in profiles/ directory "
            "(the profiles/ directory does not exist or contains no "
            ".toml/.oxoflow profile files)" % arg
        )
    for ext in (".toml", ".oxoflow"):
        candidate = profiles_dir / (arg + ext)
        if candidate.is_file():
            return candidate.resolve()
    avail_text = " (available profiles: %s)" % ", ".join(available) if available else ""
    raise SystemExit(
        "ERROR: profile '%s' not found in profiles/ directory%s"
        % (arg, avail_text)
    )


def load_profile_config(profile_path):
    try:
        text = profile_path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise SystemExit(
            "ERROR: cannot read profile %s: %s" % (profile_path, exc)
        )
    try:
        root = parse_profile_toml(text)
    except TomlParseError as exc:
        raise SystemExit(
            "ERROR: failed to parse profile %s: %s" % (profile_path, exc)
        )
    config = root.get("config", {})
    if not isinstance(config, dict):
        raise SystemExit(
            "ERROR: profile %s [config] must be a TOML table" % profile_path
        )
    return config


def effective_multi_setting(text, workflow_file, profile_arg):
    mode = workflow_profile_mode(text)
    workflow_value = workflow_multi_antibody(text)
    if profile_arg is None:
        return bool(workflow_value), "in workflow [config]"
    profile_path = resolve_profile(profile_arg, workflow_file)
    config = load_profile_config(profile_path)
    has_profile_value = "multi_antibody" in config
    profile_value = config.get("multi_antibody")
    if has_profile_value and not isinstance(profile_value, bool):
        raise SystemExit(
            "ERROR: profile %s [config] multi_antibody must be true or false"
            % profile_path
        )
    if mode == "override":
        if has_profile_value:
            return profile_value, "via --profile %s (override)" % profile_arg
        return bool(workflow_value), (
            "in workflow [config] (profile %s has no multi_antibody override)"
            % profile_arg
        )
    if workflow_value is not None:
        return workflow_value, (
            "in workflow [config] (profile_mode=fill ignores workflow-declared keys)"
        )
    if has_profile_value:
        return profile_value, "via --profile %s (fill)" % profile_arg
    return False, "default false"


def reject_json_nulls(value, where):
    if value is None:
        raise ValueError(
            "null value at %s (engine JSON->TOML conversion rejects null)" % where
        )
    if isinstance(value, dict):
        for key, child in value.items():
            reject_json_nulls(child, "%s.%s" % (where, key))
    elif isinstance(value, list):
        for idx, child in enumerate(value):
            reject_json_nulls(child, "%s[%d]" % (where, idx))


def reject_json_constant(name):
    raise ValueError("non-standard JSON constant %s" % name)


def reject_duplicate_json_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate key: %s" % key)
        result[key] = value
    return result


def load_engine_parity_json(resolved):
    try:
        raw = resolved.read_bytes()
    except OSError as exc:
        raise SystemExit(
            "ERROR: cannot read JSON metadata_file %s: %s" % (resolved, exc)
        )
    if raw.startswith(b"\xef\xbb\xbf"):
        raise SystemExit(
            "ERROR: JSON metadata_file %s starts with a UTF-8 BOM; engine "
            "rejects BOM-prefixed JSON" % resolved
        )
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SystemExit(
            "ERROR: cannot read/parse JSON metadata_file %s: %s" % (resolved, exc)
        )
    try:
        return json.loads(
            text,
            parse_constant=reject_json_constant,
            object_pairs_hook=reject_duplicate_json_keys,
        )
    except ValueError as exc:
        raise SystemExit(
            "ERROR: cannot read/parse JSON metadata_file %s: %s" % (resolved, exc)
        )


def parse_json_metadata(resolved):
    data = load_engine_parity_json(resolved)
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
        try:
            reject_json_nulls(row, "row %d" % idx)
        except ValueError as exc:
            raise SystemExit(
                "ERROR: JSON metadata_file %s row %d has a %s"
                % (resolved, idx, exc)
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
            if str(value).strip():
                antibody_values.append(str(value).strip())
    check_duplicate_ids(resolved, sample_ids)
    return {
        "sample_ids": sample_ids,
        "antibody_values": antibody_values,
        "has_antibody": has_antibody,
    }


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
    workflow_arg, profile_arg = parse_cli(sys.argv)
    path = workflow_path(workflow_arg)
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
    enabled, source = effective_multi_setting(text, path, profile_arg)
    if enabled and not table["antibody_values"]:
        raise SystemExit(
            "ERROR: metadata_file %s has no non-empty antibody values but "
            "multi_antibody is enabled %s" % (resolved, source)
        )
    print(
        "OK: [workflow] and [config] metadata_file match (%s), expose antibody, "
        "and cover %d workflow pairs" % (wf_path, len(pairs))
    )


if __name__ == "__main__":
    main()
