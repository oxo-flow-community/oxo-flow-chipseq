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
forms are rejected. This helper is a conservative, fail-closed preflight;
the engine is the canonical validator for workflow/profile TOML and metadata
JSON. Profiles and workflows are parsed with a TOML 1.0 parser (stdlib
`tomllib` on Python >= 3.11, or the vendored CPython 3.12 `tomllib` package
in `scripts/_tomllib` on older Python): a leading UTF-8 BOM, quoted keys,
and dotted keys are accepted; duplicate keys, invalid TOML, integers outside
signed 64-bit range, non-finite floats (including `1e400` overflow), and
container nesting deeper than 64 levels are rejected cleanly (including
`RecursionError`). Because `tomllib` implements TOML 1.0, the helper is
deliberately stricter than the engine and rejects engine-valid TOML
1.1/permissive forms such as inline-table trailing commas or newlines,
`\\e`/`\\x` escapes, optional seconds, leap seconds, and year `0000`; use the
engine for canonical validation and acceptance. Workflow `[workflow]
profile_mode` is honored (`fill` keeps workflow-declared keys and lets the
profile fill only undeclared keys; `override` applies profile values,
falling back to the workflow value when the profile omits the key). Without
`--profile`, only the workflow file is read and profile overrides are not
applied. Extension dispatch is case-sensitive (`.tsv`/`.txt`/no extension =
tab, `.csv` = comma, `.json` = JSON, other extensions unsupported), tabular
parsing ignores empty lines plus `#` comment lines quote-aware (a `#` line
inside a multi-line quoted field is data, not a comment; comments must be
LF/CRLF-terminated — a table combining bare-CR line endings with `#` comments
is rejected because the engine's CSV comments end only at LF and would
otherwise swallow rows, and a trailing `#` comment without a final newline is
rejected because the engine's CSV parser treats EOF inside a comment as a
record and fails parsing); tabular rows are split on CR/LF (`\\r` and `\\r\\n` normalized
to `\\n`, the engine's CSV record terminators) — Python `splitlines()`'s extra
separators (`\\x1c`–`\\x1e`, `\\x0b`, `\\x0c`, `\\x85`, U+2028/U+2029) are ordinary
cell characters, never row breaks — and header names are trimmed with Rust
`White_Space` (like the engine's `Trim::All`, which excludes `\\x1c`–`\\x1f`)
and must contain exactly one `antibody` column (duplicates are rejected
because the engine binds the last column). JSON is strict
UTF-8 without BOM. JSON parsing rejects null values, duplicate keys,
non-standard constants, lone UTF-16 surrogates, non-finite numbers, integers
outside signed 64-bit range, and nesting deeper than 64 levels (catching
`RecursionError` cleanly); JSON `antibody` values must be strings, booleans
(formatted lowercase `true`/`false` like the engine), or signed 64-bit
integers; JSON floating-point numbers (including raw `-0`, which the
engine treats as float `-0.0`), arrays, and objects are rejected
conservatively (the engine accepts float antibodies and is canonical for
their formatting). Tabular `antibody` cells and JSON `antibody` strings must
additionally match the engine's multi-antibody wildcard-planning safe default
character set `^[A-Za-z0-9._/-]+$` (the engine states this set in its
planning error): values with spaces, colons, quotes, non-ASCII letters, etc.
pass metadata loading but fail multi-antibody planning, so they are rejected
here instead of reporting a sync-OK run the engine would refuse;
leading/trailing whitespace is never silently stripped into a different
value. These
conservative limits can reject some engine-accepted edge forms; the engine
remains canonical. Known helper-looser metadata-semantics limit (out of this
preflight's scope): a control/non-IP sample carrying a non-empty `antibody`
label that no IP sample shares passes this helper while the engine fails
multi-antibody planning (missing consensus input). Exit code 0 means the
paths match, the table is readable
and exposes antibody, pair coverage and extra-row checks pass, and the
effective `multi_antibody = true` has at least one non-empty antibody value;
non-zero prints an actionable error.
"""
import csv
import io
import json
import math
import re
import sys
from pathlib import Path

# The engine's multi-antibody wildcard planner interpolates each distinct
# antibody value into rule paths and validates it against its safe default
# character set. Engine 0.38.0 states the set directly in its planning error
# ("Wildcard 'antibody' has value ... outside the safe default character set
# (^[A-Za-z0-9._/-]+$)"). Values outside it pass metadata loading but fail
# planning with rc!=0, so this helper rejects them up front instead of
# reporting a sync-OK run that the engine would refuse. The engine enforces
# the set only when it binds metadata antibody values to the `antibody`
# wildcard while planning the multi-antibody fan-out (rule-path
# interpolation); metadata loading itself accepts any string, so a
# single-antibody run could proceed where this helper refuses — a deliberate
# conservative-subset trade-off. Matching uses fullmatch (a \Z anchor): a
# `$`-anchored match would admit one trailing newline, which the engine
# rejects. Because no whitespace is in the set, leading/trailing whitespace
# can no longer be silently stripped into a different (engine-accepted)
# value. Empty values stay allowed (rows without an antibody are skipped).
# Loader asymmetry (probed on 0.38.0, cross-checked with csv `Trim::All`):
# on the JSON path the engine binds the exact string this helper sees. On the
# TSV/CSV path the engine trims leading AND trailing Unicode whitespace from
# cells (spaces, tabs, CR/LF, \x0b \x0c \x85 U+00A0 U+2028 U+2029, NBSP etc.)
# while keeping interior characters and rejecting \x1c-\x1f/NUL anywhere.
# This helper reads cell values verbatim (no trim) and never rewrites them:
# for cell values it rejects strictly a superset of what the engine's safe
# set rejects (every value the helper accepts is already `[A-Za-z0-9._/-]`,
# which has no leading/trailing whitespace for trimming to alter). Additional
# conservative refusals beyond the safe set: duplicate `antibody` headers
# (engine: last column wins), bare-CR + `#` comment tables, and single-
# antibody runs with unusual labels. Like the float-antibody rejection, this
# is unconditional and conservative; this helper is a conservative fail-
# closed preflight, not a complete proof of parity with the engine's loader
# for every table layout (the engine remains canonical).
ANTIBODY_SAFE_RE = re.compile(r"[A-Za-z0-9._/-]+")


# Rust str::trim() White_Space (engine csv Trim::All on headers): Python
# str.isspace() MINUS U+001C-U+001F. str.strip() would also strip \x1c-\x1f
# from a header so 'antibody\x1c' would look like `antibody` here while
# the engine keeps it and fails multi-antibody planning.
RUST_WHITESPACE = (
    "\u0009\u000a\u000b\u000c\u000d\u0020\u0085\u00a0"
    "\u1680\u2000\u2001\u2002\u2003\u2004\u2005\u2006"
    "\u2007\u2008\u2009\u200a\u2028\u2029\u202f\u205f"
    "\u3000"
)


def trim_header_name(text):
    """Trim header whitespace with Rust White_Space semantics (not \x1c-\x1f)."""
    return text.strip(RUST_WHITESPACE)


def check_antibody_charset(value, where):
    """Fail closed on antibody strings the engine's wildcard planner rejects."""
    if value and not ANTIBODY_SAFE_RE.fullmatch(value):
        raise ValueError(
            "string %r is outside the engine's safe default character set "
            "^[A-Za-z0-9._/-]+$ (multi-antibody wildcard planning rejects "
            "it; use only A-Z a-z 0-9 . _ / - characters)" % (value,)
        )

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


if sys.version_info >= (3, 11):
    import tomllib as _tomllib
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import _tomllib as _tomllib

ROOT = Path(__file__).resolve().parent.parent

TOML_INT_MIN = -(1 << 63)
TOML_INT_MAX = (1 << 63) - 1
MAX_TOML_DEPTH = 64
MAX_JSON_DEPTH = 64
JSON_INT_MIN = TOML_INT_MIN
JSON_INT_MAX = TOML_INT_MAX


def _path_key(loc, key):
    if isinstance(key, str) and key and all(
        ch.isalnum() or ch in "_-" for ch in key
    ):
        return "%s.%s" % (loc, key)
    return "%s[%r]" % (loc, key)


def validate_toml_document(data, label):
    """Enforce conservative fail-closed limits below the engine's bounds."""
    stack = [(data, 0, "$")]
    while stack:
        value, depth, where = stack.pop()
        if isinstance(value, bool):
            continue
        if isinstance(value, int):
            if value < TOML_INT_MIN or value > TOML_INT_MAX:
                raise SystemExit(
                    "ERROR: failed to parse %s: TOML integer at %s is outside "
                    "signed 64-bit range (helper conservative limit; engine is "
                    "canonical)" % (label, where)
                )
            continue
        if isinstance(value, float):
            if not math.isfinite(value):
                raise SystemExit(
                    "ERROR: failed to parse %s: non-finite TOML float at %s "
                    "(overflow, inf, or nan rejected by helper; engine is "
                    "canonical)" % (label, where)
                )
            continue
        if isinstance(value, dict):
            if depth > MAX_TOML_DEPTH:
                raise SystemExit(
                    "ERROR: failed to parse %s: TOML nesting exceeds helper "
                    "limit %d at %s (conservative TOML 1.0 subset; engine is "
                    "canonical)" % (label, MAX_TOML_DEPTH, where)
                )
            for key, child in value.items():
                stack.append((child, depth + 1, _path_key(where, key)))
            continue
        if isinstance(value, list):
            if depth > MAX_TOML_DEPTH:
                raise SystemExit(
                    "ERROR: failed to parse %s: TOML nesting exceeds helper "
                    "limit %d at %s (conservative TOML 1.0 subset; engine is "
                    "canonical)" % (label, MAX_TOML_DEPTH, where)
                )
            for idx, child in enumerate(value):
                stack.append((child, depth + 1, "%s[%d]" % (where, idx)))
            continue
        # Strings, dates, times and datetimes are accepted as parsed.


def load_toml_file(path, label):
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise SystemExit("ERROR: cannot read %s %s: %s" % (label, path, exc))
    if raw.startswith(b"\xef\xbb\xbf"):
        raw = raw[3:]
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SystemExit("ERROR: cannot read %s %s: %s" % (label, path, exc))
    try:
        data = _tomllib.loads(text)
    except _tomllib.TOMLDecodeError as exc:
        raise SystemExit(
            "ERROR: failed to parse %s %s: TOML parse error: %s (helper uses "
            "a conservative TOML 1.0 subset; engine is canonical and may "
            "accept additional syntax)" % (label, path, exc)
        )
    except RecursionError:
        raise SystemExit(
            "ERROR: failed to parse %s %s: TOML nesting exceeds helper limit "
            "%d or parser recursion limit (conservative TOML 1.0 subset; "
            "engine is canonical)" % (label, path, MAX_TOML_DEPTH)
        )
    except ValueError as exc:
        raise SystemExit(
            "ERROR: failed to parse %s %s: TOML integer outside signed "
            "64-bit range or exceeds the decoder's decimal digit limit "
            "(helper conservative limit; engine is canonical: %s)"
            % (label, path, str(exc)[:200])
        )
    try:
        validate_toml_document(data, label)
    except RecursionError:
        raise SystemExit(
            "ERROR: failed to parse %s %s: TOML traversal exceeded recursion "
            "limit (helper conservative limit %d; engine is canonical)"
            % (label, path, MAX_TOML_DEPTH)
        )
    return data


def load_workflow(path):
    if not path.is_file():
        raise SystemExit("ERROR: workflow file does not exist: %s" % path)
    return load_toml_file(path, "workflow file")


def metadata_paths(data):
    out = {}
    for section in ("workflow", "config"):
        table = data.get(section)
        if not isinstance(table, dict) or "metadata_file" not in table:
            raise SystemExit(
                "ERROR: expected exactly one metadata_file in [%s], found 0"
                % section
            )
        value = table["metadata_file"]
        if not isinstance(value, str):
            raise SystemExit(
                "ERROR: [%s] metadata_file must be a TOML string" % section
            )
        if not value:
            raise SystemExit(
                "ERROR: [%s] metadata_file must not be empty" % section
            )
        out[section] = value
    return out


def workflow_pairs(data):
    blocks = data.get("pairs")
    if not isinstance(blocks, list) or not blocks:
        raise SystemExit(
            "ERROR: no [[pairs]] entries found; cannot verify metadata coverage"
        )
    pairs = []
    for idx, block in enumerate(blocks, 1):
        where = "[[pairs]] block %d" % idx
        if not isinstance(block, dict):
            raise SystemExit("ERROR: %s is not a TOML table" % where)
        if "pair_id" not in block:
            raise SystemExit(
                "ERROR: %s must declare exactly one non-empty pair_id" % where
            )
        pair_id = block["pair_id"]
        if not isinstance(pair_id, str) or not pair_id:
            raise SystemExit(
                "ERROR: %s must declare exactly one non-empty pair_id" % where
            )
        if "experiment" not in block:
            raise SystemExit(
                "ERROR: %s must declare exactly one experiment (engine parse "
                "requires the field)" % where
            )
        experiment = block["experiment"]
        if not isinstance(experiment, str):
            raise SystemExit(
                "ERROR: %s experiment must be a TOML string" % where
            )
        control = block.get("control", "")
        if not isinstance(control, str):
            raise SystemExit(
                "ERROR: %s control must be a TOML string" % where
            )
        pairs.append({
            "pair_id": pair_id,
            "experiment": experiment,
            "control": control,
        })
    return pairs


def engine_truthy(value):
    """Approximate the engine's config-bool coercion for TOML values."""
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return value != 0
    if isinstance(value, str):
        return value not in ("", "false", "0")
    return value is not None


def workflow_multi_antibody(data):
    config = data.get("config")
    if not isinstance(config, dict) or "multi_antibody" not in config:
        return None
    return engine_truthy(config["multi_antibody"])


def workflow_profile_mode(data):
    workflow = data.get("workflow")
    if not isinstance(workflow, dict) or "profile_mode" not in workflow:
        return "fill"
    mode = workflow["profile_mode"]
    if not isinstance(mode, str):
        raise SystemExit(
            "ERROR: [workflow] profile_mode must be a string ('fill' or 'override')"
        )
    if mode not in ("fill", "override"):
        raise SystemExit(
            "ERROR: [workflow] profile_mode must be 'fill' or 'override', got '%s'"
            % mode
        )
    return mode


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
    data = load_toml_file(profile_path, "profile")
    config = data.get("config")
    if not isinstance(config, dict):
        return {}
    return config


def effective_multi_setting(data, workflow_file, profile_arg):
    mode = workflow_profile_mode(data)
    workflow_value = workflow_multi_antibody(data)
    if profile_arg is None:
        return bool(workflow_value), "in workflow [config]"
    profile_path = resolve_profile(profile_arg, workflow_file)
    config = load_profile_config(profile_path)
    has_profile_value = "multi_antibody" in config
    profile_value = engine_truthy(config.get("multi_antibody")) if has_profile_value else False
    if mode == "override":
        if has_profile_value:
            return profile_value, "via --profile %s (override)" % profile_arg
        return bool(workflow_value), (
            "in workflow [config] (profile %s has no multi_antibody override)"
            % profile_arg
        )
    if workflow_value is not None:
        return workflow_value, (
            "in workflow [config] (profile_mode=fill keeps workflow-declared keys)"
        )
    if has_profile_value:
        return profile_value, "via --profile %s (fill)" % profile_arg
    return False, "default false"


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
            for idx, child in enumerate(item):
                stack.append((child, depth + 1, "%s[%d]" % (loc, idx)))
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


def load_json_metadata(resolved):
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
        data = json.loads(
            text,
            parse_constant=reject_json_constant,
            parse_int=parse_json_integer,
            object_pairs_hook=reject_duplicate_json_keys,
        )
    except ValueError as exc:
        raise SystemExit(
            "ERROR: cannot read/parse JSON metadata_file %s: %s" % (resolved, exc)
        )
    except RecursionError:
        raise SystemExit(
            "ERROR: cannot read/parse JSON metadata_file %s: JSON nesting "
            "exceeds helper limit %d or parser recursion limit (conservative "
            "fail-closed limit; engine is canonical)"
            % (resolved, MAX_JSON_DEPTH)
        )
    try:
        validate_json_document(data, "metadata")
    except ValueError as exc:
        raise SystemExit(
            "ERROR: cannot read/parse JSON metadata_file %s: %s" % (resolved, exc)
        )
    except RecursionError:
        raise SystemExit(
            "ERROR: cannot read/parse JSON metadata_file %s: JSON traversal "
            "exceeded recursion limit (helper conservative limit %d; engine "
            "is canonical)" % (resolved, MAX_JSON_DEPTH)
        )
    return data


def parse_json_metadata(resolved):
    data = load_json_metadata(resolved)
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
            try:
                value = json_antibody_text(row.get("antibody"), "row %d" % idx)
            except ValueError as exc:
                raise SystemExit(
                    "ERROR: JSON metadata_file %s row %d has invalid %s"
                    % (resolved, idx, exc)
                )
            if value:
                antibody_values.append(value)
    check_duplicate_ids(resolved, sample_ids)
    return {
        "sample_ids": sample_ids,
        "antibody_values": antibody_values,
        "has_antibody": has_antibody,
    }


def parse_tabular_metadata(resolved, kind):
    try:
        # Decode bytes directly so CR characters are still distinguishable
        # (CRLF, bare CR and LF are normalized below explicitly).
        text = resolved.read_bytes().decode("utf-8-sig")
    except (OSError, UnicodeError) as exc:
        raise SystemExit(
            "ERROR: cannot read metadata_file %s: %s" % (resolved, exc)
        )
    # F5: the engine's CSV `InComment` state ends ONLY at '\n'. On a table with
    # bare-CR row endings, a '#' comment line swallows all following rows until
    # a '\n' (or EOF) — or breaks record field counts — so the engine fails
    # planning where a CR-normalizing reader would report OK. Fail closed on
    # bare-CR line endings combined with '#' comment lines.
    if re.search(r"\r(?!\n)", text) and any(
            ln.startswith("#") for ln in re.split(r"\r\n|\r|\n", text)):
        raise SystemExit(
            "ERROR: metadata_file %s has '#' comment lines on a table with "
            "bare-CR line endings; the engine ends comments only at LF, which "
            "can swallow rows — use LF or CRLF line endings (or remove the "
            "comments)" % resolved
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
        raise SystemExit(
            "ERROR: metadata_file %s ends with a '#' comment line without a "
            "final newline; the engine's CSV parser treats EOF inside a "
            "comment as a record — add a final newline or remove the trailing "
            "comment" % resolved
        )
    if not lines:
        raise SystemExit(
            "ERROR: metadata_file %s is empty (expected a header row with an 'antibody' column)"
            % resolved
        )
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
    header = [trim_header_name(h) for h in rows[0]]
    if "antibody" not in header:
        raise SystemExit(
            "ERROR: metadata_file %s has no `antibody` column/key (headers: %s)"
            % (resolved, header)
        )
    # F3: the engine inserts every column into its row map keyed by the
    # trimmed header name, so the LAST 'antibody' column wins; header.index()
    # would validate only the first. Fail closed on duplicate headers.
    if header.count("antibody") > 1:
        raise SystemExit(
            "ERROR: metadata_file %s has duplicate `antibody` header columns "
            "(after trimming header whitespace); the engine binds only the "
            "last one — remove the duplicate column" % resolved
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
        value = row[antibody_col]
        if value:
            try:
                check_antibody_charset(
                    value, "record %d" % record)
            except ValueError as exc:
                raise SystemExit(
                    "ERROR: metadata_file %s antibody column %s"
                    % (resolved, exc)
                )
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
    data = load_workflow(path)
    paths = metadata_paths(data)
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
    pairs = workflow_pairs(data)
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
    enabled, source = effective_multi_setting(data, path, profile_arg)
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
