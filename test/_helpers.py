"""Shared helpers for the chipseq test suite (stdlib only)."""
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO", "oxo-flow")
MIN_OXO_VERSION = "0.38.1"


def run_oxo(args, timeout=120, check=True):
    cmd = [OXO] + list(args)
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=timeout)
    if check and proc.returncode != 0:
        raise AssertionError(
            f"command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"stdout:\n{proc.stdout[-3000:]}\nstderr:\n{proc.stderr[-3000:]}"
        )
    return proc


_PLAN_CACHE = {}


def plan_dry_run(args=(), workdir=None, allow_rc=(0,)):
    key = (tuple(args), str(workdir or ROOT), tuple(allow_rc))
    cached = _PLAN_CACHE.get(key)
    if cached is not None:
        return cached
    cmd = [OXO, "dry-run", "main.oxoflow", "--rerun", "--json"] + list(args)
    proc = subprocess.run(cmd, cwd=workdir or ROOT, capture_output=True, text=True, timeout=180)
    if proc.returncode not in allow_rc:
        raise AssertionError(
            f"dry-run failed rc={proc.returncode}: {' '.join(cmd)}\n{proc.stderr[-4000:]}"
        )
    try:
        data = json.loads(proc.stdout)
    except json.JSONDecodeError:
        raise AssertionError(f"dry-run --json output was not JSON:\n{proc.stdout[:2000]}\n{proc.stderr[-2000:]}")
    _PLAN_CACHE[key] = (data, proc)
    return data, proc


def rule_map(plan):
    return {r["name"]: r for r in plan["plan"]}


def run_rule(plan, name):
    """Return the plan entry for a concrete expanded rule name."""
    rules = rule_map(plan)
    if name not in rules:
        close = [n for n in rules if n.startswith(name)]
        raise AssertionError(f"rule {name} not in plan (prefix matches: {close[:8]})")
    return rules[name]


def assert_runs(plan, *names):
    for n in names:
        r = run_rule(plan, n)
        assert r["status"] == "run", f"{n}: expected run, got {r['status']} ({r.get('reason')})"


def assert_skips(plan, *names):
    for n in names:
        r = run_rule(plan, n)
        assert r["status"] == "skip", f"{n}: expected skip, got {r['status']} ({r.get('reason')})"


DEFAULT_PAIRS = (
    "S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
    "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2",
)
DEFAULT_IPS = ("S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2")


def seed_trim_markers(ws, pairs=None, ips=None, status="1", peak_status="1"):
    """Write the trim-filter / peak-input gate markers that runtime gates read.

    Tests that exercise dropped-library/zero-peak branches overwrite or delete
    these markers explicitly.
    """
    qc = Path(ws) / "results" / "trimgalore" / "qc"
    qc.mkdir(parents=True, exist_ok=True)
    for p in (DEFAULT_PAIRS if pairs is None else pairs):
        (qc / f"{p}.status.txt").write_text(status + "\n")
    for p in (DEFAULT_IPS if ips is None else ips):
        (qc / f"{p}.peak_status.txt").write_text(peak_status + "\n")


def make_workspace(tmpdir):
    """Create an isolated workdir with repo assets/scripts/fixtures symlinked."""
    ws = Path(tmpdir)
    ws.mkdir(parents=True, exist_ok=True)
    (ws / "assets").symlink_to(ROOT / "assets")
    (ws / "scripts").symlink_to(ROOT / "scripts")
    (ws / "test" / "fixtures").mkdir(parents=True, exist_ok=True)
    (ws / "test" / "fixtures" / "references").symlink_to(ROOT / "test" / "fixtures" / "references")
    (ws / "test" / "fixtures" / "raw").mkdir(exist_ok=True)
    (ws / "test" / "fixtures" / "samples.tsv").symlink_to(ROOT / "test" / "fixtures" / "samples.tsv")
    seed_trim_markers(ws)
    return ws


def install_stubs(tmpdir):
    """Install the tool dispatcher under every tool name; return the bin dir."""
    bin_dir = Path(tmpdir) / "stubbin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    dispatcher = ROOT / "test" / "stubs" / "tool_dispatcher.py"
    target = bin_dir / "_dispatcher.py"
    shutil.copyfile(dispatcher, target)
    target.chmod(target.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    names = [
        "fastqc", "trim_galore", "bwa", "samtools", "picard", "multiqc", "preseq",
        "macs3", "intersectBed", "mergeBed", "sortBed", "complementBed", "bedtools",
        "bedGraphToBigWig", "computeMatrix", "plotProfile", "plotHeatmap",
        "plotFingerprint", "unique-kmers.py", "Rscript", "annotatePeaks.pl",
        "featureCounts", "bowtie2", "bowtie2-build", "chromap", "STAR",
        "bamtools", "gawk",
    ]
    for name in names:
        link = bin_dir / name
        if link.exists() or link.is_symlink():
            link.unlink()
        link.symlink_to("_dispatcher.py")
    return bin_dir


def shell_env(bin_dir, extra=None):
    env = {
        "PATH": f"{bin_dir}:{os.environ.get('PATH', '/usr/bin:/bin')}",
        "HOME": os.environ.get("HOME", "/tmp"),
        "LANG": "C.UTF-8",
        "LC_ALL": "C.UTF-8",
        "TMPDIR": tempfile.gettempdir(),
    }
    if extra:
        env.update(extra)
    return env


def run_shell(command, workdir, env=None, timeout=60, expect_rc=None):
    proc = subprocess.run(
        ["bash", "-c", command], cwd=workdir, env=env, capture_output=True,
        text=True, timeout=timeout,
    )
    if expect_rc is not None and proc.returncode != expect_rc:
        raise AssertionError(
            f"shell rc={proc.returncode} (expected {expect_rc})\ncmd:\n{command}\n"
            f"stdout:\n{proc.stdout[-2500:]}\nstderr:\n{proc.stderr[-2500:]}"
        )
    return proc


def write_fastq_gz(path, names, read_len=20, tag=""):
    import gzip
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    seq = ("ACGT" * ((read_len + 3) // 4))[:read_len]
    with gzip.open(path, "wt") as fh:
        for n in names:
            fh.write(f"@{n}{tag}\n{seq}\n+\n{'I' * read_len}\n")


def dry_run_plan_summary(plan):
    return plan["summary"]


def igv_resource_paths(xml_path):
    """Return (resource_paths, genome) from an IGV session XML."""
    root = ET.parse(str(xml_path)).getroot()
    resources = [el.attrib.get("path", "") for el in root.findall("./Resources/Resource")]
    return resources, root.attrib.get("genome", "")


def assert_igv_resources_exist(xml_path, expected_count=None):
    """Resolve every IGV resource relative to the actual XML location and
    require each referenced file (and a relative genome path) to exist."""
    xml_path = Path(xml_path)
    resources, genome = igv_resource_paths(xml_path)
    if expected_count is not None:
        assert len(resources) == expected_count, (len(resources), resources)
    for rel in resources:
        assert rel and not rel.startswith("/"), ("resource must be relative", rel)
        target = (xml_path.parent / rel).resolve()
        assert target.is_file() and target.stat().st_size > 0, (rel, target)
    if genome and "/" in genome and not genome.startswith("/"):
        genome_path = (xml_path.parent / genome).resolve()
        assert genome_path.is_file() and genome_path.stat().st_size > 0, (genome, genome_path)
    return resources, genome


def igv_missing_resource_paths(xml_path):
    """Return resource entries that do not resolve to files from XML location."""
    xml_path = Path(xml_path)
    resources, _ = igv_resource_paths(xml_path)
    missing = []
    for rel in resources:
        target = (xml_path.parent / rel).resolve()
        if not (target.is_file() and target.stat().st_size > 0):
            missing.append(rel)
    return missing


def prepare_real_engine_workspace(tmp_root):
    """Copy the workflow, modules, envs, scripts, assets and fixtures into an
    isolated workdir suitable for a real `oxo-flow run` (symlinked workflow
    files are rejected as escaping the workflow directory)."""
    tmp_root = Path(tmp_root)
    ws = tmp_root / "ws"
    ws.mkdir(parents=True, exist_ok=True)
    for name in ("main.oxoflow", "modules", "envs", "scripts", "assets", "profiles"):
        src = ROOT / name
        if src.is_dir():
            shutil.copytree(src, ws / name)
        elif src.exists():
            shutil.copy2(src, ws / name)
    fixtures = ws / "test" / "fixtures"
    fixtures.mkdir(parents=True, exist_ok=True)
    shutil.copytree(ROOT / "test" / "fixtures" / "references", fixtures / "references")
    shutil.copytree(ROOT / "test" / "fixtures" / "raw", fixtures / "raw")
    shutil.copy2(ROOT / "test" / "fixtures" / "samples.tsv", fixtures / "samples.tsv")
    # bampe_rm_orphan.py imports pysam, which the stub toolchain does not
    # provide. Stub it inside the copied test workspace instead of relying on
    # PATH shadowing of `python3` (Linux CI resolves python3 before wrappers).
    orphan = ws / "scripts" / "bampe_rm_orphan.py"
    orphan.write_text(
        "#!/usr/bin/env python3\n"
        "import shutil, sys\n"
        "shutil.copyfile(sys.argv[1], sys.argv[2])\n",
        encoding="utf-8",
    )
    return ws


def install_real_engine_restubs(tmp_root, bin_dir):
    """Add engine-facing wrappers the real DAG needs around the tool stubs:
    a fake `conda run` that executes the rule shell, a `python3` wrapper that
    stands in for pysam-dependent scripts/bampe_rm_orphan.py without pysam,
    and an executable run_spp.R probe target for phantompeakqualtools."""
    tmp_root = Path(tmp_root)
    bin_dir = Path(bin_dir)
    fake = bin_dir / "conda"
    fake.write_text(
        "#!/usr/bin/env python3\n"
        "import os, sys\n"
        "args = sys.argv[1:]\n"
        "if args[:1] == [\"run\"]:\n"
        "    if \"bash\" in args:\n"
        "        i = args.index(\"bash\")\n"
        "        env = dict(os.environ)\n"
        "        # The engine's conda wrapper prepends $CONDA_PREFIX/bin to PATH;\n"
        "        # point it at a nonexistent prefix so the stub bin dir stays first\n"
        "        # (otherwise Linux's /bin/python3 and /bin/Rscript shadow stubs).\n"
        "        env[\"CONDA_PREFIX\"] = " + repr(str(bin_dir / "_empty_prefix")) + "\n"
        "        os.execvpe(\"bash\", [\"bash\"] + args[i + 1:], env)\n"
        "if args[:2] == [\"env\", \"list\"]:\n"
        "    print(\"# stub\")\n"
        "    sys.exit(0)\n"
        "sys.exit(0)\n"
    )
    fake.chmod(fake.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    pywrap = bin_dir / "python3"
    pywrap.write_text(
        "#!/bin/sh\n"
        "if [ \"$1\" = \"scripts/bampe_rm_orphan.py\" ]; then\n"
        "  cp \"$2\" \"$3\"\n"
        "  exit 0\n"
        "fi\n"
        "exec \"%s\" \"$@\"\n" % sys.executable
    )
    pywrap.chmod(pywrap.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    run_spp = bin_dir / "run_spp.R"
    run_spp.write_text("#!/bin/sh\n# stub run_spp.R\nexit 0\n")
    run_spp.chmod(run_spp.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return bin_dir


def run_real_engine(tmp_root, env_extra=None, targets=None, extra_args=None,
                    timeout=600, ws=None):
    """Execute a real oxo-flow DAG run with the stub toolchain.

    Returns (workspace, env, completed_process). Raises AssertionError with the
    engine stderr tail when the run fails. env_extra keys are added to the
    engine environment and forwarded to rule shells through
    OXO_FLOW_ENV_PASSTHROUGH (the engine does not inherit arbitrary env vars).
    """
    tmp_root = Path(tmp_root)
    if ws is None:
        ws = prepare_real_engine_workspace(tmp_root)
    else:
        ws = Path(ws)
    bin_dir = install_stubs(tmp_root)
    install_real_engine_restubs(tmp_root, bin_dir)
    env_extra = dict(env_extra or {})
    passthrough = set(
        x for x in env_extra.get("OXO_FLOW_ENV_PASSTHROUGH", "").split(",") if x
    )
    passthrough.update(k for k in env_extra if k.startswith("STUB_"))
    if passthrough:
        env_extra["OXO_FLOW_ENV_PASSTHROUGH"] = ",".join(sorted(passthrough))
    env = shell_env(bin_dir, env_extra)
    cmd = [OXO, "run", str(ws / "main.oxoflow"), "-d", str(ws),
           "--skip-env-setup", "-j", "4", "--rerun"]
    if extra_args:
        cmd += list(extra_args)
    for target in (targets if targets is not None else ("report::multiqc", "report::igv")):
        cmd += ["--target", target]
    proc = subprocess.run(cmd, cwd=str(ws), env=env, capture_output=True,
                          text=True, timeout=timeout)
    if proc.returncode != 0:
        raise AssertionError(
            "real engine run failed rc=%s\ncmd: %s\nstdout:\n%s\nstderr tail:\n%s" % (
                proc.returncode, " ".join(cmd), proc.stdout[-2000:], proc.stderr[-6000:]
            )
        )
    return ws, env, proc
