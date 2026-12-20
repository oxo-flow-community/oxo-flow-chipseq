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
MIN_OXO_VERSION = "0.36.1"


def run_oxo(args, timeout=120, check=True):
    cmd = [OXO] + list(args)
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=timeout)
    if check and proc.returncode != 0:
        raise AssertionError(
            f"command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"stdout:\n{proc.stdout[-3000:]}\nstderr:\n{proc.stderr[-3000:]}"
        )
    return proc


def plan_dry_run(args=(), workdir=None, allow_rc=(0,)):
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
