import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

from tests.synthetic import build_multiexon, build_single_exon

STABLE_FILES = [
    "final.gff3", "final.proteins.faa", "high_confidence.gff3", "high_confidence.proteins.faa",
    "weak.gff3", "weak.proteins.faa", "dropped.gff3",
    "review.gff3", "conflicting_models.gff3", "gene_confidence.bed", "curation_sites.bed",
    "supporting_junctions.bed", "decision_events.tsv", "junction_evidence.tsv", "changes.tsv",
    "family_rescues.tsv", "input_fates.tsv", "evidence_profile.tsv", "feature_counts.tsv",
    "evidence_sources.tsv",
]
SCENARIOS = {
    "multiexon": (build_multiexon, ["--isoseq", "{root}/iso.bed12", "--utr-consensus"]),
    "single_exon": (build_single_exon, ["--miniprot-gff", "{root}/evidence.gff3"]),
}


def scenario_command(root, name):
    builder, extra = SCENARIOS[name]
    return builder, [
        sys.executable, str(Path(__file__).resolve().parents[1] / "RefAnno.py"),
        "--set", f"setA={root / 'setA.gff3'}", "--set", f"setB={root / 'setB.gff3'}",
        "--genome", str(root / "genome.fa"), "--bam", str(root / "rna.bam"),
        "--threads", "2", "--outdir", str(root / "out"),
    ] + [item.format(root=root) for item in extra]


def run_scenario(root, name):
    builder, command = scenario_command(root, name)
    builder(root)
    result = subprocess.run(command, text=True, capture_output=True)
    if result.returncode != 0:
        raise RuntimeError(result.stdout + result.stderr)
    return root / "out"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def projected_report(path, columns):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = ["\t".join(row[column] for column in columns) for row in reader]
    return sha256("\n".join(rows).encode())


def fingerprint(outdir, columns=None):
    outdir = Path(outdir)
    files = {}
    for name in STABLE_FILES:
        path = outdir / name
        if path.is_file():
            files[name] = sha256(path.read_bytes())
    with (outdir / "decision_report.tsv").open(newline="") as handle:
        header = next(csv.reader(handle, delimiter="\t"))
    summary = json.loads((outdir / "summary.json").read_text())
    for key in ("refanno_version", "output_schema_version"):
        summary.pop(key, None)
    return {
        "files": files,
        "report_columns": header,
        "report_sha256": projected_report(outdir / "decision_report.tsv", columns or header),
        "summary": summary,
    }


def compare(expected, actual):
    problems = []
    for name, digest in expected["files"].items():
        if actual["files"].get(name) != digest:
            problems.append(f"file changed: {name}")
    if actual["report_sha256"] != expected["report_sha256"]:
        problems.append("decision_report.tsv values changed (projected to golden columns)")
    for key, value in expected["summary"].items():
        if actual["summary"].get(key) != value:
            problems.append(f"summary.{key}: expected {value!r}, got {actual['summary'].get(key)!r}")
    return problems
