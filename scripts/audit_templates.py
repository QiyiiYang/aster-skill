#!/usr/bin/env python3
"""Statically audit and syntax-check ASTER pipeline templates."""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import shutil
import subprocess
import sys

from render_template import RenderError, placeholders, render_text


NUMERIC = {
    "JOBS": 2,
    "MAX_CONCURRENT": 2,
    "MINLEN": 50,
    "MIN_LENGTH": 300,
    "MIN_TAXON_OCCUPANCY": 80,
    "TAPER_CUTOFF": 3.0,
    "THREADS": 4,
    "THREADS_PER_JOB": 2,
    "SIGNAL_SECONDS": 180,
    "TOTAL_CPUS": 4,
    "TOTAL_TAXA": 5,
}
LISTS = {"EXTRACT_MODES": ["cds"], "SAMPLE_LIST": ["sample1"]}
VALUES = {
    "ASSEMBLY_MODE": "original",
    "BUSCO_LINEAGE": "eukaryota_odb10",
    "BUSCO_MODE": "genome",
    "CLIPKIT_MODE": "smart-gap",
    "CONDA_ENV": "aster_skill",
    "CONTIG_DIR_NAME": "contigs_all",
    "COVERAGE": "low",
    "EXTRACT_MIT": "no",
    "EXTRACT_PTD": "no",
    "INPUT_DIR": "/tmp/input",
    "JOB_NAME": "aster_test",
    "MAFFT_MODE": "--localpair --maxiterate 1000",
    "MAX_MEMORY": "20G",
    "MERGE_DIR": "/tmp/merged",
    "MOVED_ASSEMBLY": "no",
    "OUTPUT_DIR": "/tmp/output",
    "PARTITION": "compute",
    "PROBE_DIR": "/tmp/probes",
    "PROBE_FILE": "/tmp/probes.fasta",
    "QUALITY_DIR": "/tmp/qc",
    "QUALITY_DONE": "yes",
    "READS_DIR": "/tmp/reads",
    "SAMPLE_LIST_FILE": "/tmp/samples.tsv",
    "TAPER_ENABLED": "no",
    "TAPER_MODE": "conservative",
    "TIME": "01:00:00",
    "TRIMAL_MODE": "-automated1",
    "TRIMMER": "clipkit",
    "TRINITY_DIR": "/tmp/trinity",
    "UCE_RESCUE": "no",
}


def dummy_config(text: str) -> dict[str, object]:
    result: dict[str, object] = {}
    for key in placeholders(text):
        if key in NUMERIC:
            result[key] = NUMERIC[key]
        elif key in LISTS:
            result[key] = LISTS[key]
        elif key in VALUES:
            result[key] = VALUES[key]
        else:
            result[key] = f"value_{key.lower()}"
    return result


def bash_syntax(text: str) -> str | None:
    bash = shutil.which("bash")
    if bash is None:
        return "bash executable not found"
    completed = subprocess.run(
        [bash, "-n", "-"],
        input=text.encode("utf-8"),
        capture_output=True,
        check=False,
    )
    if completed.returncode:
        stderr = (completed.stderr or b"").decode("utf-8", errors="replace")
        return stderr.strip() or f"bash -n exited {completed.returncode}"
    return None


def audit_source(root: Path) -> list[str]:
    errors: list[str] = []
    scripts = sorted((root / "pipeline-templates").glob("L*/*.sh"))
    scripts.extend(sorted((root / "pipeline-templates" / "env").glob("*.sh")))
    scripts.extend(sorted((root / "pipeline-templates" / "cluster").glob("*.sh")))
    if not scripts:
        return [f"no templates found under {root / 'pipeline-templates'}"]

    rendered_scripts: list[str] = []
    for path in scripts:
        text = path.read_text(encoding="utf-8")
        relative = path.relative_to(root)
        if path.parent.name != "env" and "set -euo pipefail" not in text:
            errors.append(f"{relative}: missing 'set -euo pipefail'")
        if 'source "$(dirname "$0")/' in text:
            errors.append(f"{relative}: script-relative bootstrap breaks when rendered outside the installation")
        if path.parent.name!='env' and 'source "$ASTER_SKILL_ROOT/' in text and '# ASTER_SKILL_ROOT_DEFAULT' not in text:
            errors.append(f"{relative}: missing runtime-root resolver")
        for target in re.findall(r'\$ASTER_SKILL_ROOT/(pipeline-templates/[A-Za-z0-9_./-]+\.(?:sh|py))',text):
            resource = (root/target).resolve()
            if not resource.is_relative_to(root.resolve()) or not resource.is_file():
                errors.append(f"{relative}: missing bundled runtime resource: {target}")
        if "rm -rf" in text:
            errors.append(f"{relative}: destructive 'rm -rf' is not allowed in a template")
        try:
            rendered_scripts.append(render_text(text, dummy_config(text)))
        except RenderError as exc:
            errors.append(f"{relative}: render failed: {exc}")

    if rendered_scripts:
        syntax_error = bash_syntax("\n\n".join(rendered_scripts))
        if syntax_error:
            errors.append(f"rendered Bash syntax: {syntax_error}")
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--rendered", type=Path, help="audit one already-rendered shell script")
    args = parser.parse_args()

    if args.rendered:
        try:
            text = args.rendered.read_text(encoding="utf-8")
        except OSError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
        unresolved = placeholders(text)
        errors = [f"unresolved placeholders: {', '.join(unresolved)}"] if unresolved else []
        syntax_error = bash_syntax(text)
        if syntax_error:
            errors.append(syntax_error)
    else:
        errors = audit_source(args.root.resolve())

    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1
    print("Template audit passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
