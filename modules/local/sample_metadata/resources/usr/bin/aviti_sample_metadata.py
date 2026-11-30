#!/usr/bin/env python3
"""
Extract Element AVITI sample metadata from one or more run folders into one
CSV, one row per [SAMPLES] row of RunManifest.csv.

Companion to pacbio_sample_metadata.py. Standard library only.

Per run folder: samples from RunManifest.csv ([SAMPLES] section; lines
starting with # are comments), run-level columns from RunParameters.json.
A sample listed with several index pairs (e.g. PhiX, four pairs) gives one
row per pair, as in the manifest.

--run-manifest FILE reads the samples from FILE instead of the run folder's
RunManifest.csv (a corrected sheet, as given to bases2fastq --run-manifest);
the run-level columns still come from the run folder. One run folder only.

FilterMask is included because some runs set their own (e.g. R1-only), which
changes what bases2fastq filters on and makes runs not directly comparable.

Output columns:
Name, Index1, Index2, Lane, Project, RunName, RunFolderName, RunDescription,
Side, FlowcellID, InstrumentName, Date, KitConfiguration, ChemistryVersion,
PreparationWorkflow, LibraryType, ThroughputSelection, ReadCycles, FilterMask,
RunManifest
"""

from __future__ import annotations

import argparse
import csv
import io
import glob
import json
import re
import sys
from pathlib import Path

OUTPUT_COLUMNS = [
    "Name",
    "Index1",
    "Index2",
    "Lane",
    "Project",
    "RunName",
    "RunFolderName",
    "RunDescription",
    "Side",
    "FlowcellID",
    "InstrumentName",
    "Date",
    "KitConfiguration",
    "ChemistryVersion",
    "PreparationWorkflow",
    "LibraryType",
    "ThroughputSelection",
    "ReadCycles",
    "FilterMask",
    "RunManifest",
]

RUN_KEYS = [
    "RunName",
    "RunFolderName",
    "RunDescription",
    "Side",
    "FlowcellID",
    "InstrumentName",
    "Date",
    "KitConfiguration",
    "ChemistryVersion",
    "PreparationWorkflow",
    "LibraryType",
    "ThroughputSelection",
    "FilterMask",
]



def sheet_text(path: Path) -> str:
    """The file's text: UTF-8 (BOM allowed), else Windows-1252, as Excel on
    Windows saves a CSV. Without the fallback a cp1252 sheet would be skipped
    and the run would go on without a sample sheet."""
    try:
        return path.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError:
        print(f"WARNING: {path} is not UTF-8; read as Windows-1252", file=sys.stderr)
        return path.read_text(encoding="cp1252")

def read_sections(path: Path) -> dict[str, list[list[str]]]:
    """Split RunManifest.csv into {SECTION: rows}; comments and blank cells dropped."""
    sections: dict[str, list[list[str]]] = {}
    current = None
    with io.StringIO(sheet_text(path), newline="") as fh:
        for row in csv.reader(fh):
            while row and not row[-1].strip():
                row.pop()
            if not row or row[0].lstrip().startswith("#"):
                continue
            match = re.fullmatch(r"\[(.+)\]", row[0].strip())
            if match:
                current = match.group(1).strip().upper()
                sections.setdefault(current, [])
            elif current is not None:
                sections[current].append([cell.strip() for cell in row])
    return sections


def run_parameters(run_dir: Path) -> dict[str, str]:
    path = run_dir / "RunParameters.json"
    if not path.is_file():
        print(f"WARNING: no RunParameters.json in {run_dir}", file=sys.stderr)
        return {}
    try:
        params = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        print(f"WARNING: could not read {path}: {exc}", file=sys.stderr)
        return {}

    run = {key: str(params.get(key) or "") for key in RUN_KEYS}
    cycles = params.get("Cycles") or {}
    if isinstance(cycles, dict):
        order = [r.strip() for r in str(params.get("ReadOrder", "")).split(",") if r.strip()] or list(cycles)
        run["ReadCycles"] = "-".join(f"{r}:{cycles[r]}" for r in order if r in cycles)
    return run


def extract_samples(manifest: Path, run_dir: Path | None = None) -> list[dict[str, str]]:
    sections = read_sections(manifest)
    table = sections.get("SAMPLES")
    if not table:
        raise ValueError("no [SAMPLES] section")

    header = table[0]
    run = run_parameters(run_dir or manifest.parent)
    rows = []
    for values in table[1:]:
        sample = dict(zip(header, values + [""] * (len(header) - len(values))))
        name = sample.get("SampleName", "")
        if not name:
            continue
        rows.append(
            {
                "Name": name,
                "Index1": sample.get("Index1", ""),
                "Index2": sample.get("Index2", ""),
                "Lane": sample.get("Lane", ""),
                "Project": sample.get("Project", ""),
                **run,
                "RunManifest": str(manifest),
            }
        )
    return rows


def resolve_inputs(inputs: list[str]) -> list[Path]:
    """Run folders, RunManifest.csv files, or globs of either -> manifests."""
    paths: list[Path] = []
    for item in inputs:
        p = Path(item)
        paths.extend([p] if p.exists() else sorted(Path(x) for x in glob.glob(item, recursive=True)))

    manifests, seen = [], set()
    for p in paths:
        manifest = p / "RunManifest.csv" if p.is_dir() else p
        if not manifest.is_file():
            print(f"WARNING: no RunManifest.csv in {p}", file=sys.stderr)
            continue
        key = str(manifest.resolve())
        if key not in seen:
            seen.add(key)
            manifests.append(manifest)
    return manifests


def main():
    parser = argparse.ArgumentParser(
        description="Extract Element AVITI sample metadata from run folders into one CSV."
    )
    parser.add_argument("inputs", nargs="+", help="Run folders, RunManifest.csv files, and/or glob patterns")
    parser.add_argument("-o", "--output", default="aviti_samples_combined.csv", help="Combined output CSV")
    parser.add_argument(
        "--run-manifest",
        type=Path,
        help="RunManifest.csv to read the samples from instead of the run folder's (one run folder only)",
    )
    args = parser.parse_args()

    if args.run_manifest:
        if len(args.inputs) != 1 or not Path(args.inputs[0]).is_dir():
            parser.error("--run-manifest takes exactly one run folder")
        if not args.run_manifest.is_file():
            parser.error(f"--run-manifest {args.run_manifest}: no such file")
        # resolve(): in the pipeline the sheet is staged as run_manifest/<name>,
        # a link to the user's file; the RunManifest column names that file.
        manifests = [(args.run_manifest.resolve(), Path(args.inputs[0]))]
    else:
        manifests = [(m, m.parent) for m in resolve_inputs(args.inputs)]
    if not manifests:
        raise SystemExit("No RunManifest.csv files found.")

    rows, failures = [], 0
    for manifest, run_dir in manifests:
        try:
            samples = extract_samples(manifest, run_dir)
            rows.extend(samples)
            print(f"{manifest}: {len(samples)} sample row(s)")
        except (OSError, ValueError, csv.Error, UnicodeDecodeError) as exc:
            failures += 1
            print(f"WARNING: skipped {manifest}: {exc}")

    if not rows:
        raise SystemExit("No sample records were extracted from the input files.")

    rows.sort(key=lambda r: r.get("RunName", ""))  # stable: keeps manifest order within a run
    with open(args.output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUTPUT_COLUMNS, restval="", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nManifests read: {len(manifests)}")
    print(f"Sample rows written: {len(rows)}")
    print(f"Output: {args.output}")
    if failures:
        print(f"Skipped files: {failures}")


if __name__ == "__main__":
    main()
