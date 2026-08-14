#!/usr/bin/env python3
"""Create a SPAdes dataset YAML file from the study sample manifest.

JSON is emitted with a .yaml extension because JSON is valid YAML and avoids a
runtime PyYAML dependency.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--group", required=True)
    parser.add_argument("--reads-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    with args.manifest.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["group"] == args.group]

    if not rows:
        raise SystemExit(f"No manifest records found for group {args.group!r}")

    left_reads = []
    right_reads = []
    for row in rows:
        stem = row["sample_stem"]
        left = (args.reads_dir / f"{stem}_1.fastq.gz").resolve()
        right = (args.reads_dir / f"{stem}_2.fastq.gz").resolve()
        if not left.is_file() or not right.is_file():
            raise SystemExit(f"Missing read pair for {stem}: {left}, {right}")
        left_reads.append(str(left))
        right_reads.append(str(right))

    dataset = [{
        "orientation": "fr",
        "type": "paired-end",
        "left reads": left_reads,
        "right reads": right_reads,
    }]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(dataset, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
