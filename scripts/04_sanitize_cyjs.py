#!/usr/bin/env python3
"""Replace non-finite constants in vConTACT3 Cytoscape JSON with null."""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path


def replace_nonfinite(value):
    if isinstance(value, float) and (value != value or value in (float("inf"), float("-inf"))):
        return None
    if isinstance(value, list):
        return [replace_nonfinite(item) for item in value]
    if isinstance(value, dict):
        return {key: replace_nonfinite(item) for key, item in value.items()}
    return value


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, help="Directory containing vConTACT3 part1.cyjs files")
    parser.add_argument("--backup", action="store_true", help="Write a .bak copy before replacement")
    args = parser.parse_args()

    paths = sorted(args.root.rglob("part1.cyjs"))
    if not paths:
        raise SystemExit(f"No part1.cyjs files found under {args.root}")

    for path in paths:
        if args.backup:
            shutil.copy2(path, path.with_suffix(path.suffix + ".bak"))
        with path.open(encoding="utf-8") as handle:
            data = json.load(handle)
        data = replace_nonfinite(data)
        with path.open("w", encoding="utf-8") as handle:
            json.dump(data, handle, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
            handle.write("\n")
        print(path)


if __name__ == "__main__":
    main()
