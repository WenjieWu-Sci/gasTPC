#!/usr/bin/env python3
"""Run the S4-2b offline CSV -> layout -> diffusion -> region -> ENC flow."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from studies.energy_resolution.offline_response import run_offline_response  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-steps", type=Path, required=True)
    parser.add_argument("--run-events", type=Path, required=True)
    parser.add_argument("--run-steps-sha256", required=True)
    parser.add_argument("--run-events-sha256", required=True)
    parser.add_argument("--source-config", type=Path, required=True)
    parser.add_argument("--source-run-id", required=True)
    parser.add_argument("--layout", type=Path, required=True)
    parser.add_argument("--layout-config", type=Path, required=True)
    parser.add_argument("--mask", type=Path, required=True)
    parser.add_argument("--response-config", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--repo-root", type=Path, default=ROOT)
    args = parser.parse_args()
    started = time.perf_counter()
    result = run_offline_response(args)
    elapsed = time.perf_counter() - started
    print(json.dumps({
        "status": "PASS",
        "manifest_schema": result["manifest"]["schema_version"],
        "manifest_sha256": result["manifest_sha256"],
        "counts": result["manifest"]["counts"],
        "output_hashes": result["manifest"]["outputs"],
        "wall_seconds": elapsed,
        "output_dir": str(args.output_dir),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
