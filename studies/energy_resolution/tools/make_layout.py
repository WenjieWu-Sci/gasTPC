#!/usr/bin/env python3
"""Generate one explicitly configured ideal layout and its hashed summary."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from studies.energy_resolution.layout import (  # noqa: E402
    generate_array98,
    generate_large,
    write_layout,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--mask", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary-output", type=Path, required=True)
    parser.add_argument("--repo-root", type=Path, default=ROOT)
    args = parser.parse_args()
    config_text = args.config.read_text()
    if '"ideal-array98-layout-v1"' in config_text:
        result = generate_array98(args.config, args.mask, args.repo_root)
    elif '"ideal-large-layout-v1"' in config_text:
        result = generate_large(args.config, args.mask)
    else:
        raise ValueError("unknown or missing layout schema_version")
    artifact = write_layout(result, args.output, args.summary_output)
    print(json.dumps({
        "status": "PASS",
        "layout_type": artifact["layout_type"],
        "layout_sha256": artifact["layout_sha256"],
        "layout_bytes": artifact["layout_bytes"],
        "cell_count": artifact["summary"]["cell_count"],
        "summary_output": str(args.summary_output),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
