#!/usr/bin/env python3
"""Regression tests for Magboltz manifest consumption boundaries (fixture copies only)."""
from __future__ import annotations
import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXTRACTOR = ROOT / "studies/energy_resolution/tools/extract_magboltz.py"


def copy_case(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source, destination)
    shutil.copy2(source.parent / "conditions.json", destination.parent / "conditions.json")
    # A baseline extraction is reference evidence, not a newly produced result.
    (destination / "transport_extract.json").unlink(missing_ok=True)
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    # The bytes and hash stay identical; only fixture location mapping is updated.
    manifest["stdout"] = str(destination / "stdout.log")
    manifest["cwd"] = str(destination)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")


def run(point: Path):
    result = subprocess.run(
        [sys.executable, str(EXTRACTOR), "--point-dir", str(point),
         "--conditions", str(point.parent / "conditions.json")],
        text=True, capture_output=True, check=False,
    )
    return result


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ar-point", type=Path, required=True)
    ap.add_argument("--xe-point", type=Path, required=True)
    ap.add_argument("--auto-failed-point", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    args = ap.parse_args()
    if args.work_dir.exists() and any(p.name != "test.log" for p in args.work_dir.iterdir()):
        raise RuntimeError("work-dir must be empty except for the current test.log")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    report = {"valid": {}, "negative": {}}

    for label, source in [("Ar", args.ar_point), ("Xe", args.xe_point)]:
        target = args.work_dir / f"valid-{label}" / source.name
        copy_case(source, target)
        result = run(target)
        assert result.returncode == 0, (label, result.stderr)
        produced = json.loads((target / "transport_extract.json").read_text())
        baseline = json.loads((source / "transport_extract.json").read_text())
        assert produced["converted"] == baseline["converted"], label
        assert produced["raw"] == baseline["raw"], label
        assert produced["independent_checks"] == baseline["independent_checks"], label
        report["valid"][label] = {
            "returncode": result.returncode,
            "converted": produced["converted"],
            "stdout_sha256": produced["source_output_sha256"],
            "numeric_output_unchanged": True,
        }

    def negative(name, mutate, expected):
        target = args.work_dir / name / args.ar_point.name
        copy_case(args.ar_point, target)
        mutate(target / "manifest.json")
        result = run(target)
        assert result.returncode != 0, (name, result.stdout, result.stderr)
        assert expected in result.stderr, (name, result.stderr)
        assert not (target / "transport_extract.json").exists(), name
        report["negative"][name] = {"returncode": result.returncode, "rejected": True}

    negative("missing-manifest", lambda p: p.unlink(), "missing required")
    negative("malformed-manifest", lambda p: p.write_text("{not-json\n"), "cannot parse")

    def incomplete(path):
        data = json.loads(path.read_text())
        data["status"] = "INCOMPLETE"
        data["returncode"] = 1
        path.write_text(json.dumps(data, indent=2) + "\n")
    negative("incomplete-returncode1", incomplete, "INCOMPLETE")

    def returncode1(path):
        data = json.loads(path.read_text())
        data["returncode"] = 1
        path.write_text(json.dumps(data, indent=2) + "\n")
    negative("returncode1", returncode1, "returncode")

    def bad_hash(path):
        data = json.loads(path.read_text())
        data["stdout_sha256"] = "0" * 64
        path.write_text(json.dumps(data, indent=2) + "\n")
    negative("stdout-sha-mismatch", bad_hash, "SHA256 mismatch")

    def bad_path(path):
        data = json.loads(path.read_text())
        data["stdout"] = "/nonexistent/other-stdout.log"
        path.write_text(json.dumps(data, indent=2) + "\n")
    negative("stdout-path-mismatch", bad_path, "stdout path")

    auto = args.work_dir / "auto-energy-range-failure" / args.auto_failed_point.name
    copy_case(args.auto_failed_point, auto)
    result = run(auto)
    assert result.returncode != 0
    assert "INCOMPLETE" in result.stderr
    assert not (auto / "transport_extract.json").exists()
    report["negative"]["auto-energy-range-failure"] = {
        "returncode": result.returncode,
        "rejected": True,
        "original_manifest_preserved": True,
    }

    (args.work_dir / "test-results.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"status": "PASS", "valid_cases": 2, "negative_cases": len(report["negative"]),
                      "numeric_outputs_unchanged": True, "work_dir": str(args.work_dir)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
