"""Replay archived single-alpha runs, recording path lengths and verifying unchanged deposits."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from studies.energy_resolution.tools.run_alpha_exit_control import simulate, sha256


def replay(task):
    old, target = task
    manifest = json.loads((old / "manifest.json").read_text())
    assert manifest["status"] == "COMPLETE"
    config = dict(manifest["config"], record_alpha_length=True)
    count = manifest["completed_events"]
    entry = simulate(target, config, count)
    for f in ("deposit_steps.csv", "deposit_events.csv", "deposit_primaries.csv"):
        assert sha256(target / f) == manifest["output_sha256"][f], (old, f)
    original = pd.read_csv(old / "deposit_entry.csv")
    np.testing.assert_allclose(entry[original.columns], original, rtol=0, atol=1e-7)
    lengths = pd.read_csv(target / "deposit_alpha_length.csv")
    np.testing.assert_array_equal(lengths.eventID, np.arange(count))
    assert entry.eventID.is_unique
    assert (lengths.loc[~lengths.eventID.isin(entry.eventID), "active_mm"] == 0).all()
    assert (lengths.active_mm >= 0).all()
    assert np.isfinite(lengths).all().all() and (lengths.total_mm >= lengths.active_mm).all()
    print(old, count, len(entry), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("assembly", "exit_5486", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    tasks = [(old, args.output / source / old.name)
             for source in ("assembly", "exit_5486")
             for old in sorted((getattr(args, source) / "events").glob("*bar"))]
    assert len(tasks) == 30
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(replay, tasks))
