"""Assemble contiguous independent runs and the birth-energy alpha replay.

Each source assembly supplies the non-alpha steps of its own paired exit events.
The standalone replay transports only alphas, with the original assembly event IDs.
"""
import argparse
import csv
import heapq
import os
from pathlib import Path
import subprocess
import tempfile


def publish_directory(destination, write):
    if destination.exists():
        raise FileExistsError(destination)
    with tempfile.TemporaryDirectory(dir=destination.parent) as work:
        stage = Path(work) / "result"
        stage.mkdir()
        write(stage)
        os.rename(stage, destination)


def concatenate(destination, batches):
    """Offset only the integer event ID; retain all Geant4 ASCII precision."""
    counts = []
    for batch in batches:
        n = 0
        with (batch / "events.csv").open() as src:
            for n, row in enumerate(csv.DictReader(src), 1):
                if int(row["event_id"]) != n - 1:
                    raise ValueError(f"Noncontiguous events in {batch}")
        if n == 0:
            raise ValueError(f"Empty event batch: {batch}")
        counts.append(n)

    def write(stage):
        for filename in ["events.csv", "steps.csv", "emissions.csv"]:
            offset = 0
            with (stage / filename).open("wb") as out:
                for batch, count in zip(batches, counts):
                    with (batch / filename).open("rb") as src:
                        header = src.readline()
                    if not offset:
                        expected = header
                        out.write(header)
                        out.flush()
                    if header != expected:
                        raise ValueError(f"Schema mismatch in {batch / filename}")
                    # Drop the header and replace the leading index only; no float formatting.
                    subprocess.run(["awk", "-F,", "-v", f"offset={offset}", "-v", f"n={count}",
                                    'NR>1{if ($1<0 || $1>=n) exit 2; '
                                    'idx=$1+offset; sub(/^[^,]+,/, ""); print idx "," $0}',
                                    batch / filename], stdout=out, check=True)
                    offset += count
            with (stage / filename).open("rb") as check:
                if check.readline() != expected:
                    raise ValueError(f"Output header mismatch in {filename}")
    publish_directory(destination, write)


def assemble_exit(assembly, replay, destination):
    """Merge rows by event ID, reusing the correlated non-alpha family verbatim."""
    def write(stage):
        # All event columns other than the entry energy/phase space must agree.
        import numpy as np
        import pandas as pd
        left = pd.read_csv(assembly / "events.csv", float_precision="round_trip")
        right = pd.read_csv(replay / "events.csv", float_precision="round_trip")
        for key in ["event_id", "entered", "alpha_birth_keV", "excitation_keV", "source_x_mm",
                    "source_y_mm", "source_z_mm", "initial_dx", "initial_dy", "initial_dz"]:
            np.testing.assert_array_equal(left[key], right[key])
        entered = right.entered == 1
        np.testing.assert_allclose(right.loc[entered, "entry_keV"], left.loc[entered, "alpha_birth_keV"], atol=1e-7, rtol=0)
        phase = ["x_mm","y_mm","z_mm","dir_x","dir_y","dir_z"]
        target = left.loc[entered, phase].copy()
        target.loc[target.dir_z<0, "z_mm"] += 1e-6
        np.testing.assert_allclose(right.loc[entered, phase], target, atol=1e-7, rtol=0)
        os.link(replay / "events.csv", stage / "events.csv")
        # Source birth inventory describes the single physical decay, before the exit control.
        os.link(assembly / "emissions.csv", stage / "emissions.csv")
        with tempfile.TemporaryDirectory(dir=stage) as temp:
            other = Path(temp) / "companion-steps.csv"
            with other.open("wb") as out:
                subprocess.run(["awk", "-F,", 'NR>1 && $2!="alpha"', assembly / "steps.csv"],
                               stdout=out, check=True)
            with (replay/"steps.csv").open("rb") as a, other.open("rb") as b, (stage/"steps.csv").open("wb") as out:
                out.write(a.readline())
                # Both inputs are sorted by event ID; keep only the merge heads in memory.
                for row in heapq.merge(a, b, key=lambda row: int(row.partition(b",")[0])):
                    out.write(row)
    publish_directory(destination, write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode",required=True)
    join = sub.add_parser("concat")
    join.add_argument("out",type=Path)
    join.add_argument("batches",type=Path,nargs="+")
    finish = sub.add_parser("exit")
    finish.add_argument("assembly",type=Path)
    finish.add_argument("replay",type=Path)
    finish.add_argument("out",type=Path)
    args = parser.parse_args()
    if args.mode == "concat":
        concatenate(args.out,args.batches)
    else:
        assemble_exit(args.assembly,args.replay,args.out)
