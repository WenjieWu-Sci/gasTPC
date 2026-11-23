"""Generate drift-volume deposits for a collimated assembly and matched full-energy exit."""
import argparse
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from studies.energy_resolution.tools.run_alpha_exit_control import simulate, PHASE


def track(args):
    baseline, target, gas, pressure, w, fano = args
    name = f"{gas}-{pressure:g}bar"
    cfg = json.loads((baseline/"events"/name/"config.json").read_text())
    cfg.update(gas=gas+"CO2_90_10", w_value_eV=w, fano_factor=fano,
               ionization_from_total_edep=True, record_alpha_length=True)
    assembly = target/"assembly"/name
    entry = simulate(assembly, cfg, 1000)
    assert entry.eventID.is_unique
    exit_dir = target/"exit_5486"/name
    replay = simulate(exit_dir, dict(cfg, alpha_exit_file=str(assembly/"deposit_entry.csv")), len(entry))
    np.testing.assert_allclose(replay.entry_keV, 5486., atol=1e-8, rtol=0)
    expected = entry[PHASE].copy()
    expected.loc[expected.dir_z < 0, "z_mm"] += 1e-6
    np.testing.assert_allclose(expected, replay[PHASE], atol=1e-8, rtol=0)
    entry.eventID.rename("assembly_event").to_csv(exit_dir/"source-event-map.csv",index_label="replay_event")
    print(name, len(entry), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("target", type=Path)
    parser.add_argument("gas", choices=["Ne", "Ar", "Xe"])
    parser.add_argument("w", type=float)
    parser.add_argument("fano", type=float)
    args = parser.parse_args()
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(track, [(args.baseline, args.target, args.gas, p, args.w, args.fano)
                              for p in [0.5,1,2]]))

