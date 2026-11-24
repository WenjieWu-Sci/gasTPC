"""Simulate independent collimated rays and replay the first N active-gas entries."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from studies.energy_resolution.tools.run_alpha_exit_control import PHASE, simulate


def generate(task):
    root, gas, mbar, n = task
    point = f"{gas}-{mbar/1000:g}bar"
    previous = root.parent/"alpha-co2-response-20261123/assembly"/f"{gas}-1bar/config.json"
    if not previous.is_file():  # pilot is a subdirectory of the production root
        previous = root.parent.parent/"alpha-co2-response-20261123/assembly"/f"{gas}-1bar/config.json"
    config = json.loads(previous.read_text())
    code = (0 if gas == "Ar" else 1000) + mbar
    config.update(gas_pressure_bar=mbar/1000, random_seed=73000000+code,
                  ionization_seed=74000000+code, record_alpha_projection=True)
    assert config["source_gap_mm"] == 0 and config["record_entry_direction"]
    assert config["gas"] == gas+"CO2_90_10" and config["fano_factor"] == .2
    assert config["w_value_eV"] == {"Ar":28.8,"Ne":38.1}[gas]
    assembly = root/"assembly"/point
    total = n + (n+19)//20 + 8
    entries = simulate(assembly,config,total)
    selected = entries.iloc[:n].copy()
    assert len(selected)==n and entries.eventID.is_unique and entries.eventID.is_monotonic_increasing
    selected.to_csv(assembly/"selected-entry.csv",index=False,float_format="%.17g")
    meta = dict(simulated_collimated=total, all_entries=len(entries), selected=n,
                rays_through_last_selected=int(selected.eventID.iloc[-1])+1)
    (assembly/"selection.json").write_text(json.dumps(meta,indent=2))
    replay = root/"exit_5486"/point
    control = simulate(replay,dict(config,alpha_exit_file=str(assembly/"selected-entry.csv"),
                       random_seed=75000000+code,ionization_seed=76000000+code),n)
    np.testing.assert_array_equal(control.eventID,np.arange(n))
    np.testing.assert_allclose(control.entry_keV,5486.,atol=1e-8,rtol=0)
    phase = selected[PHASE].copy()
    phase.loc[phase.dir_z<0,"z_mm"] += 1e-6
    np.testing.assert_allclose(control[PHASE],phase,atol=1e-8,rtol=0)
    selected.eventID.rename("assembly_event").to_csv(replay/"source-event-map.csv",index_label="replay_event")
    print(point,meta,flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--entries",type=int,default=10000)
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(generate,[(args.root.resolve(),g,p,args.entries)
                    for g in ["Ar","Ne"] for p in [800,900,1000]]))
