"""Archive paired 49-pad charge vectors for each transverse diffusion working point."""
import argparse
import csv
import ctypes
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
from pathlib import Path

import numpy as np
import pandas as pd

from studies.energy_resolution.response import _event_rng
from studies.energy_resolution.pilot_response import sha256


def respond(task):
    root, data, scenario, gas, pressure = task
    name = f"{gas}-{pressure:g}bar"
    point = root/scenario/name
    layout = data/"alpha-phase2-20261123-flush/phase2-layout.json"
    archived = data/"alpha-red-frame-20261123"
    mask_path = archived/"report/channels.csv"
    cells = json.loads(layout.read_text())["cells"]
    mask = pd.read_csv(mask_path)
    xy = np.array([c["center_mm"] for c in cells])
    np.testing.assert_allclose(xy, mask[["x_mm","y_mm"]], atol=1e-9)
    np.testing.assert_array_equal([c["channel"] for c in cells], mask.channel)
    qr = np.array([[c["lattice_q"],c["lattice_r"]] for c in cells])
    offsets = xy - qr @ np.array([[12,0],[6,6*np.sqrt(3)]])
    np.testing.assert_allclose(offsets-offsets[0],0,atol=1e-9)
    grid = np.zeros((64,64), np.int32)
    grid[qr[:,1]+32, qr[:,0]+32] = np.arange(len(cells))+1
    assert len(cells) < 100 and mask.readable.sum()==49 and mask.red_frame.sum()==25
    assert mask.readable[mask.red_frame].all()
    counter = ctypes.CDLL(str(archived/"count.so")).count_cloud
    array = np.ctypeslib.ndpointer
    counter.argtypes = [array("float64",flags="C_CONTIGUOUS"),ctypes.c_int,*[ctypes.c_double]*4,
                        array("int32",flags="C_CONTIGUOUS"),array("int32",flags="C_CONTIGUOUS")]
    counter.restype = None
    manifest = json.loads((point/"manifest.json").read_text())
    for file, digest in manifest["output_sha256"].items():
        assert sha256(point/file)==digest
    events = pd.read_csv(point/"deposit_events.csv").set_index("eventID")
    entry = pd.read_csv(point/"deposit_entry.csv").set_index("eventID").entry_keV.reindex(events.index)
    seed = manifest["config"]["ionization_seed"] + 1000000
    source_id = events.index.to_numpy() if scenario=="assembly" else pd.read_csv(point/"source-event-map.csv").assembly_event.to_numpy()
    trpaths = [data/"alpha-co2-10pct-lowpressure/extracts"/f"{gas}-CO2-{pressure:g}bar-{v:g}Vcm.json" for v in (75, 75*pressure)]
    transport = [json.loads(t.read_text()) for t in trpaths]
    for tr,v in zip(transport,(75,75*pressure)):
        assert tr["condition"]["gas"]==gas and tr["condition"]["pressure_bar"]==pressure and tr["condition"]["field_V_per_cm"]==v
        assert tr["condition"]["mole_percent"]==[90.,10.] and sha256(Path(tr["source_output"]))==tr["source_output_sha256"]
    ct = np.array([t["converted"]["CT_mm_per_sqrt_cm"] for t in transport])
    charge = np.zeros((2,len(events),49),np.int32)
    with (point/"deposit_steps.csv").open() as stream:
        for eid, group in groupby(csv.DictReader(stream), lambda r:int(r["eventID"])):
            if pd.isna(entry[eid]) or events.at[eid,"n_e_primary_total"]<=0:
                continue
            rng = _event_rng(seed,str(source_id[eid]),"diffusion")
            counts = np.zeros((2,100),np.int32)
            for step in group:
                n = int(step["n_e"])
                if n<=0:
                    continue
                sigma = ct*np.sqrt(float(step["drift_cm"]))
                counter(rng.standard_normal((n,2)),n,float(step["x_mm"])-offsets[0,0],
                        float(step["y_mm"])-offsets[0,1],*sigma,grid,counts)
            np.testing.assert_array_equal(counts.sum(axis=1),events.at[eid,"n_e_primary_total"])
            charge[:,eid] = counts[:,1:len(cells)+1][:,mask.readable]
    if pressure==1:
        np.testing.assert_array_equal(charge[0],charge[1])
    out = root/"pads"/scenario
    out.mkdir(parents=True,exist_ok=True)
    for i,v in enumerate((75,75*pressure)):
        if i==1 and pressure==1:
            continue
        path = out/f"{name}-{v:g}Vcm.npz"
        np.savez_compressed(path, pad_counts=charge[i], red25=mask.red_frame[mask.readable].to_numpy(),
                channel=mask.channel[mask.readable].to_numpy(dtype=str), event_id=events.index.to_numpy(),
                source_id=source_id, entry_keV=entry.to_numpy(), primary=events.n_e_primary_total.to_numpy(),
                edep_keV=events.edep_total_keV.to_numpy(), niel_keV=events.niel_total_keV.to_numpy(),
                W_eV=manifest["config"]["w_value_eV"], F=manifest["config"]["fano_factor"],
                CT=ct[i], diffusion_seed=seed, transport_sha256=sha256(trpaths[i]), layout_sha256=sha256(layout),
                red_mask_sha256=sha256(mask_path), counter_sha256=sha256(archived/"count.so"),
                track_manifest_sha256=sha256(point/"manifest.json"))
    print(scenario,name,"pads complete",flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    cli.add_argument("data",type=Path)
    cli.add_argument("gases",nargs="+")
    cli.add_argument("--pressures",type=float,nargs="+",default=[.5,1,2])
    opt=cli.parse_args()
    with ProcessPoolExecutor(8) as pool:
        list(pool.map(respond,[(opt.root,opt.data,s,g,p) for g in opt.gases for p in opt.pressures for s in ("assembly","exit_5486")]))

