"""Transport selected alpha events onto all bonded pads at four paired fields."""
import argparse
import ctypes
import json
from pathlib import Path

import numpy as np
import pandas as pd

from studies.energy_resolution.response import _event_rng
from studies.energy_resolution.pilot_response import sha256

FIELDS = [60, 100, 150, 200]


def event_groups(path):
    names = ["eventID","x_mm","y_mm","drift_cm","n_e","edep_keV"]
    carry = None
    for chunk in pd.read_csv(path, usecols=names, chunksize=180000):
        if carry is not None:
            chunk = pd.concat([carry,chunk], ignore_index=True)
        last = chunk.eventID.iloc[-1]
        carry = chunk[chunk.eventID == last]
        yield from chunk[chunk.eventID != last].groupby("eventID",sort=False)
    if carry is not None:
        yield from carry.groupby("eventID",sort=False)


def low_yield_counts(hits, w, fano, rng):
    # Adjacent binomials with the same mean bracket the requested Fano variance.
    energy = hits.edep_keV.to_numpy()
    mean = energy.sum()*1000/w
    assert 0 < mean < 1001 and 0 < fano < 1
    trials = int(np.floor(mean/(1-fano)))
    if trials < mean:
        from studies.energy_resolution.tools.am241_pads import yield_counts
        total = yield_counts(mean, rng, fano)
        return rng.multinomial(total, energy/energy.sum()).astype(np.int32)
    v0 = mean*(1-mean/trials)
    v1 = mean*(1-mean/(trials+1))
    mix = (fano*mean-v0)/(v1-v0)
    assert -1.e-9 <= mix <= 1+1.e-9
    trials += int(rng.random()<mix)
    total = rng.binomial(trials,mean/trials)
    return rng.multinomial(total,energy/energy.sum()).astype(np.int32)


def process(root, data, library, gas, pressure_mbar, source):
    name = f"{gas}-{pressure_mbar/1000:g}bar"
    work = root/source/name
    events = pd.read_csv(work/"deposit_events.csv").set_index("eventID")
    if source == "assembly":
        ids = pd.read_csv(work/"selected-entry.csv").eventID.to_numpy()
        source_ids = ids.copy()
    else:
        pairing = pd.read_csv(work/"source-event-map.csv")
        ids = pairing.replay_event.to_numpy()
        source_ids = pairing.assembly_event.to_numpy()
    assert len(np.unique(ids)) == len(ids) == len(np.unique(source_ids))
    events = events.loc[ids]
    primary = events.n_e_primary_total.to_numpy(dtype=np.int64, copy=True)
    low_yield = primary < 0
    lookup = dict(zip(ids,range(len(ids))))
    selection = json.loads((work/"manifest.json").read_text())
    seed = selection["config"]["ionization_seed"] + 1000000
    maskfile = Path(__file__).resolve().parents[1]/"diagnostics/alpha-red-frame/channels.csv"
    mask = pd.read_csv(maskfile)
    layoutfile = data/"alpha-phase2-20261123-flush/phase2-layout.json"
    cells = json.loads(layoutfile.read_text())["cells"]
    assert len(cells)==98 and [c["channel"] for c in cells]==mask.channel.tolist()
    qr = np.array([[c["lattice_q"],c["lattice_r"]] for c in cells])
    xy = np.array([c["center_mm"] for c in cells])
    np.testing.assert_allclose(xy,mask[["x_mm","y_mm"]],atol=1.e-9)
    offsets = xy - qr @ np.array([[12,0],[6,6*np.sqrt(3)]])
    np.testing.assert_allclose(offsets-offsets[0],0,atol=1.e-9)
    grid = np.zeros((64,64),dtype=np.int32)
    grid[qr[:,1]+32,qr[:,0]+32] = np.arange(1,99)
    transportfile = data/"ar-ne-co2-60Vcm-20261124/transport-24.csv"
    tr = pd.read_csv(transportfile)
    tr = tr[(tr.gas==gas)&(tr.pressure_abs_mbar==pressure_mbar)].set_index("field_V_cm").loc[FIELDS]
    assert len(tr)==4 and (tr.temperature_K==293.15).all() and (tr.B_T==0).all()
    ct = np.ascontiguousarray(tr.CT_um_sqrt_cm/1000., dtype=np.float64)
    assert np.isfinite(ct).all() and (ct>0).all()
    counter = ctypes.CDLL(str(library.resolve())).count_alpha_steps
    arr = np.ctypeslib.ndpointer
    floats = arr(np.float64,flags="C_CONTIGUOUS")
    ints = arr(np.int32,flags="C_CONTIGUOUS")
    counter.argtypes = [floats,ints,floats,ctypes.c_int,floats,ints,ints]
    counter.restype = None
    counts = np.zeros((len(ids),4,100),dtype=np.int32)
    seen = set()
    for eid, hits in event_groups(work/"deposit_steps.csv"):
        if eid not in lookup:
            continue
        idx = lookup[eid]
        assert eid not in seen
        seen.add(eid)
        pos = np.ascontiguousarray(hits[["x_mm","y_mm","drift_cm"]],dtype=np.float64)
        pos[:,:2] -= offsets[0]
        n = np.ascontiguousarray(hits.n_e,dtype=np.int32)
        if low_yield[idx]:
            assert (n == -1).all()
            cfg = selection["config"]
            n = low_yield_counts(hits, cfg["w_value_eV"], cfg["fano_factor"],
                                 _event_rng(seed,str(source_ids[idx]),"low-yield-ionization"))
            primary[idx] = n.sum()
        assert n.min()>=0 and n.sum()==primary[idx] and (pos[:,2]>=0).all() and np.isfinite(pos).all()
        rng = _event_rng(seed,str(source_ids[idx]),"diffusion")
        draw = rng.standard_normal((int(n.sum()),2))
        counter(draw,n,pos,len(n),ct,grid,counts[idx])
    np.testing.assert_array_equal(counts.sum(axis=2),np.broadcast_to(primary[:,None],counts.shape[:2]))
    assert not counts[:,:,99].any()
    out = root/"pads"/source
    out.mkdir(parents=True,exist_ok=True)
    for i,field in enumerate(FIELDS):
        path = out/f"{name}-{field}Vcm.npz"
        tmp = path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, pad_counts=counts[:,i,1:99], outside=counts[:,i,0], primary=primary,
                            low_yield=low_yield,
                            channel=mask.channel.to_numpy(dtype=str), red25=mask.red_frame.to_numpy(),
                            readable=mask.readable.to_numpy(), event_id=ids, source_id=source_ids, CT=ct[i],
                            diffusion_seed=seed, layout_sha256=sha256(layoutfile), red_mask_sha256=sha256(maskfile),
                            transport_sha256=sha256(transportfile), counter_sha256=sha256(library),
                            track_manifest_sha256=sha256(work/"manifest.json"))
        tmp.replace(path)
    print(source,name,len(ids),"events validated",flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("data",type=Path)
    parser.add_argument("library",type=Path)
    parser.add_argument("gas",choices=["Ar","Ne"])
    parser.add_argument("pressure_mbar",type=int,choices=[800,900,1000])
    parser.add_argument("source",choices=["assembly","exit_5486"])
    args = parser.parse_args()
    process(**vars(args))
