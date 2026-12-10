"""Transport each prompt radiation family on the same two 98-pad readout planes."""
import argparse
import ctypes
import json
from pathlib import Path

import numpy as np
import pandas as pd

from studies.energy_resolution.response import _event_rng

FAMILIES = ("alpha", "nuclear_gamma", "other", "recoil")
FIELDS = (60, 100)
W = 38.1
FANO = 0.20


def yield_counts(mean, rng, fano=FANO):
    if mean >= 1000:
        return max(0, round(rng.normal(mean, np.sqrt(fano*mean))))
    # Match both moments by mixing adjacent binomial trial counts at fixed mean.
    trials = int(mean/(1-fano))
    if trials < mean or trials == 0:
        # At sub-pair energies, integer counts have a minimum attainable variance.
        base = int(mean)
        frac = mean-base
        vmin = frac*(1-frac)
        if fano*mean > vmin and rng.random() < (fano*mean-vmin)/(mean-vmin):
            return rng.poisson(mean)
        return base + int(rng.random() < frac)
    v0 = mean*(1-mean/trials)
    v1 = mean*(1-mean/(trials+1))
    trials += int(rng.random() < (fano*mean-v0)/(v1-v0))
    return rng.binomial(trials,mean/trials)


def event_groups(path):
    carry = None
    for chunk in pd.read_csv(path, chunksize=200000):
        if chunk.empty:
            continue
        if carry is not None:
            chunk = pd.concat([carry,chunk],ignore_index=True)
        last = chunk.event_id.iloc[-1]
        carry = chunk[chunk.event_id==last]
        yield from chunk[chunk.event_id!=last].groupby("event_id",sort=False)
    if carry is not None:
        yield from carry.groupby("event_id",sort=False)


def transport(work, data, limit=10000, *, pressure_mbar=800, fields=FIELDS,
              transport_table=None, layout_file=None, library=None, entries_only=False):
    if len(fields) != 2 or len(set(fields)) != 2:
        raise ValueError("Paired counter requires two distinct fields")
    events = pd.read_csv(work/"events.csv").set_index("event_id")
    assert events.index.is_unique
    if work.parent.name=="tagged":
        events = events.loc[events.entered==1].iloc[:limit]
        assert len(events)==limit
    if entries_only:
        events = events.loc[events.entered==1]
    layout_file = layout_file or data/"alpha-phase2-20261123-flush/phase2-layout.json"
    layout = json.loads(layout_file.read_text())["cells"]
    xy = np.array([c["center_mm"] for c in layout])
    qr = np.array([[c["lattice_q"], c["lattice_r"]] for c in layout])
    offsets = xy - qr @ np.array([[12,0],[6,6*np.sqrt(3)]])
    np.testing.assert_allclose(offsets-offsets[0],0,atol=1e-9)
    grid = np.zeros((64,64),np.int32)
    grid[qr[:,1]+32,qr[:,0]+32] = np.arange(1,99)
    tr = pd.read_csv(transport_table or data/"ar-ne-co2-60Vcm-20261124/transport-24.csv")
    tr = tr[(tr.gas=="Ne") & (tr.pressure_abs_mbar==pressure_mbar)].set_index("field_V_cm")
    selected = tr.loc[list(fields)*2]
    if len(selected)!=4 or not selected.temperature_K.eq(293.15).all() or not selected.B_T.eq(0).all():
        raise ValueError("Missing, duplicate or incompatible transport point")
    ct = np.ascontiguousarray(selected.CT_um_sqrt_cm/1000., dtype=np.float64)
    if not (np.isfinite(ct).all() and (ct>0).all()):
        raise ValueError("Invalid transverse diffusion coefficient")
    counter = ctypes.CDLL(str(library or data/"alpha-projection-20261124/count_alpha_steps.so")).count_alpha_steps
    floats = np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
    ints = np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")
    counter.argtypes = [floats,ints,floats,ctypes.c_int,floats,ints,ints]
    counter.restype = None
    keys, collected, energy = [], [], []
    for eid, group in event_groups(work/"steps.csv"):
        if eid not in events.index:
            continue
        counts = np.zeros((4,4,100),np.int32)
        deposited = np.zeros(4)
        for fam, hits in group.groupby("family",sort=False):
            k = FAMILIES.index(fam)
            e = hits.edep_keV.to_numpy()
            assert np.isfinite(e).all() and (e>=0).all()
            deposited[k] = e.sum()
            if not deposited[k]:
                continue
            rng = _event_rng(2480060,str(eid),work.parent.name+fam)
            n = yield_counts(deposited[k]*1000/W,rng)
            steps = rng.multinomial(n,e/deposited[k]).astype(np.int32)
            pos = np.ascontiguousarray(hits[["x_mm","y_mm","drift_cm"]],dtype=np.float64)
            pos[:,:2] -= offsets[0]
            assert np.isfinite(pos).all() and pos[:,2].min()>=0
            counter(rng.standard_normal((n,2)),steps,pos,len(steps),ct,grid,counts[k])
            assert (counts[k].sum(axis=1)==n).all() and not counts[k,:,99].any()
        keys.append(eid)
        collected.append(counts[:,:2,:99].copy())
        energy.append(deposited)
    assert len(keys)==len(set(keys))
    q = np.array(collected,dtype=np.int32).reshape(-1,4,2,99)
    for j, field in enumerate(fields):
        np.savez_compressed(work/f"pads-{field}.npz",counts=q[:,:,j,:], event_id=np.array(keys,dtype=int),
                            edep_keV=np.array(energy).reshape(-1,4), denominator=len(events),
                            channel=np.array([c["channel"] for c in layout]),family=FAMILIES,
                            W_eV=W,F=FANO,CT_mm_sqrt_cm=ct[j])
    print(work,len(events),len(keys),"validated",flush=True)


if __name__=="__main__":
    app = argparse.ArgumentParser(description=__doc__)
    app.add_argument("work",type=Path)
    app.add_argument("data",type=Path)
    app.add_argument("--limit",type=int,default=10000)
    transport(**vars(app.parse_args()))
