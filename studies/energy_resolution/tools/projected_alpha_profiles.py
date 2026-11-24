"""Summarize active-gas deposition in 1 mm bins along each incident alpha direction."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd


def profile(point):
    entry_file = "selected-entry.csv" if point.parent.name=="assembly" else "deposit_entry.csv"
    entry = pd.read_csv(point/entry_file).set_index("eventID")
    events = pd.read_csv(point/"deposit_events.csv").set_index("eventID").loc[entry.index]
    path = pd.read_csv(point/"deposit_alpha_length.csv").set_index("eventID").loc[entry.index]
    n = len(entry)
    row = np.full(events.index.max()+1,-1)
    row[events.index] = np.arange(n)
    # 130 mm long and 200 mm diameter: every projection lies within +/- 256 mm.
    energy = np.zeros((n,512))
    alpha_edep,alpha_length = np.zeros((2,512))
    max_proj = np.full(n,-np.inf)
    active_length = np.zeros(n)
    stopped,crossed = np.zeros((2,n),dtype=bool)
    for frame in pd.read_csv(point/"deposit_projection.csv",chunksize=200000):
        frame = frame[frame.eventID<=events.index.max()]
        frame = frame[row[frame.eventID]>=0]
        if frame.empty:
            continue
        index = row[frame.eventID]
        primary = frame.primary.to_numpy(bool)
        s0,s1 = frame.s0_mm.to_numpy(),frame.s1_mm.to_numpy()
        low = np.minimum(s0,s1)+256
        high = np.maximum(s0,s1)+256
        assert low.min()>=0 and high.max()<512
        np.maximum.at(max_proj,index[primary],np.maximum(s0,s1)[primary])
        np.add.at(active_length,index[primary],frame.step_mm.to_numpy()[primary])
        np.logical_or.at(stopped,index,frame.stop.to_numpy(bool))
        np.logical_or.at(crossed,index,frame.exit.to_numpy(bool))
        edep = frame.edep_keV.to_numpy()
        path_mm = frame.step_mm.to_numpy()
        first,last = low.astype(int),high.astype(int)
        # Distribute straight step segments by projected overlap, including reverse
        # segments. Exactly transverse and zero-length segments go in one bin.
        for offset in range((last-first).max()+1):
            use = first+offset<=last
            col = first[use]+offset
            span = high[use]-low[use]
            fraction = np.divide(np.minimum(high[use],col+1)-np.maximum(low[use],col),
                                 span,out=np.ones_like(span),where=span>0)
            e = edep[use]*fraction
            np.add.at(energy,(index[use],col),e)
            pr = primary[use]
            alpha_edep += np.bincount(col[pr],weights=e[pr],minlength=512)
            alpha_length += np.bincount(col[pr],weights=path_mm[use][pr]*fraction[pr],minlength=512)
    residual = energy.sum(axis=1)-events.edep_total_keV
    assert np.max(np.abs(residual))<.006 # events CSV uses six significant digits
    np.testing.assert_allclose(active_length,path.active_mm,atol=1e-7,rtol=1e-10)
    assert np.isfinite(max_proj).all() and np.all(max_proj<=active_length+1e-6)
    assert np.all(stopped|crossed)
    np.testing.assert_allclose(alpha_length.sum(),active_length.sum(),rtol=1e-10)
    out = point/"projection-summary"
    out.mkdir(exist_ok=True)
    source = (pd.read_csv(point/"source-event-map.csv").assembly_event.to_numpy()
              if entry_file=="deposit_entry.csv" else entry.index)
    pd.DataFrame(dict(event_id=entry.index,source_id=source,entry_keV=entry.entry_keV,
                      edep_keV=energy.sum(axis=1),primary_max_projection_mm=max_proj,
                      primary_active_path_mm=active_length,stopped_in_gas=stopped,
                      crossed_boundary=crossed)).to_csv(out/"events.csv",index=False)
    ratio = np.divide(alpha_edep,alpha_length,out=np.full(512,np.nan),where=alpha_length>0)
    pd.DataFrame(dict(low_mm=np.arange(-256,256),high_mm=np.arange(-255,257),
                      gas_edep_keV_per_mm_event=energy.mean(axis=0),
                      gas_edep_SE=energy.std(axis=0,ddof=1)/np.sqrt(n),
                      alpha_edep_keV=alpha_edep,alpha_path_mm=alpha_length,
                      alpha_keV_per_mm_path=ratio)).to_csv(out/"profile.csv",index=False)
    q16,q50,q84 = np.percentile(max_proj,[16,50,84])
    report=dict(sample=n,mean_projection_mm=max_proj.mean(),mean_projection_se_mm=max_proj.std(ddof=1)/np.sqrt(n),
                q16_mm=q16,q50_mm=q50,q84_mm=q84,mean_entry_keV=entry.entry_keV.mean(),
                mean_edep_keV=energy.sum()/n,max_event_integral_difference_keV=np.max(np.abs(residual)),
                stopped_in_gas=int(stopped.sum()),escaped_active=int((~stopped).sum()),
                crossed_and_stopped=int(np.sum(crossed&stopped)),invalid_primary=int((events.n_e_primary_total<0).sum()))
    (out/"checks.json").write_text(json.dumps(report,indent=2))
    print(point,report,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        points = [args.root/scenario/f"{gas}-{mbar/1000:g}bar"
                  for scenario in ("assembly","exit_5486") for gas in ("Ar","Ne")
                  for mbar in (800,900,1000)]
        assert len(points)==12
        list(pool.map(profile,points))
