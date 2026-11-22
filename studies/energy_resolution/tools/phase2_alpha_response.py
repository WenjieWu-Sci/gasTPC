"""Reconstruct contained Am-241 alpha tracks using the 49-channel mask and per-point transport."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np
from studies.energy_resolution.pilot_response import load_layout, respond_event, sha256
from studies.energy_resolution.tools.sef6_enc_channel_model import mixture_width

Q = 5486.
ENC = (0, 30, 78)
W = {"Ne":36.6, "Ar":26.4, "Xe":22.0}
ROOT = Path(__file__).resolve().parents[3]


def reconstruct(point, layout_file, extract, diffusion_seed, enc_seed):
    cfg = json.loads((point/"config.json").read_text())
    manifest = json.loads((point/"manifest.json").read_text())
    gas = cfg["gas"]
    w = W[gas]
    assert manifest["status"] == "COMPLETE" and manifest["config"] == cfg
    for key,expected in manifest["output_sha256"].items():
        assert sha256(point/key) == expected
    tr = json.loads(extract.read_text())
    cond = tr["condition"]
    assert cond["gas"]==gas and cond["pressure_bar"]==cfg["gas_pressure_bar"] and cond["field_V_per_cm"]==75
    assert sha256(tr["source_output"])==tr["source_output_sha256"] and tr["status"]=="EXTRACTED_FOR_REVIEW"
    ct = tr["converted"]["CT_mm_per_sqrt_cm"]
    layout = load_layout(layout_file, ROOT/"studies/energy_resolution/config/readable_mask_sensitive49.json")
    assert sum(layout["readable"])==49
    with (point/"deposit_events.csv").open() as stream:
        events=list(csv.DictReader(stream))
    assert [int(e["eventID"]) for e in events]==list(range(manifest["completed_events"]))
    full={e["eventID"]:e for e in events if abs(float(e["edep_total_keV"])-Q)<=Q*.001}
    records=[]
    def process(key,steps):
        if key in full:
            r,_=respond_event(full[key],steps,layout,diffusion_seed,enc_seed,ct,w,batch_assignment=True)
            assert r["conservation_error"]==0
            records.append(r)
    from itertools import groupby
    with (point/"deposit_steps.csv").open() as stream:
        for key,group in groupby(csv.DictReader(stream),key=lambda r:r["eventID"]):
            if key in full:
                process(key,list(group))
    assert [int(key) for key in full] == [r["event_id"] for r in records]
    with (point/"full-response.csv").open("w") as stream:
        keys=["event_id","status","edep_keV","eion_keV","primary","outside","unreadable","unselected_readable","M","qhat0"]
        writer=csv.DictWriter(stream,fieldnames=keys,extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    selected=[r for r in records if r["status"]=="OK"]
    M=np.array([r["M"] for r in selected])
    base=np.array([r["qhat0"]*w/1000 for r in selected])
    widths={}
    for enc in ENC:
        widths[enc]=None
        if len(base)>=2 and base.std()>0:
            try:
                widths[enc]=mixture_width(base,np.sqrt(M)*w*enc/1000)
            except AssertionError:
                pass  # Multiple half-height intervals do not define one peak width.
    summary=dict(gas=gas,pressure_bar=cfg["gas_pressure_bar"],generated=len(events),full=len(full),
                 collected=len(selected),width_pct=widths,mean_M=float(M.mean()) if len(M) else None,
                 M_counts=dict(sorted(Counter(r["M"] for r in selected).items())),
                 transport_sha256=sha256(extract),layout_sha256=layout["sha256"],ct_mm_sqrt_cm=ct,
                 ct_error_pct=tr["converted"]["CT_error_percent"],diffusion_seed=diffusion_seed,
                 mean_full_readable_charge_fraction=(float(np.mean([(r["primary"]-r["outside"]-r["unreadable"])/r["primary"] for r in records])) if records else None))
    (point/"response-summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ("point","layout","transport"): cli.add_argument(arg,type=Path)
    cli.add_argument("--diffusion-seed",required=True,type=int)
    cli.add_argument("--enc-seed",required=True,type=int)
    args=cli.parse_args()
    reconstruct(args.point,args.layout,args.transport,args.diffusion_seed,args.enc_seed)
