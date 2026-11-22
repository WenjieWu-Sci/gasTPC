"""Reconstruct contained Am-241 alpha tracks using the 49-channel mask and per-point transport."""
import argparse
import csv
import json
from itertools import groupby
from pathlib import Path

from studies.energy_resolution.pilot_response import load_layout, respond_event, sha256


Q = 5486.
ENC = (0, 30, 78)
W = {"Ne":36.6, "Ar":26.4, "Xe":22.0}
ROOT = Path(__file__).resolve().parents[3]


def reconstruct(point, layout_file, extract, diffusion_seed, enc_seed, source_ids=None, *, field_V_cm=75., output=None):
    output = point if output is None else output
    output.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((point/"config.json").read_text())
    manifest = json.loads((point/"manifest.json").read_text())
    gas = cfg["gas"]
    w = W[gas]
    assert manifest["status"] == "COMPLETE" and manifest["config"] == cfg
    for key,expected in manifest["output_sha256"].items():
        assert sha256(point/key) == expected
    tr = json.loads(extract.read_text())
    cond = tr["condition"]
    assert cond["gas"]==gas and cond["pressure_bar"]==cfg["gas_pressure_bar"] and cond["field_V_per_cm"]==field_V_cm
    assert sha256(tr["source_output"])==tr["source_output_sha256"] and tr["status"]=="EXTRACTED_FOR_REVIEW"
    ct = tr["converted"]["CT_mm_per_sqrt_cm"]
    layout = load_layout(layout_file, ROOT/"studies/energy_resolution/config/readable_mask_sensitive49.json")
    assert sum(layout["readable"])==49
    with (point/"deposit_events.csv").open() as stream:
        events=list(csv.DictReader(stream))
    assert [int(e["eventID"]) for e in events]==list(range(manifest["completed_events"]))
    with (point/"deposit_entry.csv").open() as stream:
        entries = {r["eventID"]: float(r["entry_keV"]) for r in csv.DictReader(stream)}
    records = {}
    for event in events:
        key = event["eventID"]
        entry = entries.get(key)
        edep = float(event["edep_total_keV"])
        status = "NO_ENTRY" if entry is None else "NO_VALID_IONIZATION"
        records[key] = dict(event_id=int(key), entry_keV=entry, edep_keV=edep,
                            absolute_full=int(abs(edep-Q) <= .001*Q),
                            residual_full=int(entry is not None and entry > 0 and abs(edep-entry) <= .001*entry),
                            status=status, primary=int(event["n_e_primary_total"]), readable_fraction=None,
                            M_hit=None, M=None, qhat0=None)
    with (point/"deposit_steps.csv").open() as stream:
        for key, group in groupby(csv.DictReader(stream), key=lambda r:r["eventID"]):
            row = records[key]
            if row["entry_keV"] is None or row["primary"] <= 0:
                continue
            event = events[int(key)]
            if source_ids is not None:
                event = dict(event, eventID=int(source_ids[int(key)]))
            r, _ = respond_event(event, list(group), layout, diffusion_seed, enc_seed, ct, w,
                                 batch_assignment=True, record_occupancy=True)
            assert r["conservation_error"] == 0
            row.update(status=r["status"], M_hit=r["M_hit"], qhat0=r["qhat0"],
                       M=r["M"] if r["status"]=="OK" else None,
                       readable_fraction=1-(r["outside"]+r["unreadable"])/r["primary"])
    with (output/"phase2-response.csv").open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=next(iter(records.values())).keys())
        writer.writeheader()
        writer.writerows(records.values())
    summary=dict(gas=gas, field_V_cm=field_V_cm, pressure_bar=cfg["gas_pressure_bar"], generated=len(events), entered=len(entries),
                 transport_sha256=sha256(extract), layout_sha256=layout["sha256"], ct_mm_sqrt_cm=ct,
                 ct_error_pct=tr["converted"]["CT_error_percent"], diffusion_seed=diffusion_seed,
                 output_sha256=sha256(output/"phase2-response.csv"))
    (output/"response-summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ("point","layout","transport"): cli.add_argument(arg,type=Path)
    cli.add_argument("--diffusion-seed",required=True,type=int)
    cli.add_argument("--enc-seed",required=True,type=int)
    args=cli.parse_args()
    reconstruct(args.point,args.layout,args.transport,args.diffusion_seed,args.enc_seed)
