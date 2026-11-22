"""Generate an equal number of geometrically accepted source rays per gas and pressure."""
import argparse
import csv
import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

from studies.energy_resolution.tools.run_core_pilot import ROOT, POINTS, run_point, sha256


def simulate(spec):
    index,gas,pressure,root,layout,n = spec
    cells={c["channel"]:c for c in json.loads(layout.read_text())["cells"]}
    x,y=cells["ADC5-IN3"]["center_mm"]
    tx,ty=cells["ADC7-IN15"]["center_mm"]
    phi=math.degrees(math.atan2(ty-y,tx-x))
    point=dict(POINTS[0],id=f"{gas}-{pressure:g}bar",source_mode="cathode_bore_alpha",
               gun_pos_x_cm=x/10,gun_pos_y_cm=y/10,slit_tilt_azimuth_deg=phi,
               slit_tilt_deg=30.,source_gap_mm=0.,source_disk_diameter_mm=10.,
               slit_hole_diameter_mm=.5,tpc_radius_cm=10.,retain_out_of_domain_deposits=True,
               random_seed=61000000+index,ionization_seed=62000000+index)
    args=SimpleNamespace(output_root=root,events=n,pressure_bar=pressure,gas=gas,
                         executable=ROOT/"build/gasTPC",timeout=1800)
    manifest=run_point(point,args)
    path=root/point["id"]
    if manifest["status"]!="COMPLETE":
        raise RuntimeError(str(path))
    prim=list(csv.DictReader((path/"deposit_primaries.csv").open()))
    assert len(prim)==n and all(int(r["pdg"])==1000020040 and float(r["kinetic_keV"])==5486 and
            float(r["dir_z"])>0 and abs(float(r["z0_mm"])+66)<.001 for r in prim)
    assert all(math.hypot(float(r["x0_mm"])-x,float(r["y0_mm"])-y)<5.001 for r in prim)
    log=(path/"stdout.log").read_text()
    assert f"material={gas}Gas" in log and "active_L_cm=13" in log and "Overlap is detected" not in log
    assert (path/"deposit_entry.csv").is_file()
    print(gas,pressure,n,flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    cli.add_argument("layout",type=Path)
    cli.add_argument("--events",default=1000,type=int)
    cli.add_argument("--workers",default=5,type=int)
    args=cli.parse_args()
    root=args.root.resolve()
    root.mkdir(exist_ok=False,parents=True)
    (root/"run-id.json").write_text(json.dumps(dict(layout_sha256=sha256(args.layout),events=args.events,
                                  binary_sha256=sha256(ROOT/"build/gasTPC")),indent=2))
    tasks=[(i,g,p,root,args.layout,args.events) for i,(g,p) in enumerate(
           ( (g,p) for g in ["Ne","Ar","Xe"] for p in (.5,1.,2.,5.,10.) ))]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(simulate,tasks))
