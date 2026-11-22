"""Reconstruct paired archived alpha deposits with point-specific constant-E/P transport."""
import argparse
import json
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from studies.energy_resolution.pilot_response import sha256
from studies.energy_resolution.tools.compare_alpha_exit_control import compare
from studies.energy_resolution.tools.phase2_alpha_response import reconstruct

REDUCED_FIELD=75.


def prepare_transport(link):
    tools=Path(__file__).resolve().parent
    name=link.stem
    link.parent.mkdir(parents=True,exist_ok=True)
    for limit in (8,30):
        directory=Path(tempfile.mkdtemp(prefix=f"{name}-range{limit}-",dir=link.parent))
        point=directory/name
        with (directory/"run.log").open("w") as log:
            run=subprocess.run([sys.executable,tools/"magboltz_representative.py","--output-dir",directory,
                                "--point",name,"--efinal-eV",str(limit),"--run","--timeout","4500"],
                               stdout=log,stderr=log)
            if run.returncode:
                continue
            extract=subprocess.run([sys.executable,tools/"extract_magboltz.py","--point-dir",point,
                                    "--conditions",directory/"conditions.json"],stdout=log,stderr=log)
            if extract.returncode:
                continue
        path=point/"transport_extract.json"
        outcome=json.loads(path.read_text())
        if outcome["status"]=="EXTRACTED_FOR_REVIEW" and outcome["independent_checks"]["final_bin_under_500"]:
            link.symlink_to(path.resolve())
            return name
    raise RuntimeError(f"No valid transport for {name}; inspect {link.parent}")


def rebuild(args):
    source,output,layout,transport,mapping,seed,enc_seed,field=args
    output.mkdir(exist_ok=True,parents=True)
    original=json.loads((source/"response-summary.json").read_text())
    assert original["layout_sha256"]==sha256(layout) and original["diffusion_seed"]==seed
    ids=None
    if mapping:
        table=pd.read_csv(source/"source-event-map.csv")
        np.testing.assert_array_equal(table.replay_event,np.arange(len(table)))
        ids=table.assembly_event.to_numpy()
        shutil.copyfile(source/"source-event-map.csv",output/"source-event-map.csv")
    current=reconstruct(source,layout,transport,seed,enc_seed,ids,field_V_cm=field,output=output)
    assert (original["generated"],original["entered"])==(current["generated"],current["entered"])
    if current["pressure_bar"]==1:
        assert current["output_sha256"]==original["output_sha256"]==sha256(source/"phase2-response.csv")
    return str(output),current["generated"],current["entered"]


def run(assembly,exit_source,root,workers):
    refs=pd.read_csv(assembly/"report/phase2-alpha-validation.csv")
    assert len(refs)==15
    reference={r.gas:r for r in refs.itertuples() if r.bar==1}
    pending=list(enumerate(refs.itertuples()))
    jobs={}
    preparing=set()
    transport_table=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        while pending or jobs:
            for i,row in pending.copy():
                pressure=row.bar
                field=REDUCED_FIELD*pressure
                name=f"{row.gas}-{pressure:g}bar"
                ref=reference[row.gas]
                assert sha256(Path(ref.transport))==ref.transport_sha256
                tr=Path(ref.transport) if pressure==1 else root/"transport"/f"{name}-{field:g}Vcm.json"
                if not tr.is_file():
                    if pressure==1:
                        raise FileNotFoundError(tr)
                    if tr not in preparing:
                        jobs[pool.submit(prepare_transport,tr)]=f"transport {name}"
                        preparing.add(tr)
                    continue
                data=json.loads(tr.read_text())
                cond=data["condition"]
                checks=data["independent_checks"]
                assert cond["pressure_bar"]==pressure and cond["field_V_per_cm"]==field
                assert cond["E_over_P_V_per_cm_bar"]==REDUCED_FIELD and cond["temperature_K"]==293.15
                assert checks["real_collision_count_matches_NMAX"] and checks["final_bin_under_500"]
                ct=data["converted"]["CT_mm_per_sqrt_cm"]
                transport_table.append(dict(gas=row.gas,bar=pressure,field_V_cm=field,E_over_N_Td=cond["E_over_N_Td"],
                     CT_mm_sqrt_cm=ct,CT_error_pct=data["converted"]["CT_error_percent"],
                     CL_mm_sqrt_cm=data["converted"]["CL_mm_per_sqrt_cm"],
                     vd_cm_us=data["converted"]["vd_cm_per_us"],CT_1bar_scaled_ratio=ct*np.sqrt(pressure)/ref.ct,
                     transport=str(tr.resolve()),sha256=sha256(tr)))
                for origin,scenario,mapped in [(assembly,"assembly",False),(exit_source,"exit_5486",True)]:
                    out=root/scenario/"events"/name
                    job=pool.submit(rebuild,(origin/"events"/name,out,assembly/"phase2-layout.json",tr,mapped,
                                              63000000+i,64000000+i,field))
                    jobs[job]=scenario+" "+name
                pending.remove((i,row))
            for job in list(jobs):
                if job.done():
                    print("Completed",jobs.pop(job),job.result(),flush=True)
            if jobs or pending:
                time.sleep(3)
    report=root/"exit_5486"/"report"
    report.mkdir(exist_ok=True,parents=True)
    t=pd.DataFrame(transport_table).sort_values(["gas","bar"])
    assert np.ptp(t.E_over_N_Td)<1.e-12
    t.to_csv(report/"transport.csv",index=False,float_format="%.10g")
    compare(root/"assembly",root/"exit_5486",reduced_field=REDUCED_FIELD)
    keys=["gas","bar","selection","population","scenario","enc"]
    new=pd.read_csv(report/"alpha-exit-comparison.csv").query("bar==1").set_index(keys).sort_index()
    old=pd.read_csv(exit_source/"report/alpha-exit-comparison.csv").query("bar==1").set_index(keys).sort_index()
    pd.testing.assert_index_equal(new.index,old.index)
    for col in ["n","R_pct","mode_keV","FWHM_keV"]:
        np.testing.assert_allclose(new[col],old[col],equal_nan=True,rtol=0,atol=0)
    print("All six one-bar event tables and peak-width comparisons reproduced exactly.",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["assembly","exit_source","root"]: p.add_argument(key,type=Path)
    p.add_argument("--workers",type=int,default=9)
    args=p.parse_args()
    run(args.assembly,args.exit_source,args.root,args.workers)
