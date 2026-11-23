import csv,json,sys
from pathlib import Path
from itertools import groupby
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from studies.energy_resolution.pilot_response import respond_event,load_layout,sha256
from studies.energy_resolution.tools.phase2_alpha_response import ROOT

assembly, reduced, output = map(Path,sys.argv[1:])
point=assembly/'events/Xe-10bar'
layout_path=assembly/'phase2-layout.json'
layout=load_layout(layout_path,ROOT/'studies/energy_resolution/config/readable_mask_sensitive49.json')
mask=layout['readable']
names=[c['channel'] for c,yes in zip(layout['cells'],mask) if yes]
with (point/'deposit_events.csv').open() as f:
    events=list(csv.DictReader(f))
with (point/'deposit_steps.csv').open() as f:
    steps={int(k):list(v) for k,v in groupby(csv.DictReader(f),key=lambda s:s['eventID'])}
cfg=json.loads((point/'manifest.json').read_text())
for f in ['deposit_events.csv','deposit_steps.csv','deposit_entry.csv']:
    assert sha256(point/f)==cfg['output_sha256'][f]
inputs={}
for field,d in [(75,point),(750,reduced/'assembly/events/Xe-10bar')]:
    ref=pd.read_csv(d/'phase2-response.csv').set_index('event_id')
    s=json.loads((d/'response-summary.json').read_text())
    assert sha256(d/'phase2-response.csv')==s['output_sha256'] and s['layout_sha256']==layout['sha256']
    inputs[field]=(s,ref)
assert inputs[75][0]['diffusion_seed']==inputs[750][0]['diffusion_seed']
ids=inputs[75][1].query('entry_keV==entry_keV and primary>=0').index
assert ids.equals(inputs[750][1].query('entry_keV==entry_keV and primary>=0').index)
def analyze(i):
    rows=[]
    for field,(s,ref) in inputs.items():
        r=ref.loc[i]
        q=np.zeros(len(names),dtype=int)
        if r.primary>0:
            resp,_=respond_event(events[i],steps[i],layout,s['diffusion_seed'],64000014,s['ct_mm_sqrt_cm'],22,
                                 batch_assignment=True,record_channel_counts=True)
            q=resp['channel_counts'][mask]
            assert (q>0).sum()==r.M_hit and abs(q.sum()/r.primary-r.readable_fraction)<1e-12
        rows.append([i,field,int(r.primary),*q])
    return rows
if __name__=='__main__':
    with ProcessPoolExecutor(7) as p:
        rows=[r for pair in p.map(analyze,ids,chunksize=4) for r in pair]
    pd.DataFrame(rows,columns=['event','field','primary',*names]).to_csv(output/'event-charges.csv.gz',index=False)
    print('Verified paired events:',len(ids),flush=True)
