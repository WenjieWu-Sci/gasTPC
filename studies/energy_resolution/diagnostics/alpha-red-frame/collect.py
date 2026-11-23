from concurrent.futures import ProcessPoolExecutor
import csv,ctypes,json,sys
from itertools import groupby
from pathlib import Path
import numpy as np
import pandas as pd
from studies.energy_resolution.response import _event_rng
from studies.energy_resolution.pilot_response import sha256

base,exitroot,ep,out=map(Path,sys.argv[1:])
lp=base/'phase2-layout.json'
cells=json.loads(lp.read_text())['cells']
xy=np.array([c['center_mm'] for c in cells])
qr=np.array([[c['lattice_q'],c['lattice_r']] for c in cells])
offset=xy-qr@np.array([[12,0],[6,6*np.sqrt(3)]])
np.testing.assert_allclose(offset-offset[0],0,atol=1.e-10)
origin=offset[0]
grid=np.zeros((64,64),'i')
grid[qr[:,1]+32,qr[:,0]+32]=np.arange(len(cells))+1
mask=np.array([c['readable'] for c in cells])
corners=np.array([[280,264],[416,189],[662,632],[527,708]])
px=xy*[5.1,-5.1]+[472,443]
deltas=[]
for start,end in zip(corners,np.roll(corners,-1,axis=0)):
    u=end-start
    deltas.append((u[0]*(px[:,1]-start[1])-u[1]*(px[:,0]-start[0]))/np.linalg.norm(u))
dist=np.min(deltas,axis=0)
roi=dist>0
assert roi.sum()==25 and mask[roi].all()
assert [c["channel"] for c,d in zip(cells,dist) if abs(d)<5] == ["ADC7-IN15"]
pd.DataFrame(dict(channel=[c['channel'] for c in cells],x_mm=xy[:,0],y_mm=xy[:,1],readable=mask,red_frame=roi)).to_csv(out/'report/channels.csv',index=False)
lib=ctypes.CDLL(str(out/'count.so'))
fn=lib.count_cloud
array=np.ctypeslib.ndpointer
fn.argtypes=[array('float64',flags='C_CONTIGUOUS'),ctypes.c_int,*[ctypes.c_double]*4,array('int32',flags='C_CONTIGUOUS'),array('int32',flags='C_CONTIGUOUS')]
fn.restype=None

def collect(task):
    scenario,name=task
    point=(base if scenario=='assembly' else exitroot)/'events'/name
    refs=[]
    for folder in (point,ep/scenario/'events'/name):
        meta=json.loads((folder/'response-summary.json').read_text())
        assert sha256(lp)==meta['layout_sha256'] and sha256(folder/'phase2-response.csv')==meta['output_sha256']
        refs.append((meta,pd.read_csv(folder/'phase2-response.csv').set_index('event_id')))
    m0,r0=refs[0]
    m1,r1=refs[1]
    assert m0['diffusion_seed']==m1['diffusion_seed']
    assert r0[['entry_keV','primary','residual_full']].equals(r1[['entry_keV','primary','residual_full']])
    n=len(r0)
    mapping=np.arange(n) if scenario=='assembly' else pd.read_csv(point/'source-event-map.csv').set_index('replay_event').loc[np.arange(n),'assembly_event'].to_numpy()
    charge=np.zeros((n,2,4),dtype=int)
    ctl=np.array([m['ct_mm_sqrt_cm'] for m,_ in refs])
    with (point/'deposit_steps.csv').open() as f:
        for eid,steps in groupby(csv.DictReader(f),key=lambda s:int(s['eventID'])):
            evt=r0.loc[eid]
            if pd.isna(evt.entry_keV) or evt.primary<=0:continue
            rng=_event_rng(m0['diffusion_seed'],str(mapping[eid]),'diffusion')
            counts=np.zeros((2,100),'i')
            for row in steps:
                nstep=int(row['n_e'])
                if nstep<=0:continue
                z=rng.standard_normal((nstep,2))
                s=ctl*np.sqrt(float(row['drift_cm']))
                fn(z,nstep,float(row['x_mm'])-origin[0],float(row['y_mm'])-origin[1],s[0],s[1],grid,counts)
            pads=counts[:,1:len(cells)+1]
            charge[eid,:,0]=pads[:,mask].sum(1)
            charge[eid,:,1]=pads[:,roi].sum(1)
            charge[eid,:,2]=(pads[:,mask]>0).sum(1)
            charge[eid,:,3]=pads[:,mask & ~roi].max(1)
    rows=[]
    for j,(m,r) in enumerate(refs):
        valid=r.entry_keV.notna() & r.primary.gt(0)
        q49,qroi,occ,outside_max=charge[:,j].T
        np.testing.assert_array_equal(q49[valid],(r.primary*r.readable_fraction)[valid].round())
        np.testing.assert_array_equal(occ[valid],r.M_hit[valid])
        rows.append(pd.DataFrame(dict(event_id=r.index,source_id=mapping,setting=['E','EoverP'][j],primary=r.primary,
                    entry=r.entry_keV.notna(),residual_full=r.residual_full,q49=q49,qroi=qroi,outside_max=outside_max)))
    pd.concat(rows).to_csv(out/'events-threshold'/f'{scenario}-{name}.csv.gz',index=False)
    print(scenario,name,flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(12) as pool:
        list(pool.map(collect,[(s,p.name) for p in sorted((base/'events').glob('*bar')) for s in ('assembly','exit_5486')]))
