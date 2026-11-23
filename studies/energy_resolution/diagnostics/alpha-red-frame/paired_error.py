import sys
from pathlib import Path
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from studies.energy_resolution.tools.summarize_phase2_alpha import peak
from studies.energy_resolution.tools.phase2_alpha_response import W
root=Path(sys.argv[1])
def batch(arg):
    gas,bar,s,seed=arg
    g=pd.read_csv(root/'events-threshold'/f'assembly-{gas}-{bar}bar.csv.gz').query('setting==@s and q49>0')
    u,v=g[['q49','qroi']].to_numpy().T
    w=W[gas]/1000
    def width(q,k):
        return peak(q*w,np.full(len(q),30*w*np.sqrt(k)))[0]['R_pct']
    rng=np.random.default_rng(seed)
    rows=[]
    for _ in range(10):
        i=rng.integers(0,len(u),len(u)); lo,hi=u[i],v[i]
        x=width(lo,49); y=width(hi,25)
        rows.append((gas,bar,s,y-x,width(hi[hi*10000>=lo*9999],25)-y if gas=='Ne' else np.nan))
    return rows
if __name__=='__main__':
    jobs=[(*v,3001+seed) for v in [('Ar','0.5','E'),('Ne','10','EoverP'),('Xe','10','EoverP')] for seed in range(20)]
    with ProcessPoolExecutor(10) as pool: rows=[r for batchrows in pool.map(batch,jobs) for r in batchrows]
    df=pd.DataFrame(rows,columns=['gas','bar','setting','sum25_minus49_pp','cut9999_minus_all25_pp'])
    df.groupby(['gas','bar','setting']).quantile([.025,.975]).to_csv(root/'report/paired-bootstrap.csv')
