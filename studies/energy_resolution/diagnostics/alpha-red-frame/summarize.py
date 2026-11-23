import json,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from studies.energy_resolution.tools.phase2_alpha_response import W,ENC
from studies.energy_resolution.tools.summarize_phase2_alpha import peak

root,exitroot,ep=map(Path,sys.argv[1:])
ref={}
for field,d in [('E',exitroot),('EoverP',ep/'exit_5486')]:
    t=pd.read_csv(d/'report/alpha-exit-comparison.csv')
    ref[field]=t.query('selection=="fixed49" and population=="all"').set_index(['scenario','gas','bar','enc'])
def summarize(p):
    source,gas,bstr=p.name.split('-')
    bar=float(bstr.split('bar')[0])
    w=W[gas]/1000
    d=pd.read_csv(p)
    rates=[]; widths=[]
    for setting,f in d.groupby('setting'):
        m=f.entry & f.q49.gt(0)
        ns=int(m.sum())
        sets=dict(base49=m,any25=m & f.qroi.gt(0),
                  strict=m & f.qroi.eq(f.q49),
                  veto30=m & f.qroi.gt(0) & f.outside_max.lt(30),
                  veto78=m & f.qroi.gt(0) & f.outside_max.lt(78),
                  share9999=m & (10000*f.qroi>=9999*f.q49),
                  share99=m & (100*f.qroi>=99*f.q49),
                  fullcol25=m & f.residual_full.eq(1) & (10000*f.qroi>=9999*f.primary))
        common=dict(scenario=source,gas=gas,bar=bar,setting=setting,field_V_cm=75 if setting=='E' else 75*bar)
        launched=int(ref[setting].loc[(source,gas,bar,0),'launched'])
        for sel,mask in sets.items():
            n=int(mask.sum())
            ci=binomtest(n,ns).proportion_ci(confidence_level=.95,method='wilson')
            rates.append(dict(**common,selection=sel,n=n,n49=ns,entered=int(f.entry.sum()),
                         incident_collimated=launched,percent_of_49=100*n/ns,lower95=ci.low*100,upper95=ci.high*100,
                         percent_of_entered=100*n/f.entry.sum(),percent_of_incident=100*n/launched,
                         median_charge_fraction=(f.loc[m,'qroi']/f.loc[m,'q49']).median()))
            sums=([49] if sel=='base49' else [25,49] if sel in ('strict','share9999') else [25])
            for channels in sums:
                values=f.loc[mask,'q49' if channels==49 else 'qroi'].to_numpy()*w
                for enc in ENC:
                    result,_=peak(values,np.full(len(values),w*enc*np.sqrt(channels)))
                    widths.append(dict(**common,selection=sel,channels=channels,enc=enc,n=n,**result))
                    if sel=='base49':
                        r=ref[setting].loc[(source,gas,bar,enc)]
                        assert n==r.n
                        for k in ('mode_keV','R_pct','FWHM_keV'):
                            np.testing.assert_allclose(result.get(k,np.nan),r[k],rtol=1e-6,atol=1e-6,equal_nan=True)
    return rates,widths
if __name__=='__main__':
    paths=sorted((root/'events-threshold').glob('*.csv.gz'))
    assert len(paths)==30
    with ProcessPoolExecutor(12) as pool: outcomes=list(pool.map(summarize,paths))
    for i,name in enumerate(['efficiency','fwhm']):
        f=pd.DataFrame(r for pair in outcomes for r in pair[i])
        f.to_csv(root/'report'/f'{name}.csv',index=False)
    print('verified baseline in all 180 spectra')
