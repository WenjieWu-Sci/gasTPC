import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Polygon
from matplotlib.cm import ScalarMappable
from studies.energy_resolution.pilot_response import sha256

base,reduced,out=map(Path,sys.argv[1:])
rows=[]
for row in pd.read_csv(base/'report/phase2-alpha-validation.csv').query('bar==10').itertuples():
    for field, path, summary in [(75,Path(row.transport),base),(750,reduced/'transport'/f'{row.gas}-10bar-750Vcm.json',reduced/'assembly')]:
        meta=json.loads((summary/'events'/f'{row.gas}-10bar'/'response-summary.json').read_text())
        tr=json.loads(path.read_text())
        assert sha256(path)==meta['transport_sha256'] and sha256(tr['source_output'])==tr['source_output_sha256']
        ct=tr['converted']['CT_mm_per_sqrt_cm']
        assert ct==meta['ct_mm_sqrt_cm']
        rows.append(dict(gas=row.gas,E_V_cm=field,DT_cm2_s=tr['raw']['DIFTR_cm2_per_s'],
                         vd_cm_us=tr['converted']['vd_cm_per_us'],CT_mm_sqrt_cm=ct,
                         CT_stat_error=ct*meta['ct_error_pct']/100,sigma_at_13cm_mm=ct*np.sqrt(13)))
pd.DataFrame(rows).to_csv(out/'transport.csv',index=False)
d=pd.read_csv(out/'event-charges.csv.gz')
maps=[]
for f,g in d.groupby('field'):
    q=g.iloc[:,3:]
    m=pd.DataFrame(dict(channel=q.columns,frac=q.sum().values/q.to_numpy().sum(),mean_e=q.mean().values))
    m['field']=f
    maps.append(m)
summary=pd.concat(maps)
summary.to_csv(out/'readout-charge.csv',index=False)
geo=json.loads((base/'phase2-layout.json').read_text())['cells']
src=next(c for c in geo if c['channel']=='ADC5-IN3')
origin=np.array(src['center_mm'])
fig,axes=plt.subplots(1,2,figsize=(10.3,5.2),sharex=True,sharey=True)
fig.subplots_adjust(left=.085,right=.86,bottom=.21,top=.79,wspace=.15)
norm=LogNorm(vmin=1e-6,vmax=1.)
cmap=plt.get_cmap('viridis')
for ax,(field,subset) in zip(axes,summary.groupby('field')):
    frac=subset.set_index('channel').frac
    for cell in geo:
        verts=np.array(cell['vertices_mm'])-origin
        pos=np.array(cell['center_mm'])-origin
        v=frac.get(cell['channel'],0.)
        color=cmap(norm(v)) if v>0 else ('#fcfcfc' if cell['readable'] else '#ddd')
        ax.add_patch(Polygon(verts,facecolor=color,edgecolor='#9ca3a6',lw=.65))
        if v>=.01:
            ax.text(*pos,f'{100*v:.1f}%',ha='center',va='center',fontsize=9,color='black')
    ax.set(xlim=(-27,27),ylim=(-24,24),aspect='equal',xlabel='x relative to source pad (mm)')
    ax.set_title(f'{field} V/cm',loc='left',fontweight='bold')
axes[0].set_ylabel('y relative to source pad (mm)')
fig.suptitle('Where the charge lands in 10 bar Xe',x=.085,y=.96,ha='left',fontsize=17,weight='bold')
fig.text(.085,.86,'Actual source assembly   ·   Same 702 events   ·   ADC5-IN3 at (0, 0)')
bar=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.885,.24,.019,.52]))
bar.set_label('Fraction of all collected charge')
fig.text(.085,.057,'All 49 readable pads enter the normalization. White: zero charge. Gray: outside the readable mask.',fontsize=9)
for ext in ['png','pdf']:
    fig.savefig(out/f'xe10-readout-charge.{ext}',dpi=185)
