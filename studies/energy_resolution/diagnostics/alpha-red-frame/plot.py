import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Polygon
from matplotlib.lines import Line2D
r=Path(sys.argv[1]); layout=json.loads(Path(sys.argv[2]).read_text())
eff=pd.read_csv(r/'efficiency.csv')
fw=pd.read_csv(r/'fwhm.csv')
mask=pd.read_csv(r/'channels.csv').set_index('channel')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(6.4,5.7),layout='constrained')
for c in layout['cells']:
    yes=mask.loc[c['channel'],'red_frame']; active=c['readable']
    ax.add_patch(Polygon(c['vertices_mm'],fc='#92d4c3' if yes else '#e1eaf0' if active else 'white',ec='#9eafb3',lw=.5))
    if yes: ax.text(*c['center_mm'],c['channel'].replace('ADC','').replace('-IN','/'),ha='center',va='center',fontsize=7)
v=(np.array([[280,264],[416,189],[662,632],[527,708],[280,264]])-[472,443])/[5.1,-5.1]
ax.plot(*v.T,c='#c52e22',lw=1.8)
ax.autoscale();ax.set_aspect('equal');ax.set(xlabel='x (mm)',ylabel='y (mm)',title='Red frame: 25 of 49 readable pads')
fig.savefig(r/'mask.png',dpi=160);plt.close(fig)
gasnames=['Ne','Ar','Xe']
pressures=[.5,1,2,5,10]
fields=['E','EoverP']
def page(source,enc):
    fig,axs=plt.subplots(3,3,figsize=(10.4,8.3),sharex=True)
    fig.subplots_adjust(top=.82,bottom=.09,left=.105,right=.98,wspace=.19,hspace=.18)
    fig.suptitle(('Actual source assembly' if source=='assembly' else '5.486 MeV at bore exit')+f'   ·   ENC {enc} e⁻ RMS',x=.105,ha='left',fontsize=17,weight='bold')
    for col,gas in enumerate(gasnames):
        axs[0,col].set_title(gas,weight='bold')
        for i,setting in enumerate(fields):
            sub=eff.query('scenario==@source and gas==@gas and setting==@setting').sort_values('bar')
            f=fw.query('scenario==@source and gas==@gas and setting==@setting and enc==@enc').sort_values('bar')
            color=['#166887','#c35922'][i]; marker=['o','s'][i];style=dict(color=color,marker=marker,ms=4,lw=1.6)
            a=sub[sub.selection=='any25']
            axs[0,col].plot(a.bar,100*a.median_charge_fraction,**style)
            for sel,ls in [('share99','-'),('share9999','--')]:
                a=sub[sub.selection==sel];axs[1,col].plot(a.bar,a.percent_of_49,ls=ls,**style)
            for sel,ls in [('any25','-'),('base49','--')]:
                a=f[f.selection==sel];axs[2,col].plot(a.bar,a.R_pct,ls=ls,**style)
        for ax in axs[:,col]:
            ax.set_xscale('log'); ax.set_xticks(pressures,['0.5','1','2','5','10'])
            ax.tick_params(axis='x',which='minor',bottom=False);ax.grid(axis='y',alpha=.2)
        axs[0,col].set_ylim(62,102);axs[1,col].set_ylim(-5,105)
        axs[2,col].set_yscale('log');axs[2,col].set_ylim(.1,108);axs[2,col].set_xlabel('Pressure (bar)')
    axs[0,0].set_ylabel('Median charge in frame\n(% of 49-pad charge)')
    axs[1,0].set_ylabel('Events retained (%)\nsolid ≥99%, dashed ≥99.99%')
    axs[2,0].set_ylabel('FWHM / peak (%)\nsolid 25 pads, dashed 49')
    fig.legend([Line2D([],[],color=c,marker=m) for c,m in [('#166887','o'),('#c35922','s')]],['75 V/cm','75 V/(cm·bar)'],loc='upper left',bbox_to_anchor=(.10,.94),ncol=2,frameon=False)
    fig.text(.106,.02,'Widths use all positive-signal events. Retention is relative to the original 49-pad spectra.',fontsize=9)
    return fig
with PdfPages(r/'red-frame-comparison.pdf') as pdf:
    for source in ('assembly','exit_5486'):
        for enc in (30,0,78):
            fig=page(source,enc);pdf.savefig(fig)
            if enc==30: fig.savefig(r/f'{source}-enc30.png',dpi=150)
            plt.close(fig)
