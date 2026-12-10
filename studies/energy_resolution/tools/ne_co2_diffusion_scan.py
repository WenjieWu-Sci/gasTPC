"""Merge validated Ne/CO2 solver extractions and replot report p8."""
import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PRESSURES = tuple(range(800,1101,50))
FIELDS = tuple(range(25,1001,25))


def merge(old, raw, out, *, response_only=False):
    fields = (50,100) if response_only else FIELDS
    historical = pd.read_csv(old)
    columns = ['gas','pressure_abs_mbar','field_V_cm','temperature_K','B_T',
               'CT_um_sqrt_cm','CT_stat_percent','stdout_sha256']
    historical = historical.loc[historical.gas.eq('Ne') & historical.pressure_abs_mbar.isin(PRESSURES)
                            & historical.field_V_cm.isin(fields),columns]
    rows = []
    for fn in sorted(raw.glob('*/*/*/transport_extract.json')):
        d = json.loads(fn.read_text())
        c, z, v, j = (d[k] for k in ('condition','raw','converted','independent_checks'))
        p,e = round(1000*c['pressure_bar']),int(c['field_V_per_cm'])
        if e not in fields:
            continue
        m = json.loads(fn.with_name('manifest.json').read_text())
        digest = hashlib.sha256(fn.with_name('stdout.log').read_bytes()).hexdigest()
        ct = z['transverse_printed_DTMN_microns_per_sqrt_cm']
        ct_check = 1e4*np.sqrt(2*z['DIFTR_cm2_per_s']/(v['vd_cm_per_us']*1e6))
        if not (c['gas']=='Ne' and c['gas_ids']==[5,12] and c['mole_percent']==[90,10]
                and m['status']=='RUN_COMPLETE' and digest==m['stdout_sha256']==d['source_output_sha256']
                and z['real_collisions']==40000000 and z['final_energy_bin_collisions']<50
                and j['finite_positive_transport'] and abs(ct_check/ct-1)<.001):
            raise ValueError(f'Invalid extraction {fn}')
        rows.append(['Ne',p,e,293.15,0,ct,j['CT_error_printed_percent'],digest])
    all_rows = pd.concat([historical,pd.DataFrame(rows,columns=columns)],ignore_index=True)
    grid = list(zip(all_rows.pressure_abs_mbar,all_rows.field_V_cm))
    if len(grid)!=len(set(grid)) or set(grid)!=set(product(PRESSURES,fields)):
        raise ValueError(f'Incomplete/duplicate Ne grid: {len(grid)}/{len(PRESSURES)*len(fields)}')
    if not all_rows.temperature_K.eq(293.15).all() or not all_rows.B_T.eq(0).all():
        raise ValueError('Unexpected temperature or B')
    all_rows = all_rows.sort_values(['pressure_abs_mbar','field_V_cm'])
    all_rows.to_csv(out/('response-transport.csv' if response_only else 'transport.csv'),index=False)
    if response_only:
        return
    fig, ax = plt.subplots(figsize=(8,4.5),layout='constrained')
    for p, sub in all_rows.groupby('pressure_abs_mbar'):
        y = sub.CT_um_sqrt_cm
        ax.errorbar(sub.field_V_cm,y,y*sub.CT_stat_percent/100,fmt='o-',ms=2.5,lw=.8,alpha=.85,label=str(p))
    for e in (50,100):
        ax.axvline(e,color='.45',ls=':',lw=.8)
    ax.set(xlabel='Drift field (V/cm)',ylabel=r'$C_T$ ($\mu$m/$\sqrt{\mathrm{cm}}$)',
           title=r'Ne/CO$_2$ (90/10) · Magboltz 11.21 · 20 °C, $B=0$')
    ax.legend(title='Absolute pressure (mbar)',ncol=4,frameon=False)
    for ext in ('pdf','png'):
        fig.savefig(out/f'transverse-diffusion-ne.{ext}',dpi=200)
    plt.close(fig)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('old','raw','out'):
        p.add_argument(name,type=Path)
    p.add_argument('--response-only',action='store_true')
    merge(**vars(p.parse_args()))
