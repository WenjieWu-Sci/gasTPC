"""Validate Am-241 source yields, four-pi sampling, and the paired geometry."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ks_2samp


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def main(root, mono, geant_data):
    cfg = json.loads((root/"baseline-config.json").read_text())
    out = root/"source-audit"
    out.mkdir(exist_ok=True)
    events = pd.read_csv(root/"unconditional/assembly/events.csv")
    tagged = pd.read_csv(root/"tagged/assembly/events.csv")
    baseline = pd.read_csv(mono/"selected-entry.csv")
    n = len(events)
    np.testing.assert_array_equal(events.event_id, np.arange(n))
    dist = ((events.source_x_mm-10*cfg["gun_pos_x_cm"])**2 +
            (events.source_y_mm-10*cfg["gun_pos_y_cm"])**2)/(cfg["source_disk_diameter_mm"]/2)**2
    assert dist.min() >= 0 and dist.max() <= 1 and abs(dist.mean()-0.5) < 5/np.sqrt(12*n)
    direction = events[["initial_dx","initial_dy","initial_dz"]].to_numpy()
    np.testing.assert_allclose((direction**2).sum(axis=1),1.,atol=1e-12,rtol=0)
    assert np.abs(direction.mean(axis=0)).max()<5/np.sqrt(3*n)
    assert np.abs((direction**2).mean(axis=0)-1/3).max()<5*np.sqrt(4/(45*n))
    tagged = tagged[tagged.entered==1].iloc[:len(baseline)]
    assert len(tagged)==len(baseline)==10000
    ks = {key: float(ks_2samp(tagged[key], baseline[key]).statistic)
          for key in ["x_mm","y_mm","dir_x","dir_y","dir_z"]}
    assert max(ks.values()) < 0.04

    rdm = root/"reference/RadioactiveDecay6.1.2/z95.a241"
    branches = []
    for line in rdm.read_text().splitlines():
        word = line.split()
        if len(word)==5 and word[0]=="Alpha":
            branches.append(dict(level_keV=float(word[1]),intensity=float(word[3]),transition_Q_keV=float(word[4])))
    branches = pd.DataFrame(branches)
    assert len(branches)==24
    # The evaluated energies carry at most five decimal places in keV.
    events["excitation_keV"] = events.excitation_keV.round(5)
    f = events.groupby("excitation_keV").alpha_birth_keV.agg(["size","mean"]).reset_index()
    branches = branches.merge(f,left_on="level_keV",right_on="excitation_keV",how="left",validate="one_to_one")
    branches["observed"] = branches["size"].fillna(0).astype(int)
    assert branches.observed.sum()==n
    prob = branches.intensity/branches.intensity.sum()
    branches["expected"] = n*prob
    branches["pull_binomial"] = (branches.observed-n*prob)/np.sqrt(n*prob*(1-prob))
    assert branches.loc[branches.expected>=20,"pull_binomial"].abs().max()<5
    branches.rename(columns={"mean":"mean_birth_keV"}).drop(columns=["excitation_keV","size"]).to_csv(out/"alpha-branches.csv",index=False)

    # Independent LNHB/DDEP table 6.2 values, photons per decay.
    # The line window includes the Doppler width from in-flight decays.
    refs = {59.5409:(.3592,.0017),26.3446:(.0231,.0008)}
    windows = Counter()
    kinds = Counter()
    source_gamma_events = 0
    last_gamma_event = None
    recoil_first = np.full(n,np.nan)
    for chunk in pd.read_csv(root/"unconditional/assembly/emissions.csv",chunksize=250000,
                             usecols=["event_id","kind","energy_keV","parent"]):
        kinds.update(chunk.kind.value_counts().to_dict())
        gamma = chunk[chunk.kind=="nuclear_gamma"]
        ids = gamma.event_id.unique()
        if len(ids):
            source_gamma_events += len(ids)-int(ids[0]==last_gamma_event)
            last_gamma_event = ids[-1]
        for line in refs:
            windows[line] += int((np.abs(gamma.energy_keV-line)<0.10).sum())
        recoil = chunk[(chunk.kind=="recoil") & (chunk.parent==0)]
        recoil_first[recoil.event_id] = recoil.energy_keV
    assert len(kinds)==6 and kinds["alpha"]==n and np.isfinite(recoil_first).all()
    error = np.abs(events.alpha_birth_keV+recoil_first+events.excitation_keV-5637.82)
    assert error.max()<.03
    gamma_yields = []
    for line,(p,dp) in refs.items():
        observed = windows[line]/n
        mc = np.sqrt(observed*(1-observed)/n)
        z = (observed-p)/np.hypot(mc,dp)
        assert abs(z)<4
        gamma_yields.append(dict(line_keV=line,count=windows[line],per_decay=observed,
                                 mc_standard_error=mc,DDEP=p,DDEP_standard_error=dp,z=float(z)))
    steps = pd.read_csv(root/"unconditional/assembly/steps.csv")
    assert np.isfinite(steps.edep_keV).all() and (steps.edep_keV>0).all()
    gamma_ids = steps.loc[steps.family=="nuclear_gamma","event_id"].unique()
    output = dict(geant4="11.4.0",rdm_data="6.1.2",photon_evaporation="6.1.2",emlow="8.8",
                  four_pi_decays=n,entered=int(events.entered.sum()),unconditional_disk_mean_r2_fraction=float(dist.mean()),
                  mean_direction=direction.mean(axis=0).tolist(),mean_direction_squared=(direction**2).mean(axis=0).tolist(),
                  mono_entry_KS_D=ks,n_compared=len(tagged),RDM_alpha_branches=len(branches),
                  sampled_alpha_branches=int((branches.observed>0).sum()),birth_Q_max_abs_keV=float(error.max()),
                  nuclear_gamma_emitting_events=source_gamma_events,
                  counts_by_emission_kind=dict(kinds),gamma_line_yields=gamma_yields,
                  DDEP="https://www.lnhb.fr/nuclides/Am-241_tables.pdf",
                  nuclear_gamma_active_deposit_events=len(gamma_ids),
                  nuclear_gamma_active_deposit_events_without_alpha_entry=int((events.iloc[gamma_ids].entered==0).sum()),
                  seeds=dict(tagged=8244051,unconditional=list(range(8244052,8244057)),
                             tagged_replay=8244060,unconditional_replay=8244061),
                  sha256={str(path):digest(path) for path in [rdm,root/"reference/G4RadioactiveDecay.6.1.2.tar.gz",
                    geant_data/"PhotonEvaporation6.1.2/z93.a237", root/"baseline-config.json",
                    Path(__file__).resolve().parents[3]/"build/am241-study"]})
    (out/"source-audit.json").write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(output,indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ["root","mono","geant_data"]:
        parser.add_argument(key,type=Path)
    main(**vars(parser.parse_args()))
