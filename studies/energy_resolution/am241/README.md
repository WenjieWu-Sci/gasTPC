# Am-241 alpha-source transport

See the [1.1 bar paper collimator study](paper-ne1100.md) for the optional
paper geometry, configuration and measured simulation peak widths.

Build the optional `am241-study` CMake target in the gasTPC checkout. It uses the existing detector and EM option 4 physics with Geant4 radioactive decay and atomic relaxation. Configure the runtime datasets for the Geant4 version, including `G4RADIOACTIVEDATA`, `G4LEVELGAMMADATA`, `G4LEDATA` and `G4ENSDFSTATEDATA`. The source reads the archived cathode-bore configuration. The electric field is zero for Geant4 tracks and the calibrated diffusion is applied offline for each field.

```text
am241-study CONFIG NEW_DIR tagged|unconditional N SEED
am241-study CONFIG NEW_DIR replay N SEED ASSEMBLY_EVENTS_CSV
python collect.py concat NEW_DIR SHARD_1 SHARD_2 ...
python collect.py exit ASSEMBLY_DIR REPLAY_DIR NEW_EXIT_DIR
python audit.py RESULT_ROOT MONO_ASSEMBLY_DIR G4_DATA_ROOT
```

The zero-thickness disk emits at the back of the perforated copper. Its surroundings including air follow the existing geometry. Source plating, backing, encapsulation, activity and additional materials require separate inputs. The event clock starts at the alpha transition. `G4AlphaDecay` supplies the kinetic energies and the excited Np-237 ion from the evaluated Am-241 decay table. Both products are transported. The subsequent Np-237 nuclear de-excitation and atomic relaxation run through the registered Geant4 process. The one-year decay time threshold suppresses long-lived ground-state Np-237 decays. The source is conditional on alpha decay, which excludes the roughly four-in-a-trillion spontaneous-fission branch.

The unconditional sample draws an isotropic direction and a uniform point on the full source disk. Tagged events draw the same joint distribution conditioned on an unscattered ray passing through both elliptical aperture faces. For a flush disk enclosing the rear ellipse, two uniform face points followed by acceptance proportional to the axial plane separation divided by their separation cubed implement the solid-angle Jacobian. Both the alpha and daughter recoil take opposite directions under this conditioning. Actual alpha entry is then recorded from transport. Each population has unit weights and its own denominator. Only the unconditional sample measures absolute source efficiencies.

The exit control starts each entered alpha at its paired assembly first-entry position and direction with its branch-specific birth kinetic energy. Outward starts use the historical 1 nm gas-side offset. It preserves all non-alpha-family steps from the same assembly decay, including in events without an entered alpha. The exit alpha family contains descendants of the relaunched alpha. The event ID identifies a physical decay within either the tagged or unconditional population.

- `events.csv` contains every decay, its alpha birth energy, source point, initial direction, daughter excitation and first active-gas entry. Entry values are zero when `entered=0`.
- `emissions.csv` records all primary and radioactive-process tracks. The official creator-model IDs distinguish nuclear IT photons and conversion electrons from atomic-relaxation photons and electrons. Atomic electrons include Geant4's residual shell-energy electron. Recoil rows include the initial daughter and daughter tracks after transitions. The exit file gives the original correlated source inventory.
- `steps.csv` records every positive total-energy deposit in the active gas at its pre-step position. `alpha` and `nuclear_gamma` include all ordinary descendants, including interactions in other materials whose secondaries subsequently enter the gas. `other` includes conversion and atomic-relaxation radiation, and `recoil` follows the daughter and its ordinary descendants. A new radioactive emission starts its own family. Total-deposit conversion matches the existing monoenergetic alpha pad reference.
- `source-audit/alpha-branches.csv` reports all branches in the installed decay table, including finite-sample zeros. The JSON records source moments, incoming phase-space comparisons, recoil kinematics, photon and electron counts, evaluated photon-yield checks, seeds and source data hashes.

Source evaluation and model references are the [LNHB Am-241 tables](https://www.lnhb.fr/nuclides/Am-241_tables.pdf) and the [Geant4 radioactive decay reference](https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/hadronic/Radioactive/radDecay.html).

## Seven-pad row scan

`row-scan.json` specifies the collimator material, thickness and bore diameter,
absolute gas pressure, two offline drift fields, ENC and the signal channels.
`run_row_scan.py` makes immutable per-case input files in a new output root.
The bore exit is anchored in the gas-side plane, 1 mm inside the selected pad
from its shared edge; the rear face is recomputed from thickness and angle.
Pb, Cu and paper are supported (`paper_density_g_cm3` is required for paper).
The 96 mm drift length is measured between the active surfaces, not the outer
plate faces. `transport.complete` certifies event-file accounting, not physics.

Use the pinned Geant4/source-data runtime of the historical paper study for
comparison. Example from the repository root once `am241-study` is built:

```text
python studies/energy_resolution/am241/run_row_scan.py NEW_OUTPUT --binary build/am241-study --events 300 --pilot
python -m studies.energy_resolution.am241.analyze_row_scan NEW_OUTPUT DATA_ROOT MATCHED_TRANSPORT_TABLE
```

`tagged` means ray-conditioned emission, not absolute source acceptance. The
angle is the signed XY angle from the bore axis to the primary alpha's
entry-to-in-gas-stop chord. Escapes and unresolved endpoints do not have a
stop angle. `along_row` requires the stopped trajectory to stay within the
signal-row union (including both first pads), with positive net advance.
`row_pads_crossed` also records the reach of shorter tracks without requiring
that every pad be reached. The spectra currently use all prompt families from
the same tagged decay event; the mono-alpha and bore-exit controls are separate.

`M` counts signal pads strictly above 5×ENC after independent Gaussian noise.
Any side/endpoint veto pad strictly above the same threshold rejects the event;
`M=0` does not enter the spectrum. A zero-ENC event hits a pad only with positive
collected charge. `multiplicity=0` in `metrics.csv` denotes the aggregate of
accepted M=1…7, not the no-hit population (reported as `m_zero`). `truth` is the
historical truth threshold plus subsequent noise; `threshold` suppresses noise;
`noise` freezes the hit/veto mask at positive truth charge. The peak fit is local
around the modal feature and does not by itself identify the full-energy peak.
Sparse/unsupported fits are blank. Two field responses and all ENC values share
transport events, with paired noise draws and aggregate event-bootstrap indices.

The offline response consumes exact-pressure, exact-field Ne/CO₂ transport
points at 293.15 K, B=0. `tools/ne_co2_diffusion_scan.py` combines the historical
sweep with the new solver extractions and produces a Ne-only figure and CSV;
`--response-only` verifies only the exact 14 points required by pad response.
