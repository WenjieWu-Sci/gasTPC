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
