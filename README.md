# gasTPC – Geant4 Gas Time Projection Chamber Simulation

A complete C++17 Geant4 simulation of a cylindrical gas TPC supporting
**Ar**, **Xe**, **SF6**, and **SeF6** fill gases.

## Research studies

- [Energy-resolution study](studies/energy_resolution/README.md):
  scientific plan and stage-gated execution status (not validated results).

## Features

| Feature | Details |
|---------|---------|
| Geometry | Built-in C++ cylinder **or** external GDML file |
| Gas model | W-value · Fano-factor fluctuations · electron attachment |
| EM physics | `G4EmStandardPhysics_option4` (best accuracy for gas) |
| Electric field | Configurable uniform field (V/cm) on drift volume |
| Output | ROOT `TTree` (optional) or plain CSV summary |
| Configuration | Simple flat JSON files – no external JSON library |

## Project Structure

```
CMakeLists.txt
include/          – C++ header files
src/              – C++ source files (+ main.cc)
macros/           – Geant4 macro scripts
config/           – JSON configuration files
gdml/             – GDML geometry file
```

## Requirements

| Dependency | Version | Notes |
|------------|---------|-------|
| CMake      | ≥ 3.16  | |
| Geant4     | ≥ 10.7  | built with `gdml`, `ui_all`, `vis_all` |
| ROOT       | ≥ 6.x   | **optional** – enables TTree output |
| C++        | 17      | |

## Build

```bash
mkdir build && cd build
cmake .. -DGeant4_DIR=/path/to/geant4/lib/cmake/Geant4
make -j$(nproc)
```

With ROOT:
```bash
cmake .. -DGeant4_DIR=... -DROOT_DIR=/path/to/root
```

## Run

```bash
# Interactive (visualisation)
./gasTPC

# Batch – built-in geometry, 100 × 662 keV gammas in Xe
./gasTPC macros/run_builtin.mac

# Batch – GDML geometry (set geometry_mode="gdml" in config/detector.json first)
./gasTPC macros/run_gdml.mac

# Custom config
./gasTPC --config /path/to/detector.json macros/run_builtin.mac
```

## Configuration

Edit `config/detector.json` before building or running:

```json
{
    "geometry_mode"       : "builtin",
    "gdml_file"           : "gdml/simple_tpc.gdml",
    "gas"                 : "Xe",
    "tpc_radius_cm"       : 10.0,
    "tpc_length_cm"       : 20.0,
    "anode_thickness_cm"  : 0.1,
    "cathode_thickness_cm": 0.1,
    "output_file"         : "output",
    "particle"            : "gamma",
    "energy_keV"          : 662.0
}
```

`config/field.json` controls the drift field:
```json
{ "field_strength_V_per_cm": 500.0 }
```

### Effective ionization configuration

At startup, files merge in order: `config/gas.json`, `config/field.json`, then
the detector file selected by `--config` (default `config/detector.json`).
`gas` selects the material/model, defaulting to Xe; `gas_name` is only a
same-file scope tag for W/F, not an alias for the gas selector.
W/F start from the selected gas's factory values. Each matching or unscoped
layer may override `w_value_eV` and `fano_factor` independently; later values win.
A layer tagged for another gas is ignored for W/F and reported, so bundled
Xe values cannot override Ar/SF6/SeF6. Conflicting same-file `gas`/`gas_name`
or any unknown gas name fails startup before Geant4 initialization.

W must be finite and positive; F must be finite and nonnegative (the existing
Gaussian model has no upper F bound). Explicit invalid values fail even in
overridden/inapplicable layers; they never silently fall back. Numeric strings
remain accepted for compatibility. The existing parser is line-oriented flat
JSON (one key per line), not a full JSON validator; missing files retain the
existing warning/default behavior.
The returned `GasProperties`, passed to `IonizationModel`, and startup report
are the effective W/F authority; the generic config map retains the raw merge.
The report prints the selected gas and each effective W/F value with its source.
Only W/F overrides are enabled here: attachment/drift/diffusion remain factory
values, not validated study transport inputs. Ar/Xe baseline provenance is in
[the adopted reference](studies/energy_resolution/references/transport.md).
SF6/SeF6 defaults are unchanged; old Ar/Xe W/F can be requested explicitly,
but are not uncertainty bounds on the adopted baseline.

### Reproducible random streams

`random_seed` remains the Geant4/root seed, default 12345, with legal range
**1..2147483647** (portable positive signed-31-bit input; zero is not an automatic seed).
Optional `ionization_seed` has range **0..4294967295** for a private `std::mt19937`.
Both final merged keys require decimal integer digits, optionally quoted; signs,
fractions, exponents, whitespace inside quoted values and out-of-range inputs fail.
They are parsed as integers, never through `GetDouble`.
Without `ionization_seed`, `splitmix64-v1-low32(root)` performs one unsigned
64-bit SplitMix64 step and takes the low 32 bits; constants/shift order are fixed in
[RandomSeeds.cc](src/RandomSeeds.cc). For root 12345 the ionization seed is 2849051040;
root 42 gives 803958421. An explicit ionization seed bypasses derivation.

Main seeds Geant4 once before user-action construction, then prints root/source,
actual Geant4 seed/engine and actual ionization seed/engine/derivation identity.
C++ callers must pass the ionization seed to `IonizationModel(gas, seed)`.
Fano and attachment consume that private stream in call order, independent of
Geant4. A model continues its state across calls/runs; reconstruction resets it.
Repeatability requires the same binary, standard library/math environment,
effective gas parameters and ordered inputs; Geant4 replay also needs identical
runtime/configuration. Do not override the RNG through macros/UI mid-run.
`normal_distribution` and `binomial_distribution` are not promised bit-identical
across platforms/libraries. Sequence checks do not validate Fano moments or small-step bias.

### Focused parameter tests

From the repository root, with `TEST_DIR` set to a new writable test directory:

```bash
g++ -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude \
  tests/test_gas_configuration.cc src/ConfigManager.cc src/GasProperties.cc \
  src/GasConfiguration.cc src/IonizationModel.cc -o "$TEST_DIR/test_gas_configuration"
"$TEST_DIR/test_gas_configuration" "$TEST_DIR/fixtures" "$PWD"
```

This uses no Geant4/ROOT and generates no Geant4 events.

The seed/ionization sequence test is also pure C++:

```bash
g++ -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude \
  tests/test_ionization_seeds.cc src/RandomSeeds.cc src/ConfigManager.cc \
  src/GasProperties.cc src/IonizationModel.cc -o "$TEST_DIR/test_ionization_seeds"
"$TEST_DIR/test_ionization_seeds" "$TEST_DIR/seed-fixtures"
```

## Gas Parameters

| Gas  | W-value (eV) | Fano | Attachment (cm⁻¹) | v_drift (cm/µs) |
|------|-------------|------|-------------------|-----------------|
| Ar   | 26.4        | 0.16 | 0.00              | 1.6             |
| Xe   | 22.0        | 0.15 | 0.00              | 2.0             |
| SF6  | 34.0        | 0.57 | 0.05              | 0.1             |
| SeF6 | 33.0        | 0.55 | 0.03              | 0.2             |


### Nominal ideal EOS and anode drift coordinate

For Ar/Xe, the built-in material uses absolute pressure, T=293.15 K and the
nominal Z=1 ideal EOS (`rho=P*M/(Z*R*T)`), not STP density scaled by pressure.
The adopted molar masses are 39.948/131.293 g/mol. This is not a real-gas EOS
validation. The same material is assigned to a GDML `DriftRegion`.

For the built-in cylinder, the gas-side surfaces are
`z_c=-L/2+cathode_thickness` and `z_a=+L/2-anode_thickness`;
`L_active=L-anode_thickness-cathode_thickness` and `drift_cm=z_a-z_hit_cm`.
Hits must satisfy `0<=drift_cm<=L_active`; invalid coordinates fail rather than
being clamped. GDML requires explicit world-Z `cathode_active_z_cm` and
`anode_active_z_cm`; missing or invalid values are rejected instead of using
unrelated cylindrical defaults. A same-name pre-existing ArGas/XeGas must also match
Z, A, density, temperature and pressure (within at most four literal nextafter steps);
otherwise it is rejected rather than silently overriding the approved EOS. Different-name
legacy materials remain supported. Legacy studies that used -Z as the readout
plane have not been migrated or revalidated.


### Cathode-centred hemispherical source

For a single alpha/electron, select `source_mode=cathode_hemisphere` and set an
explicit `source_epsilon_mm` strictly inside the active gas length. The source
is `(0,0,z_c+epsilon_mm)`, where `z_c` comes from the shared active-geometry
configuration. The direction is `cos(theta_z)~U(0,1)` and `phi~U(0,2*pi)` with
`theta_z` measured from +Z (no Lambert weighting or hidden grazing-angle cut).
The implementation draws mu before phi for deterministic ordering. Missing or
invalid epsilon and unknown source modes fail; fixed/cone/slit remain available.
See [the S3-1 report](studies/energy_resolution/diagnostics/s3-1-cathode-hemisphere.md).
For double beta, `source_mode=bb0nu` additionally requires `bb_isotope=Xe136` or `Se82`;
full candidate histories are written to `*_bb_candidates.csv`, while every primary is
recorded in `*_primaries.csv` and `primary_count` is appended to events. Rejected
candidates have a null event ID. ROOT gains matching primary branches. See [S3-2](studies/energy_resolution/diagnostics/s3-2-double-beta.md).

## Output

With ROOT: `output.root` containing a `tpc` TTree with per-hit branches
`eventID`, `nHits`, `posX/Y/Z` (mm), `edep` (keV), `time` (ns),
`trackID`, `pdg`, `nElectrons` (surviving), and `drift_cm`. New per-hit `niel` and `eion`
(keV) and `nPrimaryElectrons` are appended; event totals are available as
`edepTotal_keV`, `nielTotal_keV`, `eionTotal_keV`, `nPrimaryElectronsTotal`,
`nSurvivingElectronsTotal`. Existing branches are not redefined.

Without ROOT: `output_summary.csv` with aggregate run statistics.
The step CSV preserves its old prefix `eventID,trackID,pdg,x_mm,y_mm,z_mm,edep_keV,n_e,creator`
and appends `niel_keV,eion_keV,n_e_primary,drift_cm`; `n_e` remains surviving.
The event CSV preserves its old prefix and appends
`niel_total_keV,eion_total_keV,n_e_primary_total,n_e_surviving_total`.
`edep_keV`/`edep_total_keV` remain total deposits; NIEL is a subcomponent,
and Eion is total minus NIEL. Pure-NIEL deposits remain as zero-Eion rows.
Summary adds `TotalPrimaryElectrons`, `TotalEdep_keV`, `TotalNIEL_keV`, and
`TotalEion_keV`. See [the S2d-1 schema report](studies/energy_resolution/diagnostics/s2d1-energy-schema.md).

## License

See [LICENSE](LICENSE).