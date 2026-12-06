# ²⁴¹Am paper collimator, Ne/CO₂ at 1.1 bar (2026-12-04)

In the built-in cathode bore geometry, `paper_density_g_cm3` opts into
a cellulose (C₆H₁₀O₅) collimator. Leaving it unset retains copper. The
[archived configuration](paper-ne1100.json) uses a 0.8 mm sheet and
0.7273 g/cm³ bulk density. The mesh is idealized as transparent. Geant4
tracks use zero field; the offline 100 V/cm response uses transverse
diffusion CT = 0.237929 mm/√cm and the fixed red-frame 25-channel mask.

With no electronic noise, the assembly triplet fit gives 0.9931% FWHM
(p = 0.002 from 499 toys); the directly measured main peak gives 1.1077%.
The paired hole-exit control gives 0.2898% from a fit to its 5.486 MeV
line, or 0.3017% from direct measurement of the main peak. These are
different estimators. The assembly fit does not establish sub-1%
resolution.

| ENC per channel (e⁻ RMS) | Assembly direct peak (%) | Exit direct peak (%) |
|---:|---:|---:|
| 0 | 1.108 | 0.302 |
| 30 | 1.112 | 0.323 |
| 80 | 1.206 | 0.484 |
| 100 | 1.265 | 0.568 |
| 200 | 1.528 | 1.119 |

The scan uses a truth-charge threshold and independent channel ENC, not a
hardware trigger. Before clipping, 75.21% of assembly mono-alpha entries
put more than 40,000 e⁻ on at least one red-frame pad. For the unconditional
decay sample, 400 of 1,000,000 decays leave nuclear-gamma-family charge in
the red frame (103 in the copper comparison). Neither result is a
measurement of hardware saturation or trigger efficiency.

Evidence on `imp-ubuntu`:
`~/Data/gasTPC-energy-resolution/am241-paper-ne1100-edge-20261204/`.
See `figures/summary.json`, `electronics/metrics.csv` and the run
manifests. The archived `produce.sh`, `process.sh`, `response.py` and
`figures.py` record the original recipe and inputs; they are not an
in-place rerun interface. The original geometry patch and build remain
with the evidence. This checkout preserves copper as the default instead
of replacing it globally.

## Key insight

The exit control isolates the response from the source-assembly alpha
energy loss. Lowering ENC does not remove the broadening already present
in the assembly spectrum at zero ENC.
