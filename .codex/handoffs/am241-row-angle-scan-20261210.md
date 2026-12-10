# Am-241 row bore-angle scan — handoff
Updated: 2026-12-11 · Status: READY-FOR-REVIEW

## Agreement

Scan the same lead collimator thicknesses, bore diameters and pressures as the
first tagged study, now independently for bore elevations 30 and 45 degrees
from the cathode plane (same XY exit anchor and azimuth). Run 10,000 tagged
emissions per geometry (not 10,000 confirmed entries); record any failed entry.
336 geometries, then 672 readouts at the existing 50/100 V/cm. Same seven sum
pads, 18 veto pads and strict measured >5×ENC for main response. Reuse the
validated Magboltz table. The initial run did not change prior results. On 2026-12-11 the user authorized branch publication/merge and task-local intermediate cleanup after retention checks.

## Execution and validation

Authoritative workspace on imp-ubuntu:
A temporary worktree under
`~/Data/gasTPC-energy-resolution/am241-row-scan-20261210/` was used on
branch `codex/am241-row-scan`, based on `ef96810`; code commit `0b6d1dc`
contains the submitted implementation. Results remain in that parent directory
after the worktree is removed. Raw count slot 0
is outside; slots 1–98 map to ordered channel names. The original run's
channel-labelled products are invalid (see `diagnostics/channel-index-audit`
in the output root). New analyzer corrects that mapping and confines automatic
alpha peak candidates to the high-energy range. Five focused tests passed.

The staged batch runs an 18-point × 100 tagged-event pilot across both angles,
with analyzer and accounting checks, before the full grid. Look at sibling
`angle-pilot-*` and `angle-grid-*` logs. The new output root `angle-grid` is
separate from `grid`. Keep transport/pads, event tables, configs, and dropped
peak fits; estimated raw evidence about 0.55 TB vs 1.5 TB available at launch.
The two-angle pilot and full-grid accounting checks passed. Selected
high-energy peak quality still requires scientific review before using a
ranking as a hardware optimum.

### Full-grid checkpoint

336 transport and analysis cases completed; 3,360,000 tagged emissions and
3,341,136 active-gas entries (30° 1,666,721; 45° 1,674,415). The 107,520
metric rows passed uniqueness and exact multiplicity closure. The pilot
passed both axial-length checks. Per-case response tables exist for 672 field
responses. This verifies accounting, not individual high-energy peak quality.
The queued postprocessors `pooled-hit-charge/draw.py` and
`working-point-selection/rank.py` consume these completed outputs. The latter
applies the primary 70k all-98-pad range with the 40/50/60k controls and measured
5×ENC for both signal and veto. Verify selected peak fits before conclusions.

### Completion and publication gate

The corrected mapping and high-energy peak candidate checks are part of the
submitted code. Five focused Python tests passed; the original 20-event paper
entry/deposit CSV regression remained byte-identical. The full-grid evidence
and presentation outputs live outside Git in the parent result directory.
The remaining review gate is PR scope/build verification. Result-side ranking,
plotting and recovery scripts intentionally remain outside the repository.
