# Verification report

This note records what was re-checked in the design code and the saved
results, how, and what was found. Everything here is reproducible without a
MATLAB license:

```bash
python3 -m venv .venv && .venv/bin/pip install -r verification/requirements.txt
.venv/bin/python -m pytest verification -v            # design re-check (about 15 s)
octave-cli --no-gui verification/octave/run_tests.m  # MATLAB helpers in GNU Octave
.venv/bin/python verification/scripts/make_figures.py # figures in docs/figures
```

Both run in CI (`.github/workflows/verification.yml`); the MATLAB/Simulink
tests in `tests/` run in `.github/workflows/matlab.yml`.

The numbers below are computed from the saved design,
`GTM_DesignSim/gtm_design/data/lpv_design_result.mat` (December 2022), which
`plot_dissertation.m` uses for the dissertation figures. They are not
numbers quoted from the papers.

## 1. What is checked

| Check | Method | Result |
|---|---|---|
| Scheduling grid | Read the saved `rgrid` | synthetic airspeed 60:10:120 kt x altitude 0, 5000, 10000 ft x symmetric morphing -25, -12.5, 0 % = 63 points; all rate bounds [-inf, inf] |
| Design plants | Compare the saved `Plon2/Plon5/Plat3/Plat4` with the formulas in `linearize_gtm.m` | match (normal-acceleration output, altitude kinematics about level trim, roll kinematics); trim flight-path angle within 3e-6 deg of zero at every point |
| Generalized plants | Rebuild `OLlon2/OLlat3/OLlon5/OLlat4` from the plant and the saved weights with a Python port of `sysic` | frequency responses match the saved models to 1e-5 (relative) |
| Pointwise H-infinity designs | Close each saved controller on its generalized plant; H-infinity norm by the Hamiltonian (Bruinsma-Steinbuch) algorithm | 4 x 63 closed loops stable; norms agree with the saved `gam*hinf_grid` to 1e-5 or better |
| LPV designs, frozen | Close the LPV controller evaluated at each grid point | 4 x 63 closed loops stable; every norm below the saved LPV gamma |
| LPV certificate | Evaluate the `lpvsyn` LMIs (Becker-Packard form, LPVTools v1.0 `@pss/lpvsyn.m`) with the saved constant X, Y and gamma, after porting LPVTools' plant balancing (`lpvbalance`) and orthogonalization (`orthog4syn`) | feasible at all 63 points for all four loops; infeasible with 0.9 gamma, so the check is not vacuous |
| `lpvsyn` back-off | Compare gamma with `MinGamma` | MinGamma <= gamma <= 1.2 MinGamma (the default 'BackOff' factor) |
| Mass model | `morphing_effect.m` in Octave and a Python port; independent parallel-axis formula | see 2.2 |
| Helpers | `sas2tas`/`tas2sas`, `layer1atm` (1976 US Standard Atmosphere values), `euler321` in Octave | pass |

Per loop (values from the saved file; norms recomputed):

| Loop | gamma_LPV | lpvsyn MinGamma | max frozen LPV norm | pointwise H-inf norms | LMI margins (X, Y, coupling) |
|---|---|---|---|---|---|
| Longitudinal CAS (`lon2`) | 2.1505 | 1.9387 | 1.9948 | 0.2006 - 0.2258 | -1.8e-5, -0.104, 0.048 |
| Lateral CAS (`lat3`) | 0.50003 | 0.49999 | 0.49997 | 0.5002 - 0.5022 | -3.8e-3, -1.1e-4, 0.110 |
| Longitudinal autopilot (`lon5`) | 2.2445 | 1.8750 | 1.3498 | 0.5549 - 0.6107 | -1.9e-4, -0.012, 0.183 |
| Lateral autopilot (`lat4`) | 1.0833 | 0.90955 | 0.9035 | 0.5053 - 0.5426 | -5.6e-3, -0.028, 0.070 |

The LMI margins are the largest eigenvalue of the X and Y LMIs over the grid
(must be negative) and the smallest eigenvalue of the coupling LMI (must be
positive). A feasible set certifies an induced L2 gain below gamma for any
parameter trajectory over the 63 grid points, however fast, for the design
model.

## 2. Issues found and fixed

### 2.1 Asymmetric-morphing input column of the lateral design plants

**What was wrong.** `design/linearize_gtm.m` built the third input of
`Plat3`/`Plat4` (the asymmetric morphing command eta_a, in %) as

```matlab
(latdyn.B(:,4) - latdyn.B(:,3))/2
```

where `latdyn` comes from `mfiles/linmodel.m`. With its default grouping,
`linmodel` returns the lateral model with inputs
`{'Aileron','Rudder','L Spoiler','R Spoiler'}` (linearization inputs 9-12).
In this morphing version of `gtm_design.mdl` the wing-span commands do not
use the spoiler channels: `MORPHLC`/`MORPHRC` travel in the `FlapsLOB` and
`FlapsROB` slots (linearization inputs 14 and 16), which feed the `Flaps`
aero block (morphing increment = -eta/25 times the GTM "Left Wingtip (25 %)
Off" increment, mirrored for the right wing) and the `MorphingEffects` mass
block. `linmodel` lumped those two slots into `'Flaps'`. In closed loop, the
third lateral controller output goes through the `Morphing Mixer`, which
commands eta_l = eta_s - eta_a and eta_r = eta_s + eta_a, so the matching
column is `B(:,eta_r) - B(:,eta_l)`, without the factor 1/2.

**Evidence.** `verification/tests/test_morph_input_column.py`:

1. An estimate built from the GTM aerodynamic database, the mass model, and
   rigid-body kinematics reproduces the saved Simulink spoiler derivatives
   (`latdyn`, last linearized point) to 0.1 %, which validates the estimate.
2. The saved eta_a column equals the differential-spoiler derivative
   (B_R,spoiler - B_L,spoiler)/2 at all 63 grid points (within 0.12 %).
3. The physical roll-acceleration derivative of eta_a has the **opposite
   sign** at every grid point, with a magnitude ratio between 0.40 and 4.8
   (figure below). Lengthening the right wing adds lift on the right and
   rolls the aircraft left; the saved model predicts a right roll.

![Asymmetric-morphing roll effectiveness](figures/etaa_effectiveness.png)

**Impact on the saved controllers.** Replacing the eta_a column by the
physical estimate and closing the loop with the saved lateral controllers
(as the nonlinear simulation does): all LPV and pointwise H-infinity closed
loops stay stable at all 63 points, the H-infinity norms barely change
(0.5002-0.5022 for the CAS, 0.504-0.540 for the autopilot), but the frozen
LPV norms exceed the LPV gamma: up to 0.618 (CAS, gamma 0.500) and 1.339
(autopilot, gamma 1.083). The LPV certificate therefore covered the design
model, not the real morphing channel. The heavy control weight on morphing
(`W_c_mor`, 100 times the aileron weight) and its 0.5 Hz actuator limit how
much the controllers use eta_a, which is consistent with the closed loops
staying stable.

**Fix.** `linmodel.m` keeps `'L Morph'`/`'R Morph'` as separate inputs (the
`'Flaps'` input is now the inboard pair only) and uses them in the lateral
model; `linearize_gtm.m` uses `B(:,eta_r) - B(:,eta_l)`.
`tests/LinearizationTest.m` checks the input names and the roll signs of the
corrected model in MATLAB CI.

**What it means for the published results.** The saved design in `data/`
and everything plotted from it predate this fix and are kept unchanged.
Re-running `lpv_design.m` now synthesizes new lateral controllers; section 4
gives their gamma values from a full MATLAB re-run (closed-loop simulations
of the new design have not been run).

**Sign convention.** The papers define eta_a = (eta_l - eta_r)/2; the
`Morphing Mixer` in `gtm_design.mdl` uses the opposite sign
(eta_l = eta_s - eta_a). Measured against the papers' convention, the saved
column has the right roll sign and the wrong size; measured against the
mixer, which is what the simulations fly, it has the wrong sign. Either way
the design model and the simulation disagreed. The fix follows the mixer, so
the code is consistent; the mixer itself is unchanged.

### 2.2 Body inertia counted twice in the morphing mass model

**What was wrong.** `mfiles/morphing_effect.m`, and the identical code in the
`MorphingEffectsInertia` block of `gtm_design.mdl`, split the aircraft into
left tip, right tip, and body. Forming the body inertia `Jbbar`, it removed
the tips' parallel-axis terms but not the body's own, `mb*S(rb - rcm)`, and
added `mb*S(rb - rcm)` again when moving everything to the new CG. The
returned `dinertia` was never zero, not even at eta = [0 0]: a constant
offset of +0.0042 % of Ixx, +0.025 % of Iyy, +0.020 % of Izz, +0.086 % of Ixz
and -0.25 % of the small Ixy.

**Fix.** Subtract the body's parallel-axis term when forming `Jbbar` (both
copies, kept identical). `dinertia` now equals the change in the
parallel-axis terms of the rigidly translated tips, which
`verification/octave/morphing_effect_test.m` checks against an independent
formula (the pre-fix code fails it). The offset is far below anything the
simulations resolve.

### 2.3 Tip x shift used the dihedral angle

**What was wrong.** `morphing_effect.m` (and its copy in `gtm_design.mdl`)
moved each tip by -(eta/25) [b tan(Gamma)/8, +/-b/8,
b tan(Gamma)/(8 cos(Lambda))], with dihedral Gamma = 5 deg and leading-edge
sweep Lambda = 28.43 deg. The papers move the tip along the swept wing:
the x component is b tan(Lambda)/8 (Eq. (24) of the *Sensors* 2023 paper,
Eq. (3.24) of the dissertation). The code had tan(Gamma) in x.

**Fix.** x component uses tan(Lambda) in both copies.
`verification/tests/test_morphing_effect.py` and
`verification/octave/morphing_effect_test.m` check the new geometry.

**What it means for the published results.** At full retraction of one tip
the CG moves 0.60 % MAC further forward than before. At full symmetric
retraction the fore-aft CG travel is 1.42 % MAC with the papers' equation,
against the 0.23 % MAC that both papers quote (nominal static margin
3.01 % MAC); the 0.23 % comes from the 2022 code. The saved design was
built with the 2022 code. Section 4 shows what changes when the design is
re-run.

### 2.4 Smaller fixes

- `design_lat_autopilot.m` used `TD30ms` without defining it, so it only ran
  after another design script; it now defines the same 30 ms Pade delay.
- Comments and labels: span actuator bandwidth (0.5 Hz, not 5 Hz), units of
  the morphing weight (%), output units of `Ps`, order of the ideal
  normal-acceleration model, roll angle in rad in `linearize_gtm.m`, normal
  acceleration in g in `plot_cas_lon_step.m`.

## 3. Observations left for the author

These are modeling choices or data questions, not clear-cut bugs, so the code
is unchanged:

- **Normal-acceleration output.** `linearize_gtm.m` uses
  a_z = V (A11 alpha + B1 delta_e). The kinematic relation
  a_z = V (alpha_dot - q) gives an extra V (A12 - 1) q term (the Z_q
  contribution); A12 is between 0.911 and 0.969 on the grid.
- **Wing-tip data.** The GTM "25 % wing tip off" case (-0.81 lb, CG shift
  [0.148, 0.628, 0.032] in) implies a tip CG 3.69 ft from the centerline,
  outboard of the 3.42 ft semi-span, and an indefinite tip inertia. The
  tips' own inertia cancels out of `dinertia` (they only translate), so this
  does not affect the model.
- **Between grid points.** The LPV LMIs are enforced on the 63 grid points;
  the implemented controller interpolates its state-space matrices
  multilinearly between them (LPVTools `ndLinInterp`). A certificate between
  grid points needs plant models there (a denser linearization in MATLAB).

## 4. Full re-run with the corrected code (December 2026)

`lpv_design.m` was re-run end to end (trim, linearization, H-infinity and
LPV synthesis) in MATLAB R2024b with the code after sections 2.1-2.3, by
`.github/workflows/redesign.yml`, and compared with the saved design by
`verification/matlab/summarize_redesign.m`. Two cases separate the fixes:
`tan_sweep` is the current code; `tan_dihedral` is the same code with the
2022 tip x shift (so it changes only the eta_a column and the inertia
offset).

LPV gamma (`lpvsyn`, with MinGamma in brackets) and the largest frozen norm
of the saved LPV controller on the new design plants (what the saved design
meets once the model is right):

| Loop | saved design | re-run, `tan_dihedral` | re-run, `tan_sweep` (current) | saved LPV controller on the `tan_sweep` plants |
|---|---|---|---|---|
| `lon2` | 2.1505 [1.9387] | 2.1057 [1.9363] | 2.0382 [1.9271] | 1.808 |
| `lat3` | 0.50003 [0.49999] | 0.49997 [0.49997] | 0.50000 [0.49998] | 0.707 |
| `lon5` | 2.2445 [1.8750] | 2.2414 [1.8727] | 3.9824 [3.3343] | 1.476 |
| `lat4` | 1.0833 [0.90955] | 1.0048 [0.84258] | 1.0199 [0.85647] | 1.359 |

All 4 x 63 frozen closed loops are stable in both cases, for the new LPV
controllers, the new pointwise H-infinity controllers, and the saved
controllers on the new plants. The pointwise H-infinity norms move by less
than 0.002.

- **Lateral loops.** With the corrected eta_a column the re-designed LPV
  controllers meet their gamma (largest frozen norm 0.500 for `lat3`, 0.874
  for `lat4`), while the saved ones exceed it (0.707 against 0.500; 1.359
  against 1.083). This confirms in MATLAB the estimate of section 2.1
  (0.618 and 1.339), and the new gamma values are close to the saved ones:
  the lateral performance level of the papers is reachable with the correct
  model.
- **Longitudinal loops.** The `lon2` gamma changes by a few percent between
  runs even when the longitudinal model is practically unchanged
  (`tan_dihedral`: trim identical, inertia offset only), which is the
  run-to-run spread of `lpvsyn`. With the papers' tip geometry the trim
  moves slightly (angle of attack up to 0.05 deg, elevator up to 0.32 deg,
  throttle up to 0.32 %).
- **`lon5` gamma rises from 2.24 to 3.98, but the controller problem does
  not get that much harder.** The saved design's constant X, Y satisfy the
  `lpvsyn` LMIs on the new `lon5` plants down to gamma = 2.451 (checked with
  `verification/gtmlpv/lpvlmi.py`, as in section 1), so a gamma of 2.451 is
  attainable and the re-run's MinGamma of 3.33 is an `lpvsyn` optimization
  result, not a property of the plant. The saved autopilot on the new plants
  keeps a frozen norm of 1.476, below its own gamma.
  The rise comes with the larger CG travel of section 2.3 (`tan_dihedral`
  leaves `lon5` at 2.24). A controller with gamma 2.451 can be built from
  the saved X, Y on the new plants; that has not been done here.

What this changes in the published results: the lateral LPV guarantees of
the saved design held for the design model, not for the morphing channel as
simulated (section 2.1); a design with the correct model reaches the same
gamma level. The longitudinal gamma values move by a few percent, apart from
the `lon5` optimization result above. The papers'
statement of a 0.23 % MAC CG travel should read 1.42 % MAC with their own
tip equation (section 2.3). The simulations of the papers have not been
re-run with the new design.
