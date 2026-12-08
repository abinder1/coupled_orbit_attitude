# coupled_orbit_attitude

Simulation code and derivations for coupled orbit-attitude dynamics: a
tethered three-body system in the Earth–Moon system, its measurement models,
and an iterated EKF checked against DE440 ephemeris truth.

## Layout

| Folder | Contents |
|---|---|
| `toolbox/+coa/` | Production code, in the `coa` namespace (`coa.frame.*`, `coa.orbit.*` free-body accelerations, `coa.tether.*` tether models, `coa.meas.*`, `coa.filter.*` filter propagation and updates, `coa.sim.*`, `coa.util.*`) |
| `tests/unit/` | Unit tests grouped by toolbox package, plus `experiments/` |
| `docs/derivations/` | LaTeX derivations; equation labels (`eq:...`) are referenced in code comments |
| `docs/guides/` | Markdown guides (see [Documentation](#documentation)) |
| `docs/notes/` | Research notes and correspondence |
| `experiments/tether_dynamics/` | Tether dynamics demos: the halo-orbit tether (`tetherHaloDemo`) and the spring-damper acceleration study (`tetherSpringDamperAccelDemo`) |
| `experiments/tether_filter/` | The tether filter demo, its acceleration comparison, and their configuration and plotting helpers (`+tetherFilterDemoSupport`) |
| `experiments/ephemeris_halo/` | Single-epoch halo homotopy experiments and their validation helpers |
| `data/ephemeris_halo/` | Reusable halo baseline data and coordinate/accuracy notes |
| `.archive/` | Local legacy scripts kept for reference (git-ignored, not tracked) |

## Quick start

Requires MATLAB R2024a or later.

```powershell
git clone --recurse-submodules https://github.com/abinder1/coupled_orbit_attitude.git
Set-Location coupled_orbit_attitude
matlab -batch "buildtool"
```

`buildtool` adds the repository to the path, runs Code Analyzer on
`toolbox/`, and runs every test under `tests/`; results and coverage go to
`test_results/`. Plain `buildtool test` may skip an up-to-date run; use
`buildtool clean test` to force one. The tests use synthetic ephemerides.

The filter demos need local DE440 files; configure them as described in
[the ephemeris setup guide](docs/guides/ephemeris_setup.md), then run

```powershell
matlab -batch "run(fullfile('experiments', 'tether_filter', 'tetherFilterDemo.m'))"
```

For the single-perigee halo homotopy, run
`matlab -batch "run(fullfile('experiments', 'ephemeris_halo', 'ephemerisHaloHomotopy.m'))"`.
The longer `ephemerisHaloLongBaseline.m` experiment retains eight revolutions
with two padding revolutions on each side. Both write local, Git-ignored run
folders, including independent per-patch state and physical position defects.
Their CR3BP reference stacks the corrected periodic halo one revolution at a
time, scaling velocity by the local Kepler rate; it checks one-revolution
closure instead of accumulating numerical drift across the full arc.
The long experiment saves a reference frame and an image plus patch data for
each accepted continuation attempt in `continuation-frames/`; rejected
attempts are logged but do not represent accepted trajectories. Its 1e-3
weighted cost is reported as a shape benchmark, not a validation gate.
The position defect compares both states at the propagated segment end epoch;
the existing solver-unit state infinity norm remains the continuity gate.
The homotopy uses emframe's analytic state Jacobian and the flow identity for
start-epoch sensitivity. Remove `epoch_step` from segment options restored
from older saved runs; that option is no longer accepted.

## Documentation

| Guide | Contents |
|---|---|
| [`toolbox.md`](docs/guides/toolbox.md) | Using `coa.frame`, `coa.tether`, `coa.sim`, `coa.meas` and `coa.filter`; the filter demo and its plot settings |
| [`ephemeris_setup.md`](docs/guides/ephemeris_setup.md) | The `ephem_integrator` submodule, the truth and filter frame, and DE440 configuration |
| [`pulsating_filter_math.md`](docs/guides/pulsating_filter_math.md) | Map from the pulsating-filter equations (`docs/derivations/pulsating_filter.tex`) to the code |
| [`test_report.md`](docs/guides/test_report.md) | The interactive HTML test and coverage report |
| [`developer_setup.md`](docs/guides/developer_setup.md) | Git hooks, MISS_HIT, and local checks on Windows |
| [`docs/derivations/`](docs/derivations/) | LaTeX derivations (`main.tex`) |

## Conventions

- Every implemented equation carries a `\label{eq:...}` in `docs/derivations/` and an
  `% IMPL:` comment pointing to its code; the code cites the label back.
  `grep -r "eq:name"` finds the equation, its implementation, and its tests.
- Symbols and their code names are defined in `docs/derivations/nomenclature.tex`.
- Promote exploratory code into `toolbox/` only with tests.
