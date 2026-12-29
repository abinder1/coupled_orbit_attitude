# coupled_orbit_attitude

Simulation code and derivations for coupled orbit-attitude dynamics: a tethered
three-body system in the Earth–Moon system, its measurement models, and an
iterated EKF checked against DE440 ephemeris truth.

## Layout

| Folder                           | Contents                                                                                                                                                                                                                                                                                                                                                                                                                                                                   |
| -------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `toolbox/+coa/`                  | Production code, in the `coa` namespace (`coa.frame.*`, `coa.orbit.*` free-body accelerations, `coa.tether.*` tether models, `coa.meas.*`, `coa.filter.*` filter propagation and updates, `coa.shooting.*` halo multiple shooting and continuation, `coa.sim.*`, `coa.compiled.*` integrations that MATLAB Coder can compile, `coa.util.*`, `coa.validate.*` shared input checks, `coa.figures.*` the experiment figure contract: plot modes, style, palette, run folders) |
| `tests/unit/`                    | Unit tests grouped by toolbox package, plus `experiments/`, `reference/` (tests of the reference implementations), `support/` (tests of the test tools) and `SharedToolingTest.m`                                                                                                                                                                                                                                                                                          |
| `tests/support/`                 | Shared test code by role: input fixtures in `+testInputs`, toy problems in `+toys`, tools at the top; demos may put it on the path                                                                                                                                                                                                                                                                                                                                         |
| `tests/reference/`               | Independent reference implementations the tests compare against                                                                                                                                                                                                                                                                                                                                                                                                            |
| `tests/scripts/`                 | Python tests of `scripts/html_report.py`                                                                                                                                                                                                                                                                                                                                                                                                                                   |
| `docs/derivations/`              | LaTeX derivations; equation labels (`eq:...`) are referenced in code comments                                                                                                                                                                                                                                                                                                                                                                                              |
| `docs/guides/`                   | Markdown guides (see [Documentation](#documentation))                                                                                                                                                                                                                                                                                                                                                                                                                      |
| `docs/notes/`                    | Research notes and correspondence                                                                                                                                                                                                                                                                                                                                                                                                                                          |
| `experiments/tether_dynamics/`   | Tether dynamics demos: the halo-orbit tether (`tetherHaloDemo`) and the spring-damper study (`tetherSpringDamperAccelDemo`), with helpers in `+tetherDynamicsSupport`                                                                                                                                                                                                                                                                                                      |
| `experiments/tether_filter/`     | The tether filter demo, its acceleration comparison, its process-noise calibration (`tetherNoiseCalibration`), and their configuration and plotting helpers (`+tetherFilterSupport`, with `+plots` and `+reports`)                                                                                                                                                                                                                                                         |
| `experiments/ephemeris_halo/`    | Halo homotopy runs (`ephemerisHaloHomotopy`, `ephemerisHaloLongBaseline`), single-piece checks (`haloCorrectionDemo`, `homotopySegmentDemo`, `referenceContinuityDemo`), synthetic demos (`lunarApsidesDemo`, `circularContinuationDemo`, `pseudoArclengthDemo`), helpers in `+ephemerisHaloSupport`                                                                                                                                                                       |
| `experiments/tether_quasi_halo/` | The spinning tether started on the DE440 quasi-halo, with figures of the quasi-halo, the tether motion and the center-of-mass deviation                                                                                                                                                                                                                                                                                                                                    |
| `experiments/gnss_l1/`           | GNSS noise at the Earth-Moon L1 point: `fetchGnssElements` saves CelesTrak element sets                                                                                                                                                                                                                                                                                                                                                                                    |
| `data/ephemeris_halo/`           | Reusable halo baseline data and coordinate/accuracy notes                                                                                                                                                                                                                                                                                                                                                                                                                  |
| `data/gnss_l1/`                  | Dated CelesTrak GNSS element snapshots                                                                                                                                                                                                                                                                                                                                                                                                                                     |
| `config/`                        | The DE440 config template; copy it to the Git-ignored `ephemeris-truth-config.json` ([setup](docs/guides/ephemeris_setup.md))                                                                                                                                                                                                                                                                                                                                              |
| `scripts/`                       | The HTML test report (`html_report.py`; see [`html_report.md`](docs/guides/html_report.md))                                                                                                                                                                                                                                                                                                                                                                                |
| `external/ephem_integrator/`     | The `emframe` library (Git submodule): ephemeris truth, DE440 loading and frame maps                                                                                                                                                                                                                                                                                                                                                                                       |
| `.archive/`                      | Local legacy scripts kept for reference (git-ignored, not tracked)                                                                                                                                                                                                                                                                                                                                                                                                         |

## Quick start

Requires MATLAB R2024a or later.

```powershell
git clone --recurse-submodules https://github.com/abinder1/coupled_orbit_attitude.git
Set-Location coupled_orbit_attitude
matlab -batch "buildtool"
```

`buildtool` puts `toolbox/`, `tests/support/`, the filter experiment and the
`emframe` toolbox on the path, runs Code Analyzer on `toolbox/`, and runs every
test under `tests/`; results and coverage go to `test_results/`. Plain
`buildtool test` may skip an up-to-date run; use `buildtool clean test` to force
one. The tests use synthetic ephemerides. `buildtool quick` skips the tests
tagged `Slow`, for normal commits only (see `CLAUDE.md`).

With MATLAB Coder and a C compiler, compile the integrations once, and again
after changing toolbox code. The long demos stop until you do, where MATLAB
Coder is installed; everything else runs without it, only slower
([toolbox guide](docs/guides/toolbox.md#compiled-integrations)):

```powershell
matlab -batch "buildtool compile"
```

The filter demos need local DE440 files; configure them as described in
[the ephemeris setup guide](docs/guides/ephemeris_setup.md), then run

```powershell
matlab -batch "run(fullfile('experiments', 'tether_filter', 'tetherFilterDemo.m'))"
```

The single-perigee halo homotopy also needs DE440; the
[toolbox guide](docs/guides/toolbox.md#halo-multiple-shooting) describes it and
the longer eight-revolution baseline:

```powershell
matlab -batch "run(fullfile('experiments', 'ephemeris_halo', 'ephemerisHaloHomotopy.m'))"
```

To start the tether on that baseline at a chosen epoch and spin phase (set
`start_et` and `spin_phase_deg` in `+tetherQuasiHaloSupport/demoOptions.m`):

```powershell
matlab -batch "run(fullfile('experiments', 'tether_quasi_halo', 'tetherQuasiHaloDemo.m'))"
```

## Documentation

| Guide                                                                  | Contents                                                                                                                                       |
| ---------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------- |
| [`toolbox.md`](docs/guides/toolbox.md)                                 | Using `coa.frame`, `coa.compiled`, `coa.shooting`, `coa.tether`, `coa.sim`, `coa.meas` and `coa.filter`; the filter demo and its plot settings |
| [`ephemeris_setup.md`](docs/guides/ephemeris_setup.md)                 | The `ephem_integrator` submodule, the truth and filter frame, and DE440 configuration                                                          |
| [`ephemeris_halo_homotopy.md`](docs/guides/ephemeris_halo_homotopy.md) | Map from the halo homotopy equations (`docs/derivations/ephemeris_halo_homotopy.tex`) to the code and tests                                    |
| [`pulsating_filter_math.md`](docs/guides/pulsating_filter_math.md)     | Map from the pulsating-filter equations (`docs/derivations/pulsating_filter.tex`) to the code                                                  |
| [`html_report.md`](docs/guides/html_report.md)                         | The interactive HTML test and coverage report                                                                                                  |
| [`developer_setup.md`](docs/guides/developer_setup.md)                 | Git hooks, MISS_HIT, and local checks on Windows                                                                                               |
| [`HOOKS.md`](docs/guides/HOOKS.md)                                     | The git hooks: one-time setup and what each one checks                                                                                         |
| [`COMMIT_CHECKLIST.md`](docs/guides/COMMIT_CHECKLIST.md)               | Pre-commit and pre-push checklist                                                                                                              |
| [`docs/derivations/`](docs/derivations/)                               | LaTeX derivations (`main.tex`)                                                                                                                 |

## Conventions

- Equations, code and tests cite each other by `eq:...` label, and symbols and
  their code names are defined in `docs/derivations/nomenclature.tex`: see
  [Derivation ↔ code traceability](CLAUDE.md#derivation--code-traceability) in
  `CLAUDE.md`.
- Tests, docs and CHANGELOG rules for every change are in
  [Workflow expectations](CLAUDE.md#workflow-expectations) in `CLAUDE.md`.
