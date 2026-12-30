# Ephemeris truth and setup

The filter demo uses ephemeris truth from the `emframe` library tracked as a Git
submodule at `external/ephem_integrator`. The submodule is pinned to a commit on
emframe's `main` (`git submodule status` shows which); initialize it before
running the demo. The former CR3BP-truth and fixed-scale ephemeris options were
removed; they remain at Git tag `pre-reorganization`.

## Truth and filter frame

The ephemeris truth and filter use Earth–Moon barycentric pulsating rotating
coordinates: length is scaled by the instantaneous separation, and the state
velocity is the derivative in the fixed COA solver time, as in `emframe`. The
filter model takes the separation and the frame's rotation from the ephemeris
and keeps only the Earth's and Moon's point-mass gravity, while truth retains
the full ephemeris dynamics; the Sun's tide is most of the mismatch that
remains.

Sensor predictions and all reported states, errors, and covariances are mapped
at each sample time to fixed-scale rotating coordinates. The velocity map
includes the separation-rate term. `scenario.truth_solution` itself remains in
pulsating coordinates. The filter uses the calibrated process-noise PSDs
described in the [toolbox guide](toolbox.md#tether-and-simulation). The initial
center-of-mass state is mapped numerically without a frame-rate velocity
correction. The initial tether spin is specified dimensionally as one revolution
per 55 minutes about the initial rotating-frame +z axis, converted using the
fixed time scale, and adjusted for the actual initial frame rate. The spin is an
initial condition, not a prescribed rate throughout propagation.

The configured truth window starts at ET 850243598.7593319 seconds (2026-12-11
06:45:29.576 UTC). The ephemeris force model uses all 11 supported attractors
and solar 1PN. The filter uses the Earth and Moon alone.

In an earlier 24-hour run with the former fixed-scale option and 100 Monte Carlo
runs, the ephemeris truth case was strongly inconsistent: whole-state ANEES rose
from 55.6 at the first update to 2.62e11 at the sixth (95% region approximately
16.8--19.2). This is a specific comparison, not a validated performance
guarantee. The separate matched four-hour assessment and its limitations are
documented in [`pulsating_filter.tex`](../derivations/pulsating_filter.tex)
(section `sec:pf-default-scenario-earlier`).

## First clone

```powershell
git clone --recurse-submodules https://github.com/abinder1/coupled_orbit_attitude.git
Set-Location coupled_orbit_attitude
git submodule status --recursive
```

The submodule status should show the commit recorded in this repository, which
`git ls-tree HEAD external/ephem_integrator` prints.

## Existing checkout

From the repository root, initialize or restore the pinned submodule with:

```powershell
git submodule sync --recursive
git submodule update --init --recursive
git submodule status --recursive
```

Do not run `git pull` inside `external/ephem_integrator` to change the
dependency version.

## Update ephem_integrator

To move the pin to a newer `ephem_integrator` release, check its tag out in the
submodule (its `CHANGELOG.md` lists renamed functions), run the tests, and
commit the new gitlink:

```powershell
git -C external/ephem_integrator fetch origin --tags
git -C external/ephem_integrator checkout <tag>
matlab -batch "buildtool clean test"
git add external/ephem_integrator
git commit -m "Bump ephem_integrator to <tag>"
```

Pin only commits that are reachable from a branch or tag on the
`ephem_integrator` remote, so that other clones can fetch them. If the new
commit changes an `emframe` function this repository calls, update the callers,
tests and `CHANGELOG.md` in the same commit.

## Configure local DE440 data

DE440 ASCII files are not included in either repository. Copy the tracked
template and edit its two values to point to local files:

```powershell
Copy-Item .\config\ephemeris-truth-config.example.json `
          .\config\ephemeris-truth-config.json
```

Set `EMFRAME_DE440_HEADER` to the DE440 header file and `EMFRAME_DE440_ASCII` to
its coefficient-record file. The local `config/ephemeris-truth-config.json` is
Git-ignored; do not commit it or the ephemeris data. Every experiment finds it
through `coa.sim.ephemerisConfigPath()`. A copy left at the old place,
`experiments/tether_filter/ephemeris-truth-config.json`, is no longer read: move
it to `config/`. If that file does not exist, the demos read the same two names
from environment variables instead; the file wins when both are set. The COA
unit tests use synthetic ephemerides and do not require these files. The
ephemeris-truth demo requires DE440 coverage of its configured epoch and full
propagation window.

The GNSS study in `experiments/gnss_l1/` also needs Mice and a leapseconds
kernel: add `EMFRAME_MICE_ROOT` (the Mice folder) and `EMFRAME_LSK` (for example
`naif0012.tls`) to the same file, as the template shows. Only that study reads
them ([`data/gnss_l1/README.md`](../../data/gnss_l1/README.md)).
