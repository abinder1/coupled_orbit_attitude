# DE440 long halo baseline

`de440_perigee_20261224_8rev_2pad.mat` contains the continuity-polished,
epsilon-one endpoint of the single-perigee homotopy. It covers eight retained
revolutions, with two padding revolutions on each side. The retained arc starts
at lunar perigee ET/TDB `851373154.155037999` seconds past J2000.

```matlab
load(fullfile('data', 'ephemeris_halo', ...
              'de440_perigee_20261224_8rev_2pad.mat'), 'halo')
first = halo.retained_first_patch; % 3, MATLAB indexing
last = halo.retained_last_patch;   % 11
initial_et = halo.patch_et_tdb_s(first);
initial_emb_state = halo.patch_emb_j2000_km_kms(:, first);
retained_samples = halo.segment_sample_emb_j2000_km_kms(:, :, first:last-1);
```

The MAT file uses the MATLAB v7 format and contains one `halo` struct. It is
self-contained for inspecting the saved states; new propagation requires the
specified DE440 data and a compatible force model.

## Provenance

- Source run: `20261208_170053_311` of
  [`ephemerisHaloLongBaseline.m`](../../experiments/ephemeris_halo/ephemerisHaloLongBaseline.m)
  (`halo.source_run`), the 12-segment stacked-reference trial in the
  [perigee results note](../../docs/notes/ephemeris_halo_perigee_results.md).
  Its run folder is local-only.
- Code: coa `0a8f904` and emframe `fc1ef6b` (`halo.coa_revision`,
  `halo.emframe_revision`), with DE440 files `header.440` and `ascp01950.440`.
- That run's epsilon-one endpoint then had a continuity-only correction holding
  the retained-start perigee epoch fixed (`halo.correction_description`), and
  the result was saved in this layout. The script for that last step and the
  repackaging is not in the repository, so the field names here differ from the
  `data_product` that `ephemerisHaloSupport.runPerigeeHomotopy` writes (for
  example `patch_et_tdb_s` here, `patch_et` there, and per-segment samples here
  instead of its dense `dense_*` arrays).

## Fields and units

- `patch_tau`, `patch_et_tdb_s`: 1-by-13 patch epochs. ET is TDB seconds past
  J2000; solver time is `tau = (ET - origin_et_tdb_s) / time_scale_s`.
- `segment_duration_tau`: 1-by-12 durations in solver time. A segment's
  propagated end epoch is its start epoch plus its duration; this can differ
  from the next stored patch epoch by the reported epoch defect.
- `patch_pulsating`: 6-by-13 Earth-Moon barycenter-centered pulsating rotating
  states `[rho; d(rho)/d(tau)]`. Position is normalized by the instantaneous
  Earth-Moon distance, and velocity is the derivative with respect to solver
  time, **not** km/s.
- `patch_emb_j2000_km_kms`: 6-by-13 Earth-Moon barycenter-centered J2000
  inertial states, position in km and velocity in km/s.
- `segment_sample_tau`, `segment_sample_et_tdb_s`: 161-by-12 sample epochs,
  including both endpoints of each segment.
- `segment_sample_pulsating`, `segment_sample_emb_j2000_km_kms`: 6-by-161-by-12
  independently propagated segment samples, in the same respective coordinates
  and units as the patch states. Both sides of a patch are retained: the last
  sample of segment `k` need not exactly equal patch `k+1`.
- `segment_state_defect`: propagated segment-end pulsating state minus the next
  patch state, in mixed solver units. `segment_state_defect_inf`,
  `segment_position_defect_m`, and `segment_epoch_defect_tau` give one value per
  segment. Position defects use the EMB-inertial frame at the propagated segment
  end epoch; epoch defects are absolute.
- `retained_first_patch`, `retained_last_patch`: inclusive patch indices for the
  retained arc. Its segment indices are `first:last-1`.
- Remaining fields record scales, ephemeris and code revisions, force model,
  weighted cost, correction history, and validation tolerances.

## Accuracy and limitations

The endpoint was polished using continuity constraints only while holding the
retained-start perigee epoch fixed; the polish did not enforce least-change
stationarity. Independent state-only segment propagations give a maximum state
infinity-norm defect of `3.54e-10` in mixed solver units, a maximum position
defect of `0.084 m`, and a maximum epoch defect of `3.55e-15` solver time units.
These are numerical checks, not exact continuity or a guarantee of long-term
stability.

The long-arc inertial-frame cross-check does not close on the polished endpoint
(`max_long_arc_frame_error` is approximately `1.51e-2` in mixed solver units),
and the original homotopy run's combined validation likewise did not pass. This
is expected: on an unstable halo, integration error at MATLAB's attainable
tolerances grows until one uninterrupted propagation leaves the orbit. The
patched segments, not a single long propagation, are the trajectory. No
individual saved sample is a planned maneuver; the separate shooting segments do
have small numerical patch discontinuities.
