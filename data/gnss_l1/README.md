# GNSS element snapshots for the L1 noise study

Two-line element sets of the four global navigation constellations, saved as
CelesTrak served them, for propagating the satellites over 2027 to derive the
GNSS position noise at the Earth-Moon L1 point.

## Snapshots

Each `celestrak_<YYYYMMDD>/` folder is one retrieval by
[`fetchGnssElements`](../../experiments/gnss_l1/fetchGnssElements.m), never
changed afterward. It holds one file per constellation, from CelesTrak's GP
service
(`https://celestrak.org/NORAD/elements/gp.php?GROUP=<group>&FORMAT=tle`):

| File          | CelesTrak group | Contents                                     |
| ------------- | --------------- | -------------------------------------------- |
| `gps.tle`     | `gps-ops`       | GPS satellites in operation                  |
| `glonass.tle` | `glo-ops`       | GLONASS satellites in operation              |
| `galileo.tle` | `galileo`       | every Galileo satellite, unhealthy ones too  |
| `beidou.tle`  | `beidou`        | every BeiDou satellite, GEO and IGSO as well |

Each file has three lines per satellite (name, line 1, line 2).
`retrieved_utc.txt` holds the UTC retrieval time.

`celestrak_20261229/` (retrieved 2026-12-29) has 32 GPS, 27 GLONASS, 32 Galileo
and 37 BeiDou satellites, with element epochs from 2026-12-15 to 2026-12-29.

## Use and limits

[`gnssL1Support.readElements`](../../experiments/gnss_l1/+gnssL1Support/readElements.m)
reads a snapshot, and
[`gnssL1Support.propagateGnss`](../../experiments/gnss_l1/+gnssL1Support/propagateGnss.m)
propagates it with Mice's SGP4 (`cspice_evsgp4`) and rotates the result to
Earth-centered J2000.

- SGP4 output is in the true equator, mean equinox (TEME) frame of date.
  [`teme.tf`](teme.tf) defines it for SPICE as the `COA_TEME` frame, the way
  SPICE's own type 10 SPK reader does; the test reproduces Vallado et al. 2006
  (Appendix C) J2000 example to about 1 m.
- Element sets are about 1 km accurate at their epoch and drift over a year. For
  line-of-sight geometry seen from L1, 100 km of drift moves a direction by
  about 0.02 degrees, so one snapshot serves the whole of 2027.
- Satellites launched or retired during 2027 are not in a snapshot.

## Setup

The functions need Mice and a leapseconds kernel. Add their paths to the local
`config/ephemeris-truth-config.json`
([ephemeris setup](../../docs/guides/ephemeris_setup.md#configure-local-de440-data)):

```json
"EMFRAME_MICE_ROOT": "C:\\nasa_naif\\mice",
"EMFRAME_LSK": "C:\\nasa_naif\\naif0012.tls"
```

Without them `PropagateGnssTest` is marked Incomplete instead of run.
