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
