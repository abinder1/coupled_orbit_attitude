# GNSS data for the L1 noise study

Two-line element sets of the four global navigation constellations, saved as
CelesTrak served them, for propagating the satellites over 2027 to derive the
GNSS position noise at the Earth-Moon L1 point, and the transmit antenna pattern
that sets how strong each satellite's signal arrives there.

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

[`gnssL1Support.elements.read`](../../experiments/gnss_l1/+gnssL1Support/+elements/read.m)
reads a snapshot, and
[`gnssL1Support.elements.propagate`](../../experiments/gnss_l1/+gnssL1Support/+elements/propagate.m)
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

## Transmit patterns

[`gnssL1Support.patterns.forTypes`](../../experiments/gnss_l1/+gnssL1Support/+patterns/forTypes.m)
gives the EIRP of each transmitter type against the off-boresight angle, each
the mean of linear power over azimuth, since the satellites' yaw is not modeled.
[`checkTransmitPatterns`](../../experiments/gnss_l1/checkTransmitPatterns.m)
draws them against every raw cut.

- [`gps_iii_svn79_l1_directivity.csv`](gps_iii_svn79_l1_directivity.csv): L1
  RHCP directivity [dBi] of GPS III SVN 79 (Lockheed Martin), theta -90 to 90
  deg in 2 deg steps by phi 0 to 350 deg in 10 deg steps. It is the table of
  `GPS_III_SVN79_EC_L1_Antenna_Patterns_Directivity.pdf`, from the zip
  `GPS_III_SVN79_EC_Antenna_Patterns_Directivity.zip` the U.S. Coast Guard
  Navigation Center publishes, turned to text with `pdftotext`. Theta -t at phi
  equals theta t at phi + 180 to the table's 0.01 dB, which `PatternsTest`
  checks.
- **Assumption:** no pattern for GPS IIR, IIR-M or IIF, GLONASS or BeiDou was
  available, so all of them use this GPS III pattern, each constellation with
  its own transmit power (`patterns.forTypes` names each source). Every GPS
  block gets the GPS III power, since Peters et al. 2026 fitted each block's
  power to that block's own pattern. GLONASS gets it widened by 2.5 deg, the gap
  between the GLONASS and GPS main beamwidths, as Peters et al. 2026 do (eq. 4).
  Their side-lobe signals are uncertain by several dB.
- Galileo uses the Galileo Reference Antenna Pattern (GRAP, European Union,
  issue 1.0, May 2024): the mean E1-BC EIRP sheet of `GRAP_File_E1_.xlsx`, in
  the annex `GRAP_metadata.zip` on the European GNSS Service Centre site
  (gsc-europa.eu). Its terms of use forbid altering the data and allow passing
  it on only with those terms attached in full, so it stays out of this
  repository. Unzip the annex into `<GNSS_PATTERNS_ROOT>/galileo/`.

## Setup

The functions need Mice and a leapseconds kernel. Add their paths to the local
`config/ephemeris-truth-config.json`
([ephemeris setup](../../docs/guides/ephemeris_setup.md#configure-local-de440-data)):

```json
"EMFRAME_MICE_ROOT": "C:\\nasa_naif\\mice",
"EMFRAME_LSK": "C:\\nasa_naif\\naif0012.tls",
"GNSS_PATTERNS_ROOT": "C:\\gnss_patterns"
```

`GNSS_PATTERNS_ROOT` is the folder that holds `galileo/` with the GRAP files.
Without the Mice settings `PropagateTest` is marked Incomplete instead of run;
without `GNSS_PATTERNS_ROOT`, so are the Galileo tests of `PatternsTest`.

## Year run

[`gnssL1Year`](../../experiments/gnss_l1/gnssL1Year.m) simulates 2027 at 5
minute steps and saves one MATLAB v7 file per calendar month,
`runs/gnss_l1/year_2027/2027_MM.mat`, each holding the fields of one struct
(load with `r = load(file)`). The files stay out of git: each is about 1.2 MB,
and rerunning the script (about 3 min) rebuilds them from the commit they name.
T is the month's sample count and N = 128 satellites.

- `epochs_et`: 1-by-T sample epochs, TDB seconds past J2000.
- `covariance_m2`: 3-by-3-by-T position fix covariance in the Earth-Moon
  rotating axes [m^2], NaN where fewer than 4 satellites (`fix_satellites` in
  `gnssL1Support.studySettings`) can be tracked.
- `satellite_count`, `has_fix`: 1-by-T trackable count and whether there is a
  fix.
- `cn0_centi_dbhz`: T-by-N C/N0 as int16 hundredths of a dB-Hz;
  `intmin('int16')` where the line is Earth-blocked or outside the body cut
  ([`gnssL1Support.storedCn0`](../../experiments/gnss_l1/+gnssL1Support/storedCn0.m)
  says how to read it back).
- `is_trackable`: T-by-N logical.
- `satellite_names`, `transmitter_types`: N-by-1, in the column order of the
  arrays above.
- `step_s`, `element_snapshot`, `coa_revision`: the sample spacing, the snapshot
  folder and the commit that made the file.

[`checkCovarianceYear`](../../experiments/gnss_l1/checkCovarianceYear.m) reads
the twelve files through `gnssL1Support.loadYear`, which stops when one is
missing or they come from different commits, finds the lunar apogees in DE440,
prints every year number and saves the year figures to
`test_results/gnss_l1_year/` (about 2 min).
