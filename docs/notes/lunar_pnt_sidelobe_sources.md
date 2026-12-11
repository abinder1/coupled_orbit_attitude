# Lunar PNT and Earth GNSS for an Earth-Moon L1 user: sources, DOP check, accuracy estimate

Status (2026-12-11; PDFs read and multi-GNSS link budget added the same night): written for the follow-up in
`docs/notes/kalman_bucy_lunar_pnt_followup.md` (branch `lunar-pnt-dop`). User:
CR3BP L1, 58,019 km from the Moon's centre toward Earth (gamma = 0.1509),
about 326,400 km (51 Earth radii, RE) from Earth.

Tags used below:
- **[DOC]**: number read in the full text, the published version or an
  open author copy (NTRS, institutional repository).
- **[ABS]**: number taken from the abstract or a listing only.
- **[SEC]**: number taken from a paper that cites the source.
- **ORIGINAL**: this note's own reasoning, derivation or simulation. It is
  not taken from any source.

Every DOI below was checked on Crossref on 2026-12-11. One exception,
EUCASS2023-677, is registered with DataCite and was checked there. Every
source is in Zotero, in the collection "JGCD 2026 Tether Instruments", tagged
`lunar-pnt-dop`, each with a note on why it is relevant.

## 1. Bottom line (ORIGINAL synthesis, ranges in section 5)

1. **The over-the-limb picture in the follow-up note is mostly wrong.** All
   three constellations point their antennas at the Moon's centre (nadir). An
   L1 user sees most satellites at large off-boresight angles, and at apolune
   about 74 deg off boresight. That is deep sidelobe, not a ray that just
   grazes the limb.
   - The only published beam proxies are a 15 deg cone (Sabatini 2024) and a
     30 deg cone (Grenier 2022). At those widths **no satellite of any of the
     three constellations ever gives an L1 fix**: at most 2 satellites are in
     view, during about 11% of the time, always just past the limb.
   - Four or more satellites are in view most of the time only if usable
     transmit gain reaches about 60-90 deg off boresight (LNSS concept) or
     more than 90 deg (Moonlight, LCRNS). No provider publishes such a
     pattern.
2. **The narrow-cone heuristics hold in their scaling, but not in their
   coefficients.**
   - Scaling: in idealised cones, cross-track DOP goes as 1/theta (log-log
     slope -1.000) and Moon-line DOP with a clock state as 1/theta^2 (slope
     -2.000).
   - Cone angles: the real constellations span theta of 9-19 deg (median
     widest line of sight), not "about 9 deg for every design".
   - Coefficients: sparse real geometries scatter 2-100 times above the
     filled-cone closed form.
3. **Lunar sidelobes alone, with a receiver clock state:** at best about
   1-20 km along the Moon line and 0.2-3 km cross-track (1-sigma, snapshot).
   No fix at all with the published beam proxies.
4. **Earth GPS sidelobes alone:** at best about 3-7 km along the Earth line and
   90-170 m cross-track (snapshot). This needs GPS sidelobes usable to 60-90
   deg off boresight; the main lobe alone gives no fix.
   - **Link budget (section 3b, added 2026-12-11):** with the measured GPS
     patterns [G11] and SSV minimum powers [G12], GPS alone gives no fix above
     15 dB-Hz. **GPS + GLONASS + Galileo + BDS + QZSS keep 4 or more satellites
     in view all month up to 23 dB-Hz** (median 9) and half the month at
     26 dB-Hz. Earth-line DOP stays 200-800 (snapshot 2.3-7.9 km); cross-track
     70-190 m.
   - Matches the LuGRE-calibrated result at 51.7 RE [G4]: other constellations,
     not GPS sidelobes, supply most signals.
   - Filtered flight and simulation results near the Moon:
     - With an ultra-stable oscillator (USO): about 1-1.5 km range/clock and
       30-100 m lateral (3-sigma).
     - With an atomic clock: about 10-50 m (3-sigma).
5. **Combined, with one shared receiver clock:** the lines of sight to the two
   systems point about 180 deg apart, which breaks the range/clock degeneracy.
   Moon-line DOP falls to about 0.3-1.5, giving about 3-35 m. Cross-track
   stays at about 50-650 m.
   - This works only if the lunar system time offset to GPS time is known.
   - If that offset must be estimated, Moon-line DOP rises again to 40-700
     (0.4-15 km).

## 2. Annotated bibliography

### 2a. Lunar PNT constellations (ESA Moonlight, NASA LunaNet/LANS/LCRNS, JAXA LNSS)

**Interoperability specification**

**[L1]** NASA SCaN (2025). *LunaNet Interoperability Specification Document,
Version 5 (LNIS V005)*, baseline, 29 Jan 2025. No DOI.
<https://www.nasa.gov/wp-content/uploads/2025/02/lunanet-interoperability-specification-v5-baseline.pdf>
- The Augmented Forward Signal (AFS) uses the 2483.5-2500 MHz band with
  Fc = 2492.028 MHz (Sec. 3.2.1.1, Table B-25). [DOC]
- Broadcast uses "relatively wide field-of-view antennas". [DOC]
- The service volume is all latitudes up to at least **200 km altitude**
  (Fig. 11). [DOC]
- **An L1 user is outside every specified LunaNet service volume.**
- PDF attached.

**[L2]** NASA/ESA/JAXA (2025). *LunaNet Signal-In-Space Recommended Standard -
Augmented Forward Signal (LSIS-AFS), Vol. A, V1.0*, 29 Jan 2025. No DOI.
<https://www.nasa.gov/wp-content/uploads/2025/02/lunanet-signal-in-space-recommended-standard-augmented-forward-signal-vol-a.pdf>
- **SISE position 40 m (95%)** over 24 h, TBC (LSIS-001, Table 1). [DOC]
- SISE velocity 1 cm/s (95%). [DOC]
- Received power at the lunar geoid, for a 0 dBi antenna and 5 deg mask:
  -160 dBW minimum, -147 dBW maximum (Table 4). [DOC]
- At most -141 dBW outside the service volume (Table 5). [DOC]
- The signal "may be transmitted outside the LNSP-defined service volume to
  enable opportunistic use". [DOC]
- **No EIRP or antenna pattern is specified.**
- PDF attached.

**ESA Moonlight / LCNS**

**[L3]** Grenier, A., Giordano, P., Bucci, L., Cropp, A., Zoccarato, P.,
Swinden, R., Ventura-Traveset, J. (2022). Positioning and velocity performance
levels for a lunar lander using a dedicated lunar communication and navigation
system. *NAVIGATION* 69(2), navi.513. doi:10.33012/navi.513. Open access.
- Five ELFO satellites (Table 1). [DOC]
  - All five: a = 9750.7 km, e = 0.7, i = 63.2 deg, omega = 90 deg.
  - RAAN 0/120/240 deg.
- Antenna: nadir-pointing, **"isotropic at 0 dBi effective gain within a 30
  deg cone from boresight"** (Sec. 3.1). [DOC]
- EIRP 11.5 dBW at boresight (Table 2). [DOC]
- SISE (1-sigma): 15 m per axis in position, 10 m clock (Table 4). [DOC]
- C/N0 threshold 30 dB-Hz. [DOC]
- **Source of the 30 deg lunar cutoff.** PDF attached.

**[L4]** Melman, F.T., Zoccarato, P., Orgel, C., Swinden, R., Giordano, P.,
Ventura-Traveset, J. (2022). LCNS positioning of a lunar surface rover using a
DEM-based altitude constraint. *Remote Sensing* 14(16), 3942.
doi:10.3390/rs14163942. Open access.
- Four satellites in 2 planes, a = 9750.73 km, e = 0.6383 (Table 1). The
  paper calls them "not representative of the Moonlight orbits". [DOC]
- Boresight "towards the centre of the Moon (nadir-pointing)". [DOC]
- EIRP 15.02 dBW at boresight; transmit pattern in Fig. 4 (graphical only).
  [DOC]
- ODTS 1-sigma: 15 m position, 10 m clock (Table 10). [DOC]
- PDF attached.

**[L5]** Sesta, A., Durante, D., Boscagli, G., Cappuccio, P., Di Benedetto,
M., di Stefano, I., Plumaris, M.K., Racioppa, P., Iess, L., Giordano, P.,
Swinden, R., Ventura-Traveset, J. (2025). ATLAS: Orbit determination and time
transfer for a lunar radio navigation system. *NAVIGATION* 72(2), navi.701.
doi:10.33012/navi.701. Open access.
- Table 1 gives a 4-satellite 24 h ELFO, "in line with the parameters used
  for the Moonlight project". [DOC]
  - a = 9750.73 km, e = 0.6383.
  - Inclination 52.12 / 55.20 deg, RAAN 354.89 / 184.35 deg and argument of
    pericentre 98.10 / 82.21 deg for the two planes.
  - True anomalies 0 / 118 / 0 / 123.42 deg.
  - Moon-fixed IAU frame at epoch 1 Jun 2026.
- SISE up to 20 m after 10 h (95th percentile). [DOC]
- **Moonlight-like constellation used in the DOP check.** The table does not
  say which satellites share a plane. ORIGINAL reading: satellites 1-2 in
  plane 1, satellites 3-4 in plane 2. PDF attached.

**[L6]** Sabatini, M., Palmerini, G.B. (2024). Filtering strategies for
relative navigation in lunar scenarios using LCNS. *Aerospace* 11(1), 59.
doi:10.3390/aerospace11010059. Open access.
- Four satellites, a = 9750.7 km, e = 0.69 (Table 1). [DOC]
- Visibility model: a **15 deg semi-aperture cone about nadir**
  ("conservatively") plus a **50 km Moon mask** (Sec. 2). [DOC]
- **Source of the 15 deg cutoff and the 50 km grazing margin.** PDF attached.

**[L7]** Sabatini, M., Gasbarri, P., Palmerini, G.B. (2023). GNSS relative
navigation for operations in cislunar space. EUCASS 2023.
doi:10.13009/EUCASS2023-677 (DataCite).
- 4 ELFO satellites in 3 planes (Table 1): a = 9750.7 km (24 h), e = 0.69,
  i = 55.7 deg, perilune argument 90 deg, RAAN 0/-120/120/120 deg. [DOC]
- Visibility: line of sight inside a "15-degrees semi-aperture cone" and
  clear of the Moon plus a 50 km mask (p2), the same model as [L6]. No EIRP,
  gain or C/N0. [DOC]
- Pseudorange noise 15 m and range-rate noise 0.15 m/s (1-sigma); user in a
  400 km polar LLO; steady-state EKF error mean 19 m, peak 300 m (pp4-5).
  [DOC]
- "Cislunar" in the title means formations in lunar orbit; nothing beyond
  LLO. PDF attached.

**[L8]** Melman, F.T., Swinden, R.D., Oduber, J.S., Audet, Y., Stallo, C.,
Gramling, C.J., Crenshaw, J.M., Murata, M., Okamoto, S., Ventura-Traveset, J.,
Molli, S. (2025). Lunar Augmented Navigation Service interoperability
demonstration - reference products and expected PVT accuracy. *ION GNSS+
2025*. doi:10.33012/2025.20309. Open copy at NTRS 20250009447.
- **The only source with notional orbits for all three providers** (Table 3,
  ICRF, epoch 2027-01-01): [DOC]

  | Provider | Orbit | SISE | EIRP at boresight |
  |---|---|---|---|
  | Moonlight LCNS nav | a = 9748 km, e = 0.70 | 20 m (2-sigma) | 25 dBW |
  | JAXA LNSS demo | 6 h circular polar, a = 3870 km | 20 m (2-sigma) | 14 dBW |
  | NASA LCRNS | a ≈ 12,000 km, e = 0.64-0.72 | 13.43 m (3-sigma) | 26.7 dBW |

- At the south pole, LANS alone gives 13.49 m 3D at the 68th percentile
  (Table 4). [DOC]
- PDF attached (NTRS copy).

**[L9]** Ventura-Traveset, J. (2025). *ESA Lunar Navigation Strategy:
Moonlight, Lunar Pathfinder & NovaMoon.* Joint ICG-IOAG Cislunar PNT Workshop,
Vienna (slides). No DOI.
- Moonlight: 24 h ELFOs, at least 15 h/day of PNT at the south pole,
  HDOP < 3.5 (slide ~15). [DOC]
- ODTS < 10 m (95%) (slide 16). [DOC]
- User targets at 95% (slide 17): [DOC]
  - Rover < 10 m.
  - Lander < 50 m.
  - Low-lunar-orbit (LLO) orbiter < 100 m.
- PDF attached.

**[L10]** Schönfeldt, M., Grenier, A., Delépaut, A., Giordano, P., Swinden,
R., Ventura-Traveset, J. (2020). Across the lunar landscape: towards a
dedicated lunar PNT system. *Inside GNSS*, 7 Dec 2020.
- Architecture options: ELFO-South with a 24 h period, a DRO, and a payload
  hosted on an NRHO spacecraft. [SEC]
- Web article, no PDF.

**[L11]** Giordano, P., Grenier, A., Bucci, L., Cropp, A., Ventura-Traveset,
J. (2021). Moonlight navigation service - how to land on peaks of eternal
light. IAC-21-B2.6.5.
- Not read. No DOI found.

**[L12]** Molli, S. et al. (2023). Navigation performance of low lunar orbit
satellites using a lunar radio navigation satellite system. *ION GNSS+ 2023*,
4051-4083. doi:10.33012/2023.19370.
- Closest ESA analysis of users off the lunar surface.
- Not read: no Purdue access (fetch run 3).

**[L13]** Audet, Y. et al. (2024). Positioning of a lunar surface rover on the
south pole using LCNS and DEMs. *Adv. Space Res.* 74, 2532-2550.
doi:10.1016/j.asr.2024.06.022.
- Not read.

**NASA LCRNS**

**[L14]** Ryden, G., Volle, M. (2025). *NASA LCRNS Reference Constellation
3.1.* NASA GSFC white paper, NTRS 20250002698 (.docx only). No DOI.
- Exact elements for 5 satellites (Table 1). [DOC]
  - Moon Principal Axis frame (DE421), epoch 2027-03-01 UTC.
  - e = 0.691982, a = 11,305-11,326 km, i = 52.5-59.4 deg, AOP 85-93 deg.
  - Period about 30 h.
- "Not final": Intuitive Machines owns the design. [DOC]
- **LCRNS constellation used in the DOP check.** No PDF exists (the paper is
  a Word file).

**[L15]** Brack, D., Roorda, T., Mathur, R., Gaylor, D., Hartigan, M., Ryden,
G., Crenshaw, J., Volle, M., Stewart, S. (2025). Preliminary design of the
Lunar Data Network constellation under operational considerations. AAS 25-758,
NTRS 20250006883. No DOI.
- The selected Intuitive Machines constellation (Table 2): [DOC]
  - 5 satellites in 3 planes.
  - a ≈ 12,000 km, e = 0.68-0.71, i ≈ 56 deg, AoP ≈ 90 deg.
  - Period 32.8 h.
- LANS requirement: GDOP < 6 for 40% of an Earth day. [DOC]
- PDF attached.

**[L16]** Gramling, C., Crenshaw, J., Murata, M., Swinden, R., Melman, F.,
Stallo, C., Ventura-Traveset, J. (2025). Towards LunaNet LANS interoperability
demonstration and monitoring. SpaceOps 2025, ID 429. NTRS 20250003163.
- LCRNS initial operating capability (IOC-C) needs 4 AFS with GDOP < 6 for
  40% of an Earth day, and **SISE position 13.43 m (3-sigma)**. [DOC]
- PDF attached.

**[L17]** Gramling, C. (2024). *NASA's LunaNet Lunar Communications and PNT.*
ICG WG-B, 25 Jun 2024 (slides).
- IOC-C service volume: -90 to -75 deg latitude, up to 200 km altitude. [DOC]
- PDF attached.

**JAXA LNSS**

**[L18]** Murata, M., Iiyama, K. (2022). *Lunar Navigation Satellite System
(LNSS) and its demonstration mission.* ICG-16 WG-B, 11 Oct 2022 (slides).
- Baseline: **8 satellites in 2 ELFOs of about 12 h** (slide 9). [DOC]
- Requirement: horizontal error < 40 m at the south pole (slide 8). [DOC]
- Targets: HDOP 1.3 and SISRE < 30 m (slide 10). [DOC]
- PDF attached.

**[L19b] JAXA and ESA decks, 2023-2024** (all PDFs attached; no signal,
EIRP, frequency or beam numbers in any of them, and nothing on users outside
the service volume):
- Murata, M. (2023). *LNSS: Overview, plan, and demonstration mission.*
  ICG-17 WG-B. 8 satellites in two ELFO planes, "R = ~9,000 km"; SISE "about
  20m (RMS)"; simulated south-pole SPP 37.7 m 3D / 13.8 m 2D (so the "<40 m"
  of [L18] is a simulated result here, not a requirement); first LNSS
  satellite "in the ELFO" in 2028. [DOC]
- Murata, M. (Feb 2024; Jun 2024). Two *Japan LNSS* decks. LNSS, LCNS and
  LCRNS orbits are "notional"; the demonstration slips to 2028-2029. [DOC]
- Ventura-Traveset, J. (2024). *Moonlight: LCNS and Lunar Pathfinder.* ICG
  intersessional, Vienna. IOC 2028 (Navi-1), FOC 2030 (Navi-2/3/4 plus one
  com), notional; south pole 70-90 deg S; rover post-processing target < 3 m
  (95%); Lunar Pathfinder hardware-in-the-loop 93.83 m. [DOC]
- The 6 h circular demonstration orbit appears only in the 2026 deck [L19]
  and in [L8]; the 2023-2024 decks put the first satellite in an ELFO.

**[L19]** Murata, M. (2026). *Japan LNSS and towards LunaNet LANS
interoperability demonstration.* 2nd Joint ICG-IOAG Cislunar PNT Workshop,
Vienna, 10 Feb 2026 (slides).
- The JAXA demonstration satellite is in a 6 h circular orbit (slide 12).
  [DOC]
- The 24 h ELFO in JAXA's comparison table belongs to ESA's LCNS, not to
  LNSS (slide 12). **This corrects the brief's "JAXA LNSS ~24 h ELFO".**
- LNSS SISE target: 20 m (2-sigma) at IOC, 10 m at FOC (slide 5). [DOC]
- PDF attached.

**[L20]** Bhamidipati, S., Mina, T., Sanchez, A., Gao, G. (2023). Satellite
constellation design for a lunar navigation and communication system.
*NAVIGATION* 70(4), navi.613. doi:10.33012/navi.613. Open access.
- 12 h ELFO (Table 1, case A): a = 6143 km, e = 0.6, i = 51.7 deg, omega = 90
  deg, 8 satellites with RAAN {0, 180} and M {0, 90, 180, 270}. [DOC]
- **Used in the DOP check as the LNSS concept**, matching [L18]. The exact
  LNSS elements are unpublished; [L21] may have them. PDF attached.

**[L21]** Iiyama, K., Gao, G. (2025). Constellation design and staged
deployment for the Lunar Navigation Satellite System. *ION GNSS+ 2025*,
2836-2860. doi:10.33012/2025.20257.
- Not read. Likely holds the exact LNSS elements.

**[L22]** Murata, M., Akiyama, K., Satoh, ... (2023). Lunar south pole
region navigation using LNSS. *ION GNSS+ 2023*, 3589-3596.
doi:10.33012/2023.19267.
- Not read.

**[L23]** Akiyama, K., Murata, M., Kogure, S. (2022). Differential
positioning performance on lunar south pole region using LNSS. *ION GNSS+
2022*, 628-638. doi:10.33012/2022.18370.
- Not read.

**[L24]** Murata, M. et al. (2025). Accuracy evaluation of multi-layer lunar
navigation satellite system. *ION GNSS+ 2025*. doi:10.33012/2025.20259.
- Not read.

**Trade studies**

**[L25]** Iiyama, K., Gao, G. (2025). Trade-off analysis for Lunar Augmented
Navigation Service (LANS) constellation design. arXiv:2510.16030v2.
- Families: S-ELFO, NS-ELFO and circular CLFO, frozen condition
  e^2 + (5/3) cos^2 i = 1 (eq. 2); a = 4000-16,000 km. Minimum sizes
  (Table 5): S-ELFO 12 satellites for 99% south-pole 4-fold coverage, 16 for
  PDOP ≤ 6. [DOC]
- Link budget (Table 8, eq. 20): Ptx 15 or 8 dBW at 2491.005 MHz, threshold
  30 dB-Hz, receiver 6 dBi at zenith, 5 deg mask. **Transmit pattern: the
  [L4] Fig. 4 pattern G(theta/kappa)**, kappa the ratio of apolune
  lunar-horizon angles to a reference orbit a = 9750 km, e = 0.6383 (the
  equation is misprinted as G_rx). [DOC]
- Note: e ≈ 0.69 follows from the frozen condition at i ≈ 55.7 deg for any
  period, so it does not identify a provider.
- Surface users only. PDF attached.

**[L26]** Pereira, F., Reed, P.M., Selva, D. (2022). Multi-objective design of
a lunar GNSS. *NAVIGATION* 69(1), navi.504. doi:10.33012/navi.504.
- Optimised Walker/hybrid designs, not provider designs. GDOP availability
  above 98% (GDOP ≤ 6) needs at least 24 satellites in near-circular polar
  orbits at about 2 lunar radii (abstract, Table 3). [DOC]
- Link budget: 13 dBi satellite gain, -150 dBW minimum received at L1; no
  pattern, no UERE. [DOC]
- **Adding one Earth-GNSS direction cuts surface GDOP** most where it is
  geometrically diverse from the lunar signals (Figs. 14, 17), the same
  mechanism as this note's combined case. Surface users only. PDF attached.

**Gap (Task A1):** no source analyses users beyond lunar orbit (L1, L2, NRHO
or transfer) receiving these constellations. That includes sidelobe and
over-the-limb reception and DOP. Every link budget assumes a nadir boresight,
and no provider publishes a transmit pattern.

### 2b. Earth GPS/GNSS in cislunar space

**Flight results**

**[G1]** Parker, J.J.K., Dovis, F., Konitzer, L., Esantsi, N., Ashman, B.,
Minetto, A., Nardin, A., Vouch, O., Zocca, S., Bernardi, F., Boschiero, M.,
Fantinato, S., Miotti, E., Facchinetti, C., Musmeci, M., Varacalli, G.
(2026). GNSS reception at the Moon: first results of the Lunar GNSS Receiver
Experiment (LuGRE). *NAVIGATION* 73(1), navi.756. doi:10.33012/navi.756.
Open access.
- Distances (Sec. 4): [DOC]
  - **First fix at 329,982 km**, almost exactly the L1 distance.
  - Farthest fix 398,350 km; longest track 433,220 km.
- Signal strength (Sec. 5.1): [DOC]
  - Flight C/N0 was 7-12 dB below simulation.
  - Sidelobe signals are those below about 27 dB-Hz at 44.9 RE.
- Accuracy (Sec. 5.4): [DOC]
  - At 15 RE (GDOP ≈ 50): range error 0.1-1 km, lateral error about 1 km.
  - On the surface, GDOP ran 1e3-1e6.
- Receiver: 15.35 dBic antenna with a 12 deg beamwidth; VCTCXO clock. [DOC]
- PDF attached.

**[G2]** Parker, J.J.K., Dovis, F., Anderson, B., Ansalone, L., Ashman, B.,
Bauer, F.H., D'Amore, G., Facchinetti, C., Fantinato, S., Impresario, G.,
McKim, S.A., Miotti, E., Miller, J.J., Musmeci, M., Pozzobon, O., Schlenker,
L., Tuozzi, A., Valencia, L. (2022). The Lunar GNSS Receiver Experiment
(LuGRE). *ION ITM 2022*. doi:10.33012/2022.18199.
- Pre-flight design: tracking down to 23 dB-Hz. [DOC]
- PDF attached.
- The Zotero creators are wrong; a correction note is on the item.

**[G3]** Konitzer, L., Esantsi, N., Parker, J. (2022). *Navigation
performance trades and analysis for the Lunar GNSS Receiver Experiment.*
AAS/AIAA ASC (slides), NTRS 20220010107.
- Average satellites visible: 10-12 at 30 RE, **4-5 at 62 RE**. [DOC]
- PDF attached.

**[G4]** Sciacca, L., Minetto, A., Nardin, A., Dovis, F., Canzian, L.,
Musmeci, M., Facchinetti, C., Varacalli, G. (2026). First multi-constellation
observations of navigation satellite signals in the lunar domain by
post-processing L1/L5 IQ snapshots. *IEEE TAES*.
doi:10.1109/taes.2026.3760442 (arXiv:2601.06081).
- IQ snapshots from 23 LuGRE operations at 25-62.5 RE, post-processed for
  GPS, Galileo, BDS, QZSS, NavIC and SBAS on L1 and L5 (Table II). [DOC]
- Acquired C/N0 28-43 dB-Hz; availability threshold 26 dB-Hz (LuGRE tracked
  about 24); receiver antenna 15.35 dBic. Their simulator puts every
  acquisition in a main lobe (p6). [DOC]
- **Epochs with 4 or more satellites: 11.7% (GPS + Galileo, L1 + L5) to 46.1%
  (all constellations)** over all operation windows (p6). The baseline is
  GPS + Galileo, not GPS alone, and the figure is simulated, calibrated to
  flight C/N0. [DOC]
- **At 51.69 RE (operation OP5_0, nearest L1): 8.7% (GPS + Galileo) to
  92.8% (all)** (Fig. 7, plot labels); GDOP about 4000-8000 there and
  300-10,000 overall (Fig. 8). [DOC]
- Transmit patterns: NavCen GPS patterns, Galileo GRAP, BDS main-lobe
  model, JAXA QZSS patterns; other SBAS use the BDS GEO model (Table IV).
  [DOC]
- PDF attached (arXiv version).

**[G5]** Kim, S., Minetto, A., Spagnolli, J., Dovis, F., Akos, D. (2026).
Multi-epoch batch least-squares positioning on the lunar surface using LuGRE
GPS L1 C/A pseudoranges. arXiv:2611.28385.
- Onboard single-epoch fixes on the surface: median 65 km, 67th percentile
  130 km, 95th 9600 km (p6). **Not km-level: tens to hundreds of km.** [DOC]
- Batch least squares over 120 epochs, static receiver, white-noise clock
  per epoch, lunar-altitude pseudo-measurement: **110 m (67th) / 210 m
  (95th)**. Without the altitude constraint the 67th percentile is 5.8 km
  (p25). [DOC]
- At most 2-3 GPS measurements per epoch; never a GPS-only single-epoch
  fix. **The gain rests on a static receiver and a known altitude, so it does
  not carry over to a moving L1 user.** PDF attached.

**[G6]** Winternitz, L.B., Bamford, W.A., Price, S.R., Carpenter, J.R., Long,
A.C., Farahmand, M. (2017). Global Positioning System navigation above 76,000
km for NASA's Magnetospheric Multiscale mission. *NAVIGATION* 64(2), 289-300.
doi:10.1002/navi.198.
- MMS Phase 1, apogee 12 RE: [DOC, AAS 15-076 preprint]
  - Most tracked signals are sidelobes; GDOP often above 100.
  - 1-sigma formal error 12 m at apogee.
  - Removing sidelobes makes the errors about 4 times larger.
- Not attached: the open copy is the AAS preprint.

**[G7]** Winternitz, L.B., Bamford, W.A., Price, S.R. (2017). New
high-altitude GPS navigation results from the Magnetospheric Multiscale
spacecraft and simulations at lunar distances. *ION GNSS+ 2017*, 1114-1126.
doi:10.33012/2017.15367.
- Paper not read (ION paywall); **the attached PDF is the slide deck**.
- MMS Phase 2B at 25 RE (slides 7-8): about 3 signals near apogee, up to 8;
  sidelobe C/N0 about 21-32 dB-Hz (plot); **1-sigma RSS formal error peaks
  at about 50 m** near apogee (a maximum, not a typical value); residuals
  "<10 m 1-sigma" overall, with no C/N0 condition stated. Navigator has a
  USO. [DOC, slides]
- Lunar concept (slide 12): **a "lunar (libration) orbit", not an NRHO**;
  14 dBi antenna from 12 RE; 0-5 satellites; 3-sigma range formal error
  0.6-1.0 km, actual errors spiking to 1.4-1.5 km; 3-sigma lateral 50-100 m,
  spikes to about 200 m; clock-limited. Patterns: gps.gov IIR and IIR-M
  (IIR-M standing in for IIF). [DOC, slides]

**[G8]** Winkler, S., Ramsey, G., Frey, C., Chapel, J., Chu, D., Freesland,
D., Krimchansky, A., Concha, M. (2017). GPS receiver on-orbit performance for
the GOES-R spacecraft. 10th ESA GNC Conference. NTRS 20170004849.
- GEO sidelobe tracking down to 17 dB-Hz; more than 11 satellites; DOP 5-15.
  [DOC]
- Accuracy against a 100 / 75 / 75 m (3-sigma) requirement: [DOC]
  - NASA estimate: 3-sigma 50 m.
  - RMS 7.85 / 5.32 / 3.89 m against a smoothed EKF.
- **The GEO benchmark the follow-up note compares against.** PDF attached.
- The Zotero creators "Glenn" and "Colleen" are wrong: the PDF gives Graeme
  Ramsey and Charles Frey. A note is on the item.

**[G9]** Ramsey, G., Barker, L., Chapel, J., Winkler, S., Frey, C.,
Freesland, D., Baltimore, P., Krimchansky, A. (2019). GOES-R series GEO
side-lobe capable GPSR post-launch refinements and operational capabilities.
AAS 19-074, NTRS 20190002515.
- Viceroy-4, 12 channels, L1 C/A, single antenna, **temperature-sensitive
  EMXO clock (not a USO)** (pp1, 5). [DOC]
- ECEF solution "accurate to within 20 meters nominally" (p2); about 30 m
  during manoeuvres after EKF tuning (pp6, 12); requirement 100 / 75 / 75 m
  (3-sigma). [DOC]
- Tracks "over 11 satellites on average", mostly sidelobes (pp6-7); C/N0
  about 17-48 dB-Hz, lowest tracked about 17-18 dB-Hz (Fig. 6, plot read-off;
  no stated threshold). [DOC]
- The off-boresight angles in this paper are the GOES receive antenna's, not
  GPS transmit angles. PDF attached.

**GPS antenna patterns, Space Service Volume and signal-in-space error**

**[G10]** Donaldson, J.E., Parker, J.J.K., Moreau, M.C., Highsmith, D.E.,
Martzen, P.D. (2020). Characterization of on-orbit GPS transmit antenna
patterns for space users. *NAVIGATION* 67(2), 411-438. doi:10.1002/navi.361.
[DOC, NTRS 20180006897 preprint]
- 21.3 deg is the traditional half-power main beam. The SSV limit of 23.5 deg
  sits near the first null.
- Signals more than 13.8 deg off boresight clear the Earth's limb.
- Sidelobes are 10-15 dB below the main-lobe peak.
- Sidelobe pseudorange deviations are below 2 m.
- Not attached: the open copy is the preprint.

**[G11]** Marquis, W.A., Reigh, D.L. (2015). The GPS Block IIR and IIR-M
broadcast L-band antenna panel: its pattern and performance. *NAVIGATION*
62(4), 329-347. doi:10.1002/navi.123.
- Read from the companion deck: Marquis, W. (2015). *The GPS Block IIR/IIR-M
  Antenna Panel Pattern.* Lockheed Martin slides (Zotero F8HTB5W5). The
  paper is not attached, and the deck stops at slide 37: appendices A-C
  (per-satellite data) are listed but missing. [DOC, slides]
- L1 directivity, azimuth-averaged roll patterns (slides 23-25, plot
  read-off about +-1-2 dB): peak about 16.2-16.3 dBi near 10-12 deg; edge of
  Earth 13.8 deg. IIR legacy panel: first null at 22-24 deg, sidelobes about
  +5.4 dBi at 28-30 and 54-56 deg. IIR-M (improved) panel: shallow dip at
  23-25 deg, sidelobes +1 to +4 dBi at 28-30 deg and about +2 at 52-54 deg.
- Typical level relative to peak: -17 to -22 dB at 40 deg, -18 to -31 dB at
  60 deg, -25 to -49 dB at 90 deg; 10-25 dB spread across azimuth beyond
  22 deg. **No data beyond 90 deg.**
- The legacy panel misses the SSV levels at 20 and 23 deg at some yaw angles
  (slide 36).
- **Source of the gain patterns in the multi-GNSS link-budget run**
  (section 3b).

**[G12]** UNOOSA/ICG (2021). *The Interoperable GNSS Space Service Volume*,
2nd ed., ST/SPACE/75/Rev.1. doi:10.18356/9789210000895.
- **GPS L1 reference off-boresight angle 23.5 deg; L2/L5 26 deg** (Table A1).
  [DOC]
- In the upper SSV, L1 gives 4 or more signals only 1% of the time. [DOC]
- Along a lunar trajectory at 20 dB-Hz, availability is zero beyond about
  30 RE (Sec. 5). [DOC]
- Annex D (Tables D1-D6): full constellation definitions for GPS (27),
  GLONASS (24), Galileo (24), BDS (24 MEO + 3 GEO + 3 IGSO), QZSS (7) and
  NavIC, epoch 2016-01-01 12:00 UTC. Annex C, Table C6: L1 reference angle
  and minimum radiated transmit power (MRTP) per system (GPS 23.5 deg /
  9.1 dBW, GLONASS 26 / 14.1, Galileo 20.5 / 10.9, BDS MEO 25 / 9, BDS
  GEO/IGSO 19 / 9, QZSS 22 / 9.0). [DOC] **Used in section 3b.**
- PDF attached.

**[G13]** U.S. DoD (2020). *GPS SPS Performance Standard*, 5th ed.
<https://archive.gps.gov/technical/ps/2020-SPS-performance-standard.pdf>
(the gps.gov URL now returns 404). [DOC]
- Baseline 24-slot constellation, which the DOP check uses:
  - Table 3.2-1: RAAN and argument of latitude per slot, epoch 2016-12-31.
  - Table 3.2-3: a = 26,559.8 km, e = 0, i = 55 deg.
- SIS URE ≤ 7.0 m (95%) over all ages of data (Table 3.4-1).
- PDF attached.

**[G14]** ARL:UT (2023). *GPS SPS Performance Analysis 2022.*
- 2022 constellation 95th-percentile URE: **1.13 m** (L1 C/A) (Table 3.4).
  [DOC]
- PDF attached.

**Simulation studies near the Moon**

**[G15]** Winternitz, L.B., Bamford, W.A., Long, A.C., Hassouneh, M. (2019).
GPS based autonomous navigation study for the Lunar Gateway. AAS 19-096, NTRS
20190002311.
- Analytic DOP: for a user far beyond the constellation, **lateral error grows
  as d and range/clock error as d²** (Sec. 2). [DOC]
  - This is the published form of the follow-up note's heuristic.
- NRHO, 3-RMS (Table 6): [DOC]

  | Clock | Range | Lateral |
  |---|---|---|
  | USO | 202.9 m | 31.3 m |
  | Rubidium (RAFS) | 8.5 m | 30.5 m |

- PDF attached.

**[G16]** Ashman, B.W., Schlenker, L.G., Parker, J.J.K., Bauer, F.H.,
Winternitz, L.B., Long, A.C., Craft, K.J., Hassouneh, M.A. (2021).
Applications and benefits of GNSS for lunar exploration. SpaceOps 2021, NTRS
20210014049.
- Uncrewed NRHO, GPS-only with RAFS: 22-51 m steady-state RSS, 112 m
  overall (Table 4). [DOC]
- PDF attached.

**[G17]** Ashman, B.W., Parker, J.J.K., Bauer, F.H., Esswein, M. (2018).
Exploring the limits of high altitude GPS for future lunar missions. AAS
18-082, NTRS 20180001247.
- Outbound NRHO with a 14 dB antenna at 22 dB-Hz: 1 or more signals 99% of
  the time, 4 or more 65% (Table 2). [DOC]
- A 25 dB-Hz receiver sees nothing at lunar distance. [DOC]
- PDF attached.

**[G18]** Ashman, B.W., Bauer, F.H., Parker, J.J.K., Donaldson, J.E. (2018).
GPS operations in high Earth orbit. SpaceOps 2018. doi:10.2514/6.2018-2568.
- Only the slides were read.

**[G19]** Capuano, V., Botteron, C., Leclère, J., Tian, J., Wang, Y.,
Farine, P.-A. (2015). Feasibility study of GNSS as navigation system to reach
the Moon. *Acta Astronautica* 116, 186-201.
doi:10.1016/j.actaastro.2015.06.007.
- Single-epoch error about 14 km with GDOP > 1000 at Moon distance. [DOC via
  [G21]]

**[G20]** Capuano, V., Basile, F., Botteron, C., Farine, P.-A. (2016).
GNSS-based orbital filter for Earth-Moon transfer orbits. *J. Navigation*
69(4), 745-764. doi:10.1017/S0373463315000843.
- Adaptive EKF beyond about 376,000 km: **80.5 m (1-sigma, 3D)** with GPS;
  **about 9 m** with GPS plus Galileo. [DOC]
- PDF attached.

**[G21]** Capuano, V. (2016). *GNSS-based navigation for lunar missions.*
EPFL thesis 7130.
- Hardware-in-the-loop: "a few hundred meters" at Moon distance. [DOC]
- PDF attached.

**[G22]** Capuano, V., Blunt, P., Botteron, C., Farine, P.-A. (2017). Orbital
filter aiding of a high sensitivity GPS receiver for lunar missions.
*NAVIGATION* 64(3), 323-338. doi:10.1002/navi.185.
- Not read.

**[G23]** Capuano, V., Shehaj, E., Blunt, P., Botteron, C., Farine, P.-A.
(2017). High accuracy GNSS based navigation in GEO. *Acta Astronautica* 136,
332-341. doi:10.1016/j.actaastro.2017.03.014.
- Not read.

**[G24]** Delépaut, A., Giordano, P., Ventura-Traveset, J., Blonski, D.,
Schönfeldt, M., Schoonejans, P., Aziz, S., Walker, R. (2020). Use of GNSS for
lunar missions and plans for lunar in-orbit development. *Adv. Space Res.*
66(12), 2739-2756. doi:10.1016/j.asr.2020.05.018.
- GPS plus Galileo at Earth-Moon L2 with a 14 dBi antenna and a 15 dB-Hz
  threshold. [ABS]

**[G25]** Musumeci, L., Dovis, F., Silva, J.S., da Silva, P.F., Lopes, H.D.
(2016). Design of a high sensitivity GNSS receiver for lunar missions. *Adv.
Space Res.* 57(11), 2285-2313. doi:10.1016/j.asr.2016.03.020.
- About 50 m (3-sigma) in descent. [SEC via [G7]]

**[G26]** Iiyama, K., Bhamidipati, S., Gao, G. (2024). Precise positioning
and timekeeping in a lunar orbit via terrestrial GPS time-differenced
carrier-phase measurements. *NAVIGATION* 71(1), navi.635.
doi:10.33012/navi.635.
- ELFO, 99.7% error: 25.4 m with pseudorange and range-rate; 14.0 m with
  carrier phase added (Table 6). [DOC]
- Already in the library.

**[G27]** Peters, B.C., McKnight, R., Ugazio, S. (2026). Analysis of multi-GNSS signal
visibility throughout a representative ballistic lunar transfer scenario.
*NAVIGATION* 73(1), navi.765. doi:10.33012/navi.765.
- CAPSTONE ballistic transfer, simulated. Patterns: NavCen GPS (ACE for IIF
  L1 above 16 deg), Galileo GRAP, BDS IAMCAS, QZSS NSPS; GLONASS and NavIC
  use GPS III patterns **shifted in angle** (+2.5/+8/-10 deg). Patterns out to
  80 deg; GPS L1 main beam 23.5 deg. Receiver 16 dBi, T_sys 175 K, 1000 km
  ionosphere mask (pp11-13). [DOC]
- Near apogee (about 1.5 million km), at 15 dB-Hz: L1 tracks reach about
  63 deg off boresight; GPS alone ≥4 satellites 2.9%, all constellations
  51.4%. At 23 dB-Hz all constellations give ≥4 only 5-6% (Tables 6-7). [DOC]
- NRHO row (about 55-70 RE), L1, all constellations: mean 23.2 satellites at
  15 dB-Hz, 6.3 at 23 dB-Hz; GDOP about 10^3, VDOP more than 100 x HDOP.
  [DOC]
- The conclusions' percentages (>96/>91/63/57%) differ from Tables 6-7
  (98.0/95.0/71.6/61.1). PDF attached.

**[G28]** Manzano-Jurado, M. et al. (2014). Use of weak GNSS signals in a
mission to the Moon. NAVITEC 2014. doi:10.1109/NAVITEC.2014.7045151.
- Not read.

**[G29]** Palmerini, G.B. (2014). Assisted GNSS navigation in lunar missions.
AIAA SPACE 2014. doi:10.2514/6.2014-4256.
- Not read.

**[G30]** Witternigg, N., Obertaxer, G., Schönhuber, M., Palmerini, G.B., et
al. (2015). Weak GNSS signal navigation for lunar exploration missions. *ION
GNSS+ 2015*, 3928-3944.
- Not read. The author list is incomplete and no DOI was found.

**Gap (Task A2):** no study simulates GPS for a user at Earth-Moon L1. The
closest are LuGRE's 329,982 km fix [G1], the NRHO studies [G15-G17] and the
transfer filter [G20].

### 2c. Paywalled or unread, no PDF yet (DOIs)

- **Known no Purdue access:** 10.33012/2023.19370 (Molli 2023).
- **Not yet tried through Purdue/Chrome** (fetch-paper-pdfs Chrome step
  pending):
  - ION: 10.33012/2023.19267, 10.33012/2022.18370, 10.33012/2025.20257,
    10.33012/2025.20259.
  - ScienceDirect: 10.1016/j.asr.2024.06.022, 10.1016/j.asr.2020.05.018,
    10.1016/j.asr.2016.03.020, 10.1016/j.actaastro.2015.06.007,
    10.1016/j.actaastro.2017.03.014.
  - Wiley: 10.1002/navi.198, 10.1002/navi.185, 10.1002/navi.123,
    10.1002/navi.361.
  - AIAA: 10.2514/6.2014-4256, 10.2514/6.2018-2568.
  - IEEE: 10.1109/NAVITEC.2014.7045151.
  - DataCite: 10.13009/EUCASS2023-677.
- **No DOI and no PDF:** Giordano IAC-21, Witternigg ION 2015, Schönfeldt
  2020 (web article), and Ryden & Volle 2025 (.docx only).

## 3. DOP check (ORIGINAL simulation)

The script is `experiments/lunar_pnt_dop/lunarPntDopCheck.m`, with its
settings and sources in `+lunarPntDopSupport/dopOptions.m`. The run used here
is `runs/lunar_pnt_dop/20261211_001354/` (git-ignored). It holds `report.md`,
`summary.csv`, `result.mat` and the figures.

### Setup

- **Constellations:**
  - Moonlight-like 24 h ([L5], 4 satellites).
  - LNSS-concept 12 h ([L20] case A, 8 satellites).
  - LCRNS reference 3.1 ([L14], 5 satellites).
  - GPS baseline 24-slot ([G13]).
- **Propagation:** two-body, over one sidereal month (27.32 d) at 600 s
  steps.
- **User:** fixed at CR3BP L1.
- **ASSUMED geometry:** the lunar equator lies in the Moon's orbit plane
  (actually about 6.7 deg apart). Earth's equator is tilted 23.44 deg from
  that plane. The epoch phase is arbitrary; the month of sampling sweeps it.
- **Visibility:**
  - Occultation by the Moon (+50 km, [L6]) and the Earth (+100 km, ASSUMED).
  - Absolute off-boresight cutoff with nadir boresight. Lunar cutoffs: 15 deg
    [L6] and 30 deg [L3] are sourced; 45/60/90/180 deg are ASSUMED. GPS
    cutoffs: 23.5 deg [G12]; 40/60/90 deg are ASSUMED sidelobe reach.
  - **Link closure is not modelled.**
- **DOP:** equal-weight, unit-variance snapshot DOP (`dopMetrics`). Axes are
  e_r (Moon to user, the Moon line of sight), e_t1 (in the orbit plane) and
  e_t2 (orbit normal). Six cases:
  - lunar and GPS each without and with a clock state;
  - combined with no clock, with one shared clock, and with clock plus
    inter-system offset (the offset is dropped when only one system is in
    view).
- **Status:** run in MATLAB R2024a+ on 2026-12-11 (3 runs, 1 job at a time).
  No unit tests were written: this is an experiment, not toolbox code.

### 3b. Multi-GNSS link budget (ORIGINAL simulation, added 2026-12-11)

Script `experiments/lunar_pnt_dop/lunarPntGnssCheck.m`, settings in
`+lunarPntDopSupport/gnssOptions.m`; run `runs/lunar_pnt_dop/20261211_013240/`
(`gnss_report.md`, three CSVs, `gnss_cn0.png`, `gnss_availability.png`,
`gnss_dop.png`).

- **Systems:** GPS 27, GLONASS 24, Galileo 24, BDS 30 (MEO/GEO/IGSO), QZSS 7
  from [G12] Annex D. NavIC (no L1) and SBAS (not in [G12]) left out.
- **Tracked if** clear of the Earth (+100 km) and
  C/N0 = EIRP(alpha) - FSPL + G_r - 10 log10(k T) ≥ threshold.
  - EIRP: SSV MRTP at each system's reference angle [G12, Table C6], shaped
    by the GPS L1 pattern read off [G11] (three readings: IIR-M typical =
    baseline, IIR-M envelope, IIR typical). Other systems use the GPS shape
    shifted in angle, as [G27] does for GLONASS/NavIC (ASSUMED). No signal
    beyond 90 deg.
  - Receiver 15.35 dBic [G4], T_sys 175 K [G27]; thresholds 15/20/23/26 dB-Hz.
  - Check: GPS MRTP over the SSV GEO limb distance gives -183.9 dBW (SSV
    -184).
- **Results (IIR-M typical):**

  | C/N0 min | median n GPS/GLO/GAL/BDS/QZS | GPS ≥4 | GPS+GAL ≥4 | all ≥4 | all-GNSS Earth-line / cross DOP |
  |---|---|---|---|---|---|
  | 15 | 7/8/6/8/1 | 99.9% | 100% | 100% | 229 / 6.6 |
  | 20 | 1/6/4/2/0 | 0.3% | 97% | 100% | 500 / 12.8 |
  | 23 | 1/5/1/1/0 | 0.1% | 17% | 99.9% | 787 / 18.9 |
  | 26 | 1/1/0/1/0 | 0% | 0.6% | 49% | 4690 / 54 |

  - Envelope pattern at 26 dB-Hz: GPS+GAL 99.8%, all 100%. IIR typical at
    20 dB-Hz: GPS ≥4 85%.
  - 63-89% of tracked signals are sidelobes (≤23 dB-Hz).
  - Offset per system: Earth-line DOP 253 (15 dB-Hz) to 1300 (23 dB-Hz).
  - **Lunar + all GNSS, one clock (no lunar cutoff): Moon-line DOP 0.25-0.9,
    cross 4.4-14** up to 23 dB-Hz; with an offset per system 37-300.
- **Against [G4] at 51.7 RE, 26 dB-Hz (8.7% / 92.8%):** this model gives
  0.6% / 49% (typical) and 99.8% / 100% (envelope). Flight-calibrated values
  fall between the two readings; the all-constellation gap fits the missing
  SBAS and L5. Against [G27] NRHO at 23 dB-Hz (mean 6.3): median 9 here.

### Satellites in view (share of the month)

| Lunar cutoff | Moonlight-like ≥1 / ≥4 | LNSS 12 h ≥1 / ≥4 | LCRNS ≥1 / ≥4 |
|---|---|---|---|
| 15 deg [L6] | 0.3% / 0% (max 1) | 0% / 0% | 0.2% / 0% (max 1) |
| 30 deg [L3] | 11% / 0% (max 2) | 12% / 0% (max 2) | 11% / 0% (max 2) |
| 45 deg | 49% / 0% | 84% / 0% | 73% / 0% |
| 60 deg | 83% / 0% | 100% / 4% | 98% / 0% |
| 90 deg | 99% / 8% | 100% / 93% | 100% / 27% |
| none (occultation only) | 100% / 96% | 100% / 100% | 100% / 100% |

GPS from L1: with the 23.5 deg main lobe, at least 1 satellite is in view 56%
of the time, but never 4. With cutoffs of 40 / 60 / 90 deg, 4 or more are in
view 26% / 99.7% / 100% of the time (median 3 / 7 / 13 satellites). See
`in_view.png` and `sky.png`. The sky view shows that the few lunar satellites
visible at 30 deg sit just past the limb.

### Heuristic check (`heuristics.png`)

- **Idealised filled cone** (n = 6, uniform in solid angle, median of 2000
  draws): for theta ≤ 10 deg the log-log slopes are -1.000 for cross-track
  (no clock) and **-2.000 for Moon-line with a clock**. Both heuristics are
  confirmed in form.
- **Closed forms (ORIGINAL)**, from the expected normal matrix with
  c = cos(alpha) uniform on [cos theta, 1]:
  - cross-track, per axis: DOP = 1 / sqrt(n (1 - E[c²]) / 2), about
    **2 / (theta sqrt(n))**;
  - Moon-line with clock: DOP = sqrt(12) / ((1 - cos theta) sqrt(n)), about
    **4 sqrt(3) / (theta² sqrt(n))**.

  The Monte Carlo median sits about 1.2-1.4 times above these, as expected
  for the inverse of a random matrix.
- **Correction to the follow-up note's "range error / sin(9 deg) ≈ 6x":**
  - Per axis, the filled-cone cross-track DOP is 2/(theta sqrt(n)), about 13
    / sqrt(n) at 9 deg.
  - The ring-plus-axis geometry gives sqrt(2)/(sin theta sqrt(n)), about 9 /
    sqrt(n).
- **Cone actually spanned** (widest visible line of sight, no cutoff, median;
  p5-p95 in brackets), against the arcsine of apoapsis radius over L1
  distance:

  | Constellation | Median theta | p5-p95 | Apoapsis arcsine |
  |---|---|---|---|
  | Moonlight-like | 13.5 deg | 4.9-15.8 | 16.0 deg |
  | LNSS 12 h | 9.2 deg | 8.4-9.7 | 9.8 deg |
  | LCRNS | 18.2 deg | 15.4-19.2 | 19.3 deg |

- **Sampled epochs** sit on or above the filled-cone curve. For the sparse
  4-5 satellite constellations they scatter up to about 100 times above it
  when satellites bunch on one side.

### DOP medians (p95 in brackets), best-case visibility (no lunar cutoff, GPS to 90 deg)

| Case | Moonlight-like Moon-line / cross | LNSS 12 h | LCRNS |
|---|---|---|---|
| lunar, no clock | 2.3 (11) / 19 (58) | 0.66 / 9.1 | 0.90 / 6.6 |
| lunar, clock | **693 (1.3e4)** / 102 (1.6e3) | **232 (482)** / 20 (45) | **92 (268)** / 17 (49) |
| GPS only, clock | 314 (425) / 8.8 (9.9) | same | same |
| lunar + GPS, one clock | **0.51 (0.73)** / 7.0 (8.2) | **0.29 (0.33)** / 6.1 (6.6) | **0.40 (0.57)** / 5.2 (5.9) |
| lunar + GPS, clock + offset | 105 (291) / 7.5 | 101 (146) / 7.0 | 42 (62) / 6.7 |

With the GPS main lobe only (23.5 deg) and lunar cutoff ≤ 30 deg there is no
fix at all. With the GPS main lobe and lunar 90 deg, the combined
one-clock solution is available 26% / 96% / 59% of the time (Moonlight / LNSS
/ LCRNS), with cross-track DOP medians of 39 / 21 / 13. The full sweep is in
`report.md`.

## 4. User range error assumptions (for section 5)

- **Lunar signal-in-space error:** 40 m (95%) specification [L2];
  15 m per axis plus 10 m clock (1-sigma) [L3]; 13.43 m (3-sigma) [L16]; 20 m
  (2-sigma) [L8, L19]. Projected onto the range, that is about 5-20 m
  (1-sigma).
- **Weak-signal receiver noise:** 10 m (1-sigma). MMS sidelobe pseudorange
  residuals were "<10 m 1-sigma" overall [G7, slides; no C/N0 condition
  stated]. It is taken here as the analogue for lunar sidelobes (ASSUMED).
- **Lunar UERE: 10-25 m.**
- **GPS:** URE 1.13 m (95%) [G14], plus sidelobe bias under 2 m [G10], plus
  10 m noise [G7]. **GPS UERE about 10 m.**

## 5. Estimated L1 position accuracy (ORIGINAL; 1-sigma = DOP × UERE, snapshot)

| Source | Moon/Earth line | Cross-track | Conditions |
|---|---|---|---|
| Lunar sidelobes, published beam proxies (15-30 deg) | no fix | no fix | at most 2 satellites in view, about 11% of the time |
| Lunar sidelobes, clock estimated | **0.9-17 km** (p95 up to about 300 km, Moonlight) | **0.2-2.6 km** | needs usable gain to more than 90 deg off boresight; 4-8 satellites |
| Lunar sidelobes, clock known (e.g. synchronised atomic clock) | 7-60 m | 0.07-0.5 km | same visibility |
| Earth GPS sidelobes, snapshot | **3-7 km** | **90-170 m** | needs GPS sidelobes usable to 60-90 deg; link budget (3b): no fix above 15 dB-Hz |
| **All five GNSS, link budget, snapshot** | **2.3-7.9 km** | **70-190 m** | one clock, 15-23 dB-Hz, 100% availability; 26 dB-Hz: about 47 km / 0.5 km, 49% |
| Earth GPS, filtered (literature) | 0.2-1.5 km (3-sigma, USO) / 8.5-50 m (3-sigma, RAFS) | 30-200 m (3-sigma) | [G7] (libration orbit, slides), [G15], [G16], [G20]; LuGRE flight 0.1-1 km [G1] |
| **Combined, one shared clock** | **3-35 m** | **50-650 m** | needs lunar time tied to GPS time |
| **Lunar + all GNSS, one clock** | **2.5-22 m** | **45-360 m** | all system times tied together; up to 23 dB-Hz |
| Combined, inter-system offset estimated | 0.4-15 km | 70-200 m | offset makes radial and clock degenerate again |
| Lunar + all GNSS, offset per system | 0.4-7.7 km | 50-450 m | up to 23 dB-Hz |

How to read the table:
- These are snapshot (single-epoch) numbers. A filter with dynamics (the
  Kalman-Bucy demo) averages along the trajectory. The literature shows
  filtered errors 10-100 times below snapshot DOP × UERE at lunar distance:
  compare [G19] with [G20]. [G5] (130 km to 110 m) is not a fair comparison
  for L1: it relies on a static receiver and a known altitude.
- **The robust conclusions** are the ratios:
  - Moon-line to cross-track is about 30-100 with a clock state and about 0.1
    when both systems share one clock.
  - The sourced lunar beam widths give no L1 service at all.

## 6. Open items

- Exact LNSS ELFO elements ([L21]) and Moonlight flight orbits are
  unpublished. Rerun when they are available.
- No transmit pattern has been published for any lunar provider. The 90 deg
  and "none" cases need a link budget, comparing EIRP from [L3]/[L8] with
  sidelobe levels like the GPS ones (10-15 dB below peak [G10]), before they
  count as service.
- GPS link closure at 51 RE: LuGRE's C/N0 came in 7-12 dB low [G1]. Section
  3b brackets it with a threshold sweep; a nominal 15 dB-Hz receiver with
  that shortfall behaves like the 23-26 dB-Hz rows.
- Link-budget refinements: per-azimuth and per-satellite patterns (the [G11]
  deck lacks its appendices; NavCen data or [G10] would supply them), GPS
  IIF/III, SBAS GEOs, L5, and real GNSS patterns (GRAP, BDS, QZSS) instead of
  the shifted GPS shape.
- Inter-system time offset: LunaNet time (LTC) and its relation to GPS time
  decide which combined row applies. The LNIS time sections were not mined.
- Model simplifications to revisit:
  - two-body orbits;
  - the lunar equator placed in the orbit plane;
  - a fixed L1 user rather than a halo;
  - equal weights rather than C/N0-dependent weights.
