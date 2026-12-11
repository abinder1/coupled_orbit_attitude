# Kalman-Bucy demo: realistic lunar-PNT measurement model (follow-up)

Status (2026-12-10): **deferred by Andrew**, to be added after the isotropic
Kalman-Bucy demo (`experiments/kalman_bucy/kalmanBucyDemo.m`, branch
`kalman-bucy-demo`) is bug-tested. Written so a future session can pick it up
without this conversation.

## Why this exists

The demo measures the positions of bodies 1-3 continuously, with noise power
spectral density R = (10 m)^2 x 10 s per axis, isotropic, and no receiver
clock. Andrew asked how a lunar GNSS-like constellation would serve a user
near Earth-Moon L1, and specified that the user then relies on **sidelobe /
over-the-limb signals**. The constellation's antennas point at the Moon, so an
L1 user sees only the signal spilling past the lunar limb, the same situation
as a GEO satellite using GPS sidelobes past the Earth. Conclusion: the
isotropic, clock-free R is optimistic for an L1 user. Andrew asked to add an
anisotropic R and a clock state later.

## Reasoning and numbers

Update 2026-12-11: sources and a numerical DOP check are now in
`docs/notes/lunar_pnt_sidelobe_sources.md` (cited below as SRC, with its
reference tags [L#], [G#] and section numbers). Where the original text was
wrong, it is corrected in place and marked **Corrected**.

| Quantity | Value | How obtained |
|---|---|---|
| Earth-Moon distance | 384,400 km | `ScenarioConfig.length_scale` |
| L1 distance from Moon center | 0.1509 x 384,400 = ~58,000 km | CR3BP L1, gamma from the quintic (SRC sec. 3 uses mu from DE440 GM values: 58,019 km) |
| Moon radius | 1,737.4 km | mean radius, as used in SRC sec. 3 |
| Lunar constellation apoapsis radius | ~9,800-19,300 km; semi-major axes 6,143 km (LNSS 12 h concept), 9,750 km (Moonlight-like 24 h), ~11,300-12,000 km (LCRNS) | **Corrected.** SRC [L5], [L20], [L14], [L15]; apoapsis = a(1+e). Not "a few thousand to ~9,000 km" |
| GPS orbit radius | 26,559.8 km | SRC [G13], SPS PS 2020 Table 3.2-3 |
| GEO radius | 42,164 km | standard value |

Sidelobe geometry, half-angle of the transmitter shell as seen by the user
(asin(shell radius / user distance)):

| Case | Shell half-angle | Blocking body half-angle |
|---|---|---|
| GEO user, GPS shell | asin(26,560 / 42,164) = ~39 deg | Earth: asin(6,378 / 42,164) = ~8.7 deg |
| L1 user, lunar shell | **Corrected:** median widest line of sight 9.2 deg (LNSS 12 h), 13.5 deg (Moonlight-like), 18.2 deg (LCRNS) | Moon: asin(1,737 / 58,000) = ~1.7 deg |

The shell half-angles are from the simulation (SRC sec. 3, "Cone actually
spanned"). They sit just below asin(apoapsis / 58,019 km) = 9.8 / 16.0 / 19.3
deg.

Path lengths are similar (L1: ~50,000-67,000 km; GEO to GPS: ~50,000-69,000 km),
so free-space loss is comparable; link budget then depends on the unknown
off-axis transmit gain and receiver sensitivity. No lunar provider publishes
a transmit pattern (SRC [L1], [L2]).

**Corrected: this is deep sidelobe, not over-the-limb.** The antennas point
at the Moon's centre, and an L1 user sees the satellites up to ~74 deg off
boresight. With the only published beam proxies (15 deg [L6], 30 deg [L3]),
no satellite of any of the three constellations ever gives an L1 fix: at most
2 are in view, ~11% of the time. Four or more satellites are in view most of
the time only if usable gain reaches ~60-90 deg off boresight (LNSS concept)
or more than 90 deg (Moonlight, LCRNS) (SRC sec. 3, "Satellites in view").
The GEO analogy holds for GPS itself (GPS L1 reference off-boresight angle
23.5 deg, [G12]; 21.3 deg is the half-power figure, [G10]).

Consequences of the narrow cone (checked numerically, SRC sec. 3):

1. **Transverse position**: the 1/theta scaling is confirmed (log-log slope
   -1.000 in an idealised cone). **Corrected coefficient:** the filled-cone
   cross-track DOP per axis is ~2/(theta sqrt(n)), not 1/sin(theta); at 9 deg
   that is ~13/sqrt(n). Real sparse constellations scatter up to ~100x above
   that. Best-case medians (no beam cutoff) are cross-track DOP 7-19 without a
   clock state and 17-102 with one.
2. **Radial position and receiver clock nearly degenerate**: confirmed. Moon-
   line DOP with a clock grows as 1/theta^2 (slope -2.000;
   ~4 sqrt(3)/(theta^2 sqrt(n)), ORIGINAL closed form in SRC sec. 3). The
   published form is Winternitz et al. 2019 ([G15]: lateral error ~ d,
   range/clock ~ d^2). Best-case Moon-line DOP medians with a clock: 92
   (LCRNS), 232 (LNSS), 693 (Moonlight-like).
3. Snapshot fixes are poor (SRC sec. 5: 0.9-17 km along the Moon line,
   0.2-2.6 km cross-track, in the best case). Filtered results at lunar
   distance are 10-100x better than snapshot DOP x UERE ([G19] vs [G20]),
   so continuous tracking with dynamics is what makes it usable. ([G5]'s
   130 km to 110 m on the lunar surface needs a static receiver and a known
   altitude, so it does not carry over to L1.)
4. **Mitigation**: confirmed, with a condition. With one shared receiver clock,
   adding Earth GPS (sidelobes usable to 60-90 deg) cuts Moon-line DOP to
   0.3-0.5 (median; ~3-35 m). **But if the lunar-to-GPS time offset must be
   estimated, the degeneracy returns** (Moon-line DOP 40-100). GPS reception
   at this distance is demonstrated: LuGRE's first fix was at 329,982 km
   ([G1]).
5. **Earth GNSS needs all constellations, not GPS sidelobes** (SRC sec. 3b,
   link budget, added 2026-12-11). With measured GPS patterns [G11] and SSV
   minimum powers [G12], GPS alone gives no L1 fix above 15 dB-Hz. GPS +
   GLONASS + Galileo + BDS + QZSS keep ≥4 satellites all month up to
   23 dB-Hz (median 9), half the month at 26 dB-Hz; Earth-line DOP 200-800,
   cross 7-19 (snapshot 2.3-7.9 km / 70-190 m). Lunar + all GNSS under one
   clock: Moon-line DOP 0.25-0.9 (2.5-22 m). Consistent with the
   LuGRE-calibrated 8.7% -> 92.8% at 51.7 RE [G4].

## Proposed model changes (not yet designed with Andrew; ask before choosing)

1. **Anisotropic R per body** (still a PSD, units m^2 s): in a frame with
   e_r along the Moon-to-user line of sight,
   R_body = C' diag(sigma_r^2, sigma_t^2, sigma_t^2) C * tau, with
   sigma_t / sigma_r taken from the DOP check (SRC sec. 3) rather than
   1 / sin(theta); note that with a clock state the ratio inverts (Moon-line
   worse than cross-track by ~5-12x), and without one Moon-line is better by
   ~7-15x. C rotates
   with the user's position, so H stays constant but **R becomes
   state/time dependent**. The robust form (eq:kb-robust) assumes constant
   H and R: with time-varying R, K-dot gains an extra term,
   K-dot = P-dot H' R^-1 - P H' R^-1 R-dot R^-1, and R(x)-dependence breaks
   the derivation (R must then be evaluated along a known reference,
   e.g. R(x_ref(t)), to stay a function of time only). Update
   `coa.filter.kalmanBucyRobust` and the LaTeX if this is pursued.
2. **Clock state**: pseudoranges instead of position fixes, h = ||r_sat - r|| +
   c*b, adding bias b and drift d per receiver (one shared receiver clock per
   body, or per vehicle). Standard two-state clock model with process-noise
   PSDs from Allan-variance coefficients (h_0, h_-2); values for a space-grade
   oscillator must be sourced (still open; the USO vs RAFS contrast in [G15]
   shows the clock choice moves range error from ~200 m to ~8.5 m, 3-RMS). This makes h nonlinear and H state dependent,
   which the current robust form does not support (it needs constant H):
   either linearize about a reference trajectory (H(x_ref(t)), time-varying,
   then the K-dot term above applies) or revisit the integration approach
   (e.g. the split-step integrator that was dropped in favour of built-ins).
3. Simpler intermediate option: keep position-fix measurements but use the
   DOP-derived anisotropic R (no clock state), i.e. treat the receiver's
   snapshot solution as the measurement.

## Assumptions to state in any write-up

- L1 user served by a Moon-pointing constellation through sidelobe signals
  only (Andrew's stipulation, 2026-12-10). This requires usable transmit gain
  far beyond any published beam (see above); state it as an assumption.
- An L1 user is outside every specified LunaNet service volume (≤ 200 km
  altitude, [L1]).
- Signal-in-space error: specification 40 m (95%) [L2]; design values 13-20 m
  (2-3 sigma) [L8], [L16], [L19]. Lunar UERE 10-25 m 1-sigma with weak-signal
  noise (SRC sec. 4). The demo's 10 m per axis is at the optimistic end.
- No multipath, no ionosphere at L1.
- Lunar link closure assumed; lunar availability is modelled geometrically
  only (SRC sec. 3). Earth GNSS now has a link budget (SRC sec. 3b) with a
  swept C/N0 threshold; state the threshold (and the receiver it implies).
- Multi-GNSS one-clock rows assume the inter-system time offsets are known
  (broadcast); estimating one per system costs up to 1.7x in Earth-line DOP.

## Sources: status

Done 2026-12-11; see SRC sec. 2 for full citations (DOIs Crossref-verified,
all items in Zotero "JGCD 2026 Tether Instruments", tag `lunar-pnt-dop`). The
claims that needed sources:

- GOES-R at GEO using sidelobes: **supported.** 3-sigma ~50 m against a
  100/75/75 m requirement; tracks down to 17 dB-Hz ([G8]). Refined by [G9]:
  ~20 m nominal, ~30 m in manoeuvres; the clock is an EMXO, not a USO.
- MMS to ~25 Earth radii: **supported, refined.** Phase 2B at 25 RE: the
  ~50 m is the 1-sigma formal-error *peak* near apogee ([G7] slides);
  sidelobes essential at 12 RE ([G6]).
- LuGRE (2025) at lunar distance: **supported.** First fix at 329,982 km,
  longest track 433,220 km, C/N0 7-12 dB below prediction ([G1]).
- Moonlight / LunaNet orbits: **corrected** (table above). SISE "~10 m class":
  **partly.** Targets are 10 m (95%) ODTS for Moonlight [L9] and 10 m for LNSS
  at FOC [L19]; the LunaNet specification is 40 m (95%) [L2]. User accuracy
  "tens to ~100 m": **supported** for lunar users (rover < 10 m, lander < 50 m,
  LLO orbiter < 100 m, 95%, [L9]); no target exists for L1.
- GPS signal-in-space error "sub-meter": **close.** 2022 constellation URE
  1.13 m (95%), i.e. ~0.6 m 1-sigma ([G14]); the specification is ≤ 7.0 m (95%)
  ([G13]).
- GPS main-beam half-angle "~21 deg": **supported with a nuance.** 21.3 deg is
  the half-power figure [G10]; the SSV reference off-boresight angle is
  23.5 deg at L1 [G12].
- JAXA LNSS: baseline 8 satellites in two ~12 h ELFOs [L18]; the 24 h ELFO
  belongs to ESA's Moonlight, not LNSS [L19].

## Process notes

- Answers given in chat on 2026-12-10 were from memory, flagged as such.
- The narrow-cone geometry check was done on 2026-12-11
  (`experiments/lunar_pnt_dop/lunarPntDopCheck.m`, run
  `runs/lunar_pnt_dop/20261211_001354`). The ~6x figure is replaced by the DOP
  values above; the 1/theta^2 scaling holds.
