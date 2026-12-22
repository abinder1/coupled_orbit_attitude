# Kalman-Bucy demo: realistic lunar-PNT measurement model (follow-up)

Status (2026-12-10): **deferred by Andrew**, to be added after the isotropic
Kalman-Bucy demo (`experiments/kalman_bucy/kalmanBucyDemo.m`, branch
`kalman-bucy-demo`) is bug-tested. Written so a future session can pick it up
without this conversation.

## Why this exists

The demo measures the positions of bodies 1-3 continuously, with noise power
spectral density R = (10 m)^2 x 10 s per axis, isotropic, and no receiver clock.
Andrew asked how a lunar GNSS-like constellation would serve a user near
Earth-Moon L1, and specified that the user then relies on **sidelobe /
over-the-limb signals**. The constellation's antennas point at the Moon, so an
L1 user sees only the signal spilling past the lunar limb, the same situation as
a GEO satellite using GPS sidelobes past the Earth. Conclusion: the isotropic,
clock-free R is optimistic for an L1 user. Andrew asked to add an anisotropic R
and a clock state later.

## Reasoning and numbers

All geometry below is computed from the stated radii; the radii themselves are
partly from memory (see "Assumptions and sources").

| Quantity                         | Value                          | How obtained                                                                              |
| -------------------------------- | ------------------------------ | ----------------------------------------------------------------------------------------- |
| Earth-Moon distance              | 384,400 km                     | `ScenarioConfig.length_scale`                                                             |
| L1 distance from Moon center     | 0.151 x 384,400 = ~58,000 km   | CR3BP L1 with mu = 0.01215 (gamma ~0.1509)                                                |
| Moon radius                      | 1,737 km                       | standard value                                                                            |
| Lunar constellation orbit radius | a few thousand to ~9,000 km    | **from memory**, elliptical lunar frozen orbits of Moonlight/LunaNet-type designs; verify |
| GPS orbit radius                 | 26,560 km (20,200 km altitude) | standard value                                                                            |
| GEO radius                       | 42,164 km                      | standard value                                                                            |

Sidelobe geometry, half-angle of the transmitter shell as seen by the user
(asin(shell radius / user distance)):

| Case                            | Shell half-angle                | Blocking body half-angle               |
| ------------------------------- | ------------------------------- | -------------------------------------- |
| GEO user, GPS shell             | asin(26,560 / 42,164) = ~39 deg | Earth: asin(6,378 / 42,164) = ~8.7 deg |
| L1 user, lunar shell (9,000 km) | asin(9,000 / 58,000) = ~9 deg   | Moon: asin(1,737 / 58,000) = ~1.7 deg  |

Path lengths are similar (L1: ~50,000-67,000 km; GEO to GPS: ~50,000-69,000 km),
so free-space loss is comparable; link budget then depends on the unknown
off-axis transmit gain and receiver sensitivity.

Consequences of the narrow (~+/-9 deg) cone:

1. **Transverse position** (perpendicular to the Moon line of sight) is resolved
   only through the spread of directions: roughly range error / sin(9 deg), ~6x,
   before counting satellites in view.
2. **Radial position and receiver clock nearly degenerate**: with all lines of
   sight almost parallel, a clock offset mimics a radial shift. The dilution
   grows roughly as 1/theta^2 for small cone half-angle theta (heuristic, not
   derived; check by building the snapshot G-matrix and its DOP).
3. Snapshot fixes would be poor; continuous tracking with dynamics (Kalman-Bucy)
   is what makes it usable.
4. **Mitigation**: at L1, Earth GNSS lies in roughly the opposite direction.
   Those signals are much weaker (~326,000 km), but combining them gives lines
   of sight ~180 deg apart and breaks the radial-clock degeneracy.

## Proposed model changes (not yet designed with Andrew; ask before choosing)

1. **Anisotropic R per body** (still a PSD, units m^2 s): in a frame with e_r
   along the Moon-to-user line of sight, R_body = C' diag(sigma_r^2, sigma_t^2,
   sigma_t^2) C * tau, with sigma_t / sigma_r ~ 1 / sin(theta), theta the cone
   half-angle. C rotates with the user's position, so H stays constant but **R
   becomes state/time dependent**. The robust form (eq:kb-robust) assumes
   constant H and R: with time-varying R, K-dot gains an extra term, K-dot =
   P-dot H' R^-1 - P H' R^-1 R-dot R^-1, and R(x)-dependence breaks the
   derivation (R must then be evaluated along a known reference, e.g.
   R(x_ref(t)), to stay a function of time only). Update
   `coa.filter.kalmanBucy.robustRhs` and the LaTeX if this is pursued.
2. **Clock state**: pseudoranges instead of position fixes, h = ||r_sat - r|| +
   c\*b, adding bias b and drift d per receiver (one shared receiver clock per
   body, or per vehicle). Standard two-state clock model with process-noise PSDs
   from Allan-variance coefficients (h_0, h\_-2); values for a space-grade
   oscillator must be sourced. This makes h nonlinear and H state dependent,
   which the current robust form does not support (it needs constant H): either
   linearize about a reference trajectory (H(x_ref(t)), time-varying, then the
   K-dot term above applies) or revisit the integration approach (e.g. the
   split-step integrator that was dropped in favour of built-ins).
3. Simpler intermediate option: keep position-fix measurements but use the
   DOP-derived anisotropic R (no clock state), i.e. treat the receiver's
   snapshot solution as the measurement.

## Assumptions to state in any write-up

- L1 user served by a Moon-pointing constellation through over-the-limb signals
  only (Andrew's stipulation, 2026-12-10).
- Constellation radius ~9,000 km (upper end); smaller radii narrow the cone
  further.
- Isotropic signal-in-space error; no multipath, no ionosphere at L1.
- Link closure assumed; availability (number of satellites in view past the
  limb, duty cycle) not modelled.

## Sources: status

Nothing in this note is verified against literature yet. Values marked "from
memory" and the following claims need sources (and per Andrew's rule, every
paper found or cited goes into Zotero, PDF attached when available):

- GOES-R GPS receiver performance at GEO using sidelobes (the claim that it
  beats its specification).
- MMS navigation with weak GPS signals out to ~25 Earth radii.
- NASA LuGRE (2025) Earth-GNSS tracking at lunar distance.
- ESA Moonlight and NASA LunaNet / LANS: orbits (elliptical lunar frozen orbits,
  radii), signal-in-space error targets (~10 m class was recalled), user
  accuracy targets (tens to ~100 m recalled).
- GPS broadcast ephemeris/clock accuracy (sub-meter signal-in-space error).
- GPS transmit antenna main-beam half-angle (~21 deg at L1 recalled) for the GEO
  comparison.

## Process notes

- Answers given in chat on 2026-12-10 were from memory, flagged as such.
- The narrow-cone geometry argument is the load-bearing point; verify it
  numerically (DOP of a sampled constellation seen from L1) before relying on
  the ~6x and 1/theta^2 figures.
