# SPEC: `center_c2_aperture` skill

## 1. Role
A TEM operator's routine that centres the C2 (condenser) aperture, run by the bench with no LLM and no `twin.*`
calls.

## 2. Expectation
```python
skills.evaluate(ROOT / "skill_factory" / "skills", seeds=(1, 2, 3, 4, 5), tasks=["center_c2_aperture"])
```
**Pass:** misalignment metric < 0.01 at the end, on every seed (the metric is the aperture's distance from the true
optical centre in twin units; 1 unit = 20 µm of aperture travel, so the limit is 0.2 µm); run time well under 300 s.
**How the operator checks it:** the bench table (start, end per seed) and the factory's check plot (start vs end
metric per seed, with the 0.01 line).

## 3. Context
Classic method: spread and converge the beam with C2 intensity; when the aperture is centred the beam does not walk
sideways as it is spread/converged. Centre the converged spot with beam shift, spread it, bring it back to the
centre with the aperture screws; repeat.

**On this microscope that is not enough by itself (measured, below): the beam also walks with intensity when the
aperture is perfectly centred.** That walk is a fixed instrument property (beam shift coupled to intensity), the same
on every seed. The aperture must be set so that the measured walk equals this fixed walk, not zero.

## 4. Input
Bench start: Au on holey carbon, 20 kx, C2 intensity 0.457 (about crossover), C2 aperture (150 µm, inserted, not
retractable) off centre by 0.14–1.12 units on the factory's seeds, beam shift not centred (at 20 kx the converged
spot can start off the screen).

## 5. Parameters
**Measured on the twin (factory's own checks, 512 px, 0.05 s frames; facts, not code):**
- Crossover is at intensity ≈ 0.457. The beam is slightly elliptical (condenser astigmatism, do not touch).
- API: `m.optics.intensity` (C2 intensity), `m.optics.aperture_mechanisms.C2.position` (a `Point`, metres; 1 unit
  = 20e-6 m), `m.optics.deflectors.beam_shift` (a `Point`, metres; 2.5e-6 m moves the beam 2500 nm at the specimen).
  Beam shift x moves the image +x; beam shift y moves the image −y (rows grow downwards).
- At 8.3 kx a beam shift calibration gave ≈ 71.6 px per µm of beam shift. Spot finding: threshold at half the frame
  maximum and take the intensity-weighted centroid; check that the lit area does not touch the frame edge.
- To find a spot that is off the screen: spread to intensity XO − 0.06 at 8.3 kx (the disc then covers part of the
  frame), centre it with beam shift (about 14 nm of beam shift per pixel), then go back to XO.
- **Fixed beam walk (instrument calibration):** with the aperture truly centred, the beam moves 2000 nm at the
  specimen per unit of intensity change, in beam-shift direction (0.8, 0.6) (a microscope constant, "seen on the real
  Talos F200X"; the same on every seed). Checked at 8.3 kx: predicted (114.6, −86) px per unit intensity, measured
  (116.3, −84.9), (116.8, −81.4), (116.4, −85.4) px on seeds 1, 3, 5. Centring the walk to zero instead leaves
  0.11–0.25 units of error (fails).
- **Calibrate beam shift with large moves (±1 µm, about ±72 px at 8.3 kx), not small ones.** The target walk is
  computed through this calibration, so its error goes straight into the aperture. With ±0.3 µm moves (±21 px) the
  factory's first accepted skill passed dev 5/5 and held-out 5/5 but failed unseen seed 100 (end 0.041): there the
  ±0.3 µm calibration came out rotated by about 3° (target (118–126, −69…−80) px instead of (114.6, −86)), while the
  true walk with the aperture centred was (114.5, −86.0) as on every other seed. With ±1 µm or ±2 µm moves seed 100
  gave (114.5, −86.2) and seeds 1–5, 102, 103 stayed at (114.6, −86.0). Keep the move size at least ±0.8 µm.
- **The aperture's effect** on the walk is linear: about 500 px of centroid slope (per unit intensity) per aperture
  unit at 8.3 kx, measured by moving the aperture ±0.05 units. Measure it on each run (2×2 matrix).
- **C2 hysteresis matters at this accuracy.** The beam position depends on the direction of the last intensity change
  (up to ~10 nm). Approach every intensity from the same side (e.g. step to I − 0.03 first, then to I) except for the
  last point of a two-point slope; otherwise the residual was 0.007–0.012 (borderline fail). With one-sided approach:
  see below.
- **A procedure checked by the factory, from the bench start (seeds 1–5, 50–52): 8/8, end 0.0001–0.0039, 22–24 s** (with ±0.3 µm beam-shift moves; use ±1 µm).
  8.3 kx, 0.05 s. Find and centre the spot at XO (beam shift, calibrated 2×2 matrix from ±1 µm moves; ±0.3 µm failed seed 100, see above). Choose dI
  (start 0.12, ×0.85 until the disc at XO ± dI stays inside the frame; it ended 0.074–0.102). Slope = (centroid at
  XO + dI − centroid at XO − dI) / (2 dI). Target slope = beam-shift matrix × (0.8, 0.6) × 2000e-9 m. Measure the
  aperture matrix (±0.05 units), then Newton steps: aperture −= matrix⁻¹ × (slope − target), re-centre the spot with
  beam shift at XO; 2 steps were enough (the third changed nothing). Restore intensity and magnification.

| seed | start | after step 1 | after step 2 |
|---|---|---|---|
| 1 | 0.265 | 0.0002 | 0.0003 |
| 2 | 1.001 | 0.0110 | 0.0005 |
| 3 | 1.117 | 0.0103 | 0.0037 |
| 4 | 0.466 | 0.0015 | 0.0009 |
| 5 | 0.704 | 0.0116 | 0.0003 |
| 50 | 0.142 | 0.0010 | 0.0010 |
| 51 | 0.366 | 0.0033 | 0.0007 |
| 52 | 0.444 | 0.0016 | 0.0003 |

**Allowed:** C2 aperture position, C2 intensity, beam shift, magnification, exposure, image size. End with the
intensity and magnification as they were at the start. **Never touch:** HT, gun, other apertures, condenser
stigmators, gun/beam tilt alignments, stage tilt, the vendor `auto_functions`.
**When it fails:** if no spot is found, report it; never move the aperture more than 2 units from its start; return a
dict with the measured slopes and warnings.
