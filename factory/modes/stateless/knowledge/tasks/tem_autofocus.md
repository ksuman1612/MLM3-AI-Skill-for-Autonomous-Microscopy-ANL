- Result: a 1-frame skill passed 6/6 seeds (train + holdout) with final |defocus| 1.5-5.6 nm (tolerance 50 nm), ~3.1 s,
  score ~0.989. One frame is the floor; further speed-ups are worth < 0.003.
- Instrument facts (same on every seed):
  - The defocus readback is relative (reads 0 at start), but its steps equal true defocus steps with slope 1 to < 0.1 %.
  - True start defocus lies within ±3 um, so a +5 um jump always gives true |df| in 2-8 um with a known sign.
  - Thon-ring analysis assumed 300 kV (fallback when HT could not be read) and Cs 2.7 mm. The upper k limit kept the Cs
    phase small, and the ~0.3 nm pixel at ~200 kx gave enough rings.
- Thon |defocus| estimator: correlate the detrended (degree-4 polynomial, sqrt(count)-weighted) log radial profile with
  sin^2(pi*lambda*df*k^2 + 0.07) templates, using 800 log-spaced df from 0.12 to 10 um and parabolic refinement.
  Skip candidates whose rings would be under-sampled.
  - Reliable at true |df| >= ~1.8-2 um: rho ~0.9, error = constant bias -33.6 nm (spread ±4.5 nm, no trend over 2.4-7.5 um).
  - Unreliable near focus (|df| < ~1.2 um): false readings of ~1.8-2.4 um with rho 0.3-0.42.
  - Gate on rho >= 0.6.
  - The bias belongs to this exact analysis (template phase, assumed kV/Cs, band). Recalibrate it if the code changes.
- Working procedure (v005):
  1. Read the defocus readback d0. Write d0 + 5 um and take one 512 px frame (exposure 0.2 s).
  2. Compute the spectrum and the Thon fit, giving E+.
  3. If rho >= 0.6, set r* = 5 um - E+ + (-33.6 nm). If |r*| <= 3.6 um, write d0 + r* and stop.
  4. Otherwise run the fallback:
     - Take a frame at -5 um and form r* = -(E+ - E-)/2, where the bias cancels.
     - Check that csum = (E+ + E-)/(2S) lies in [0.986, 1.002]; train seeds gave 0.9931-0.9938 (= 1 + bias/S).
     - Vacuum or weak rings: move the stage 2-4 um and retry.
     - Last resort: joint fine CTF fit (below).
- Failures seen:
  - v001 used small steps near focus and trusted false Thon readings. A ring-bearing "verification" frame threw away a
    correct fine fit (ended at -1.8 um).
  - v002 fitted the Thon scale from the ± pair sum and divided by it, which turned the constant bias into a 6-17 nm
    error. It passed only because a 3-frame fine stage fixed this.
- Fine CTF fit (worked in v002, within ~12 nm; unused since v003):
  - Frames at r* and r* ± h, with h ≈ 0.9 rad at the band edge (80-400 nm).
  - Joint fit of P_i(k) = N(k) + B(k) sin^2(pi*lambda*k^2*(r_i - r*) + phi) over a 4 nm grid.
- Vacuum or hole detection (rho < 0.6 plus a flat low/high spectrum ratio) and the stage-move retry never triggered on
  the 6 seeds (unconfirmed).
- Gold particles: the ±5 MAD clipping was enough. No particle masking was needed.
