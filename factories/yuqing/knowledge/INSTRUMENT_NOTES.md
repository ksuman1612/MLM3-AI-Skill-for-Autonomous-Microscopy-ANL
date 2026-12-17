## Focus / contrast (tem_autofocus task, 200 kx start, Au on holey carbon; seeds 1-5)
- Start magnification reads nominal 190000 (task says "200 kx"); 512 px frame pixel 0.609 nm (field ~312 nm).
- 512 px, 0.1 s frame: 0.35-0.4 s wall time; field fully lit at start, median ~5700 counts.
- Mean counts rise linearly with defocus (~+100 counts per um, ~1.7 %/um): normalise contrast by the mean.
- Normalised contrast std/mean (central 3/4 of frame) has a single minimum at true focus (within ~5 nm on seeds 1-5); ~0.032 at focus, ~0.05 at -0.75 um, ~0.085 at +4 um. Curve is V-like at coarse scale (asymmetric: steeper on the overfocus side far out), near-parabolic within +-150 nm. Frame-to-frame repeat noise ~0.3 % of the value (~10 nm).
- Defocus readback offset to true focus is constant during a sweep; hysteresis is small (~6 nm jump after the first reversal, seed 1). Approaching each setting from below is enough.
