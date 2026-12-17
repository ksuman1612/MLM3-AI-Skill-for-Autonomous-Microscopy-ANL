# Hand-made v7 (`reference/eucentric_height_handmade_v7.py`): benchmark

Not factory output. v7 = v6 plus three changes, each found in a run logged here:

1. **Defocus kick.** Near the eucentric height the specimen is also in focus and shows almost no contrast, so a reading
   there was weak (v6 walked through 5 kx and 100 kx: 39 s on seed 23). v7 defocuses the objective by 5 um while
   measuring and restores it at the end. A lens change does not move the picture under stage tilt.
2. **Check after every correction.** The run ends `verified` only when a clean check reading is below 1 um.
   A clean reading below 0.25 um whose direction is unreliable counts as settled, not as wrapped (v6 sent it to 5 kx).
3. **Backlash-free tilt pair.** The twin loses tilt only when the goniometer reverses (`calibration.Stage.tilt`). v7
   overshoots to -(alpha + 0.3 deg) and comes back up, so the -alpha -> +alpha step keeps one direction. Before this,
   doubled backlash left as little as a fifth of the tilt and one check read 0.47 um on a true error of 0.

All runs: headless twins, official `prepare` and `check`, `evaluation/diag_eucentric.py`, seeds chained on one twin.
Development and stress seeds only; production seeds (601-640, 700-704) never used.

| Run | Seeds | Success | Verified | Mean time | Worst final error | File |
|---|---|---|---|---|---|---|
| Normal backlash, twin alone | 1-5, 21-35 | 20/20 | 20/20 | 13.2 s | 0.10 um | `dev_seeds_solo.txt` |
| Doubled backlash (0.05-0.25 deg) | 1-8, 21, 22 | 10/10 | 10/10 | (shared CPU) | 0.06 um | `stress_doubled_backlash.txt` |
| Backlash off (v7 before change 2's last fix) | 1-8, 21, 22 | 10/10 | 10/10 | (shared CPU) | 0.19 um | `stress_backlash_off_v7b.txt` |
| Start pushed +150 / -120 um | 6-8 each | 6/6 | 6/6 | (shared CPU) | 0.24 um | `stress_large_start.txt` |

Score on the 20 development seeds: 0.958 (v6: 0.957, worst error 0.31 um, never verified).

**Known limits.**
- Stress-run times are not comparable: up to four twins shared the laptop. Only the first row is timed alone, and the
  twin page crashed and reset after seed 5 (seeds 1-5 took ~16 s, seeds 21-35 on the reset twin ~10-12 s).
- Starts above ~130 um: one check read -0.07 um on a true -0.32 um (final 0.24 um). Not explained; such starts are
  beyond the +-75 um seen on the official seeds.
- `verified` is the skill's own judgement. In these runs it was never True on a failed seed, but that is 46 runs, not a proof.
