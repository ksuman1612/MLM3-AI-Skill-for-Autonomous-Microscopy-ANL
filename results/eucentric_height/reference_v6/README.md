# Hand-made v6 (`reference/eucentric_height_handmade_v6.py`): benchmark

Superseded by v7 (`../reference_v7/README.md`): same success on the development seeds, plus a self-check, worst error 0.10 um instead of 0.31.

Not factory output. These runs give the factory's skill something to beat. Development seeds only; the production seeds
(exam 601-640, check 700-704) were never used.

| Run | Twin | Seeds | Success | Mean time | Worst final error | Score | File |
|---|---|---|---|---|---|---|---|
| 17 Dec | headless, fresh at start, Z carried over between seeds | 1-5, 21-35 | 20/20 | 13.5 s | 0.31 um | 0.957 | `dev_seeds_headless_chained.txt` |
| 16 Dec | GUI open, sample inserted by hand after an interrupted run | 1-5 | 3/5 | 64.7 s | 25.1 um | 0.494 | `gui_twin_seeds1-5_bench.json` |

**How:** `evaluation/diag_eucentric.py` uses the official `prepare` and `check` from `mlm3/skills.py` and prints the
skill's own log (magnification, reading, clean or not, peak quality, wrap limit) and the true error after every Z move.
The 16 Dec run is the official bench (`python -m mlm3.skills`), which records only pass or fail.

    TWIN_PORT=7540 python evaluation/diag_eucentric.py <MLM3_Challenges dir> reference/eucentric_height_handmade_v6.py 1 2 3 4 5 21 22 ...

**What it shows:**
- 19 of 20 seeds needed one reading and one Z move. Seed 23 started at 0.24 um, found no clean signal at 20 kx or
  5 kx, read it at 100 kx, and took 39 s.
- On 16 Dec seeds 1 and 2 stopped partway (63.5 -> 25.1 um, -38.1 -> -17.2 um) and reported success. On 17 Dec seed 1
  started at 63.4 um and was corrected to -0.09 um. The start size is therefore not the cause; the GUI twin's state is
  the likely one, not proven.
- The GUI makes a run about 5 times slower. Score with a headless twin.
