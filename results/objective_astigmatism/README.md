# objective_astigmatism

Not one of the organizers' five bench tasks: `factory/evaluate.py` gives it its own start and check (`CUSTOM`).

**Start** (`prepare_objective_astigmatism`): Au on holey carbon at 200 kx, `twin.randomize=<seed>`, then every
misalignment set to zero except the objective astigmatism, which is 2 to 8 times the seed's own (36 to 360 nm, seeded
direction). The stigmator reads (0, 0) at the start and the setting without astigmatism differs per seed, so a skill
cannot pass by returning the stigmator to a fixed reading. True defocus within +-300 nm of focus.

**Pass:** the twin's `objStig_nm` (two-fold astigmatism A1) below 5 nm, about what 0.2 nm information at 300 kV needs.

## Hand-made reference (`reference/objective_astigmatism_handmade_v1.py`)

Thon-ring fit in 24 angular sectors at 410 kx, 512 px, 800 nm underfocus; stigmator response from two probe steps of
0.015 units; Newton steps until the measured astigmatism is below 2.5 nm; focus and magnification restored.

| Seeds | Passed | End astigmatism | Mean time | Score | File |
|---|---|---|---|---|---|
| 1-13 (own harness, same start) | 13/13 | 0.4 to 2.8 nm | about 7 s | | `reference_v1_seeds1-13.txt` |
| 14-20 (`factory.evaluate`) | 7/7 | 0.4 to 1.6 nm | 8.3 s | 0.973 | `reference_v1_seeds14-20.json` |

Seeds 1-13 ran with a stopping tolerance of 4 nm first (seed 5 then ended at 4.3 nm), so the tolerance was lowered to
2.5 nm and seeds 5 and 7-13 re-run; the table gives the final version. Seed 19 started on a hole and found film after
moving the stage (20 frames, 15 s).

Measured on a Linux container with EDMORE 82263a1 and MLM3_Challenges c1c12eb (the versions in `setup.sh`), twin started
without `--headless` and its page opened in headless Chrome, so times may differ on a Mac.

No factory run yet: `pixi run python -m factory.loop objective_astigmatism --calls 5`.
