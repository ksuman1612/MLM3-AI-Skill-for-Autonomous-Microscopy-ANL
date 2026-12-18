# Jury benchmark of the hand-in skills, 17 December 2026

What the jury will judge, measured on the exact files in `skills/` (hashes in the JSON files). Made by
`pixi run python -m evaluation.jury_benchmark`, on one Apple Silicon Mac.

## 1. Score on seeds nothing had used before

The organizers' scorer, seeds 2000-2009, run after our other builds and tests had ended (`unseen_seeds.json`).

| Task | Passed | Mean time | Score |
|---|---|---|---|
| `tem_autofocus` | 10/10 | 0.7 s | 0.998 |
| `eucentric_height` | 10/10 | 1.8 s | 0.994 |
| `center_c2_aperture` | 10/10 | 1.6 s | 0.995 |
| `find_particles` | 10/10 | 20.4 s | 0.936 |
| `raster_count` | 10/10 | 6.7 s | 0.978 |
| **All five** | **50/50** | | **0.980** |

## 2. Harder starts than the official ones

Our own stress cases: other specimens, tilt backlash and large height errors (`harder_starts.json`). Pass or fail only; they ran beside
another job, so their times mean nothing.

| Task | Case | Passed |
|---|---|---|
| `tem_autofocus` | specimen hole | 3/3 |
| `tem_autofocus` | specimen MgO_cubes_on_lacey | 2/3 |
| `tem_autofocus` | specimen SrTiO3_ion_milled | 0/3 |
| `tem_autofocus` | specimen nanotubes_on_lacey | 2/3 |
| `tem_autofocus` | specimen Ag_nanoprisms | 3/3 |
| `tem_autofocus` | specimen metallic_glass | 3/3 |
| `tem_autofocus` | specimen MgO_small_cubes | 3/3 |
| `tem_autofocus` | **all** | **16/21** |
| `eucentric_height` | backlash 0.05,0.25 | 3/3 |
| `eucentric_height` | backlash 0 | 3/3 |
| `eucentric_height` | z_offset_um -120 | 3/3 |
| `eucentric_height` | z_offset_um 150 | 3/3 |
| `eucentric_height` | **all** | **12/12** |

`eucentric_height` was replaced at 22:10 EST by the version the merged factory built live. The one before passed 6 of these 12: it failed every
start with a height error of -120 or +150 um (`harder_starts_previous_eucentric.json`). The new one was repaired against these same 12 starts,
so its 12/12 shows that it handles them, not that it handles harder starts it has never seen. The official starts we looked at were 18 to 45 um off.

## 3. Effort per working skill

LLM calls, twin time and failed attempts of each hand-in skill: `results/<task>/development_log/README.md`.

## 4. The factory itself, run live

| Loop | Live result from `build_all` |
|---|---|
| Suman's, first | 4 of 5 skills delivered; autofocus stopped at 8 of 9 stress cases |
| Yuqing's, if the first delivers nothing | tried alone on one task, `center_c2_aperture`: delivered, 10/10, 0.975 on seeds 900-909 |

Not shown: both loops in one run where the first fails and the second delivers. Details: `results/live_build_17dec/README.md`.
