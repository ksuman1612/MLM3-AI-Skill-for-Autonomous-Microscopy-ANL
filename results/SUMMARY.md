# Development runs

Made by `python -m factory.report` from the `ledger.json` files. Twin time is the clock time of all tests on the
twin (start-up, preparation, skill runs, exam). It does not include waiting for the LLM.

| Task | Run | Model | Iterations | Experiments | LLM calls | Output tokens | Twin time | Chosen | Final success (exam) | Exam score |
|---|---|---|---|---|---|---|---|---|---|---|
| `center_c2_aperture` | run1_from_nothing | claude-opus-5-5 | 2 | 2 | 4 | 47,503 | 8 min | v02 | 0 % | 0.000 |
| `center_c2_aperture` | run2_repair | claude-opus-5-5 | 1 | 0 | 1 | 11,967 | 10 min | v01 | 100 % | 0.972 |
| `eucentric_height` | 20261215-210258-eucentric_height | claude-opus-5-5 | 2 | 1 | 3 | 28,968 | 26 min | v03 | 100 % | 0.935 |
| `find_particles` | 20261215-213353-find_particles | claude-opus-5-5 | 3 | 3 | 6 | 126,335 | 28 min | v04 | - | - |
| `find_particles` | 20261215-231920-find_particles | claude-opus-5-5 | 3 | 0 | 3 | 40,040 | 45 min | v03 | 90 % | 0.845 |
| `raster_count` | 20261215-221000-raster_count | claude-opus-5-5 | 1 | 2 | 3 | 30,113 | 31 min | v03 | 95 % | 0.839 |
| `tem_autofocus` | run1_from_nothing | claude-opus-5-5 | 1 | 0 | 1 | 9,227 | 13 min | v01 | 100 % | 0.965 |
| `tem_autofocus` | run2_repair | claude-opus-5-5 | 5 | 0 | 5 | 87,391 | 73 min | v02 | 100 % | 0.957 |

## What it cost per skill

| Skill | Runs | LLM calls | of these experiments | Input tokens | Output tokens | List price | Waiting for the LLM | Twin time |
|---|---|---|---|---|---|---|---|---|
| Autofocus | 2 | 6 | 0 | 93,369 | 96,618 | $2.68 | 14 min | 85 min |
| Eucentric height | 1 | 3 | 1 | 40,194 | 28,968 | $0.88 | 5 min | 26 min |
| C2 aperture | 2 | 5 | 2 | 92,034 | 59,470 | $1.90 | 9 min | 19 min |
| Find particles | 2 | 9 | 3 | 277,975 | 166,375 | $5.50 | 26 min | 72 min |
| Raster count | 1 | 3 | 2 | 34,929 | 30,113 | $0.86 | 5 min | 31 min |
| **Total** | 8 | 26 | 8 | 538,501 | 381,544 | $11.83 | 59 min | 234 min |

List price is what the calls would cost over the API. Not counted: work by hand on the twin, above all for find particles, and the official checks.
find_particles run 2 was scored with the hidden stage error taken out. That was not the official rule when it was made.

## `center_c2_aperture`, run1_from_nothing

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v02 | ok | 0.000 | - | - |
| v04 | ok | 0.000 | - | - |

## `center_c2_aperture`, run2_repair

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v00 | ok | 0.000 | - | - |
| v01 | ok | 0.972 | 100 % | - |

## `eucentric_height`, 20261215-210258-eucentric_height

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v02 | line 318: setattr is not allowed; line 321: setattr is not allowed; line 322: setattr is not allowed | - | - | - |
| v03 | ok | 0.927 | 100 % | - |

## `find_particles`, 20261215-213353-find_particles

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v04 | ok | 0.000 | - | - |
| v05 | ok | 0.000 | - | - |
| v06 | ok | 0.000 | - | - |

## `find_particles`, 20261215-231920-find_particles

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v01 | ok | 0.351 | - | - |
| v02 | ok | 0.868 | 53 % | - |
| v03 | ok | 0.842 | 100 % | - |

## `raster_count`, 20261215-221000-raster_count

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v03 | ok | 0.904 | 100 % | - |

## `tem_autofocus`, run1_from_nothing

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v01 | ok | 0.967 | 100 % | - |

## `tem_autofocus`, run2_repair

| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |
|---|---|---|---|---|
| v00 | ok | 0.966 | 100 % | 22 % |
| v01 | line 206: getattr is not allowed | - | - | - |
| v02 | ok | 0.967 | 100 % | 67 % |
| v03 | ok | 0.958 | 100 % | 67 % |
| v04 | ok | 0.969 | 100 % | 67 % |
| v05 | ok | 0.959 | 100 % | 67 % |

Specimens never shown to the LLM: 92 % passed, mean 21.5 s.

## Development runs of the hand-in skills (17 December)

The five files in `skills/` come from teammates' factories, not from the runs above. Each row is the run that wrote the
file; the linked README gives the source file of every number and which attempts failed and why.

| task | factory, run | iterations | LLM calls | tokens in / out | twin time | success in the run | official bench, seeds 900-909 | hand edit after the run | log |
|---|---|---|---|---|---|---|---|---|---|
| tem_autofocus | Suman, `20261217-133446` (`4db5a70`) | 5 versions | 6 (1 draft, 4 repairs, 1 lessons) | 53,159 / 85,030 | 9.0 min | train 3/3, holdout 3/3; after: 5/5 + 40/40 | 10/10, 0.9977 | yes (`getattr` removed) | [README](tem_autofocus/development_log/README.md) |
| eucentric_height | Suman, `20261217-135942` (`4db5a70`) | 6 versions | 7 (1 draft, 5 repairs, 1 lessons) | 54,302 / 85,927 | 8.5 min | train 3/3, holdout 3/3; after: 5/5 | 10/10, 0.9944 | none | [README](eucentric_height/development_log/README.md) |
| center_c2_aperture | Suman, `20261217-003146` (`6619bca`) | 4 versions | 5 (1 draft, 3 repairs, 1 lessons) | 41,769 / 56,680 | 10.6 min | train 3/3, holdout 3/3; after: 10/10 | 10/10, 0.9947 | none | [README](center_c2_aperture/development_log/README.md) |
| find_particles | Yuqing, `20261217-045338_v4_all` (`5d82dd6`) | 1 attempt | 1 session (188 turns) + 1 review | 11,337,447 / 116,675 | 27.0 min | dev 5/5, held-out 5/5, final 5/5 | 10/10, 0.9380 | yes (`raster_count` pasted in) | [README](find_particles/development_log/README.md) |
| raster_count | Yuqing, `20261217-045338_v4_all` (`5d82dd6`) | 1 attempt | 1 session (129 turns) + 1 review | 11,690,451 / 126,085 | 10.9 min | dev 5/5, held-out 5/5, final 5/5 | 10/10, 0.9783 | none | [README](raster_count/development_log/README.md) |

Yuqing's token counts include cache reads; Suman's do not (hers are listed apart in each README). Her twin times are summed
over every twin event of the run's `log.jsonl`; the factory's own `twin_seconds_dev` is lower (1446 s and 614 s).
