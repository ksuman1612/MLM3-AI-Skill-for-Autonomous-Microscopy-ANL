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
