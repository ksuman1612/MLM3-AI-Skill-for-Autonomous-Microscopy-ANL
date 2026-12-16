# Development runs

Made by `python -m factory.report` from the `ledger.json` files. Twin time is the clock time of all tests on the
twin (start-up, preparation, skill runs, exam). It does not include waiting for the LLM.

| Task | Run | Model | Iterations | Experiments | LLM calls | Output tokens | Twin time | Chosen | Final success (exam) | Exam score |
|---|---|---|---|---|---|---|---|---|---|---|
| `center_c2_aperture` | run1_from_nothing | claude-opus-5-5 | 2 | 2 | 4 | 47,503 | 8 min | v02 | 0 % | 0.000 |
| `center_c2_aperture` | run2_repair | claude-opus-5-5 | 1 | 0 | 1 | 11,967 | 10 min | v01 | 100 % | 0.972 |
| `tem_autofocus` | run1_from_nothing | claude-opus-5-5 | 1 | 0 | 1 | 9,227 | 13 min | v01 | 100 % | 0.965 |
| `tem_autofocus` | run2_repair | claude-opus-5-5 | 5 | 0 | 5 | 87,391 | 73 min | v02 | 100 % | 0.957 |

**Total per task**

| Task | Iterations | LLM calls | Output tokens | Twin time |
|---|---|---|---|---|
| `center_c2_aperture` | 3 | 5 | 59,470 | 19 min |
| `tem_autofocus` | 6 | 6 | 96,618 | 85 min |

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
