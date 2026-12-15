# Development runs

Made by `python -m factory.report` from the `ledger.json` files. Twin time includes starting the twin.

| Task | Run | Model | Iterations | LLM calls | Output tokens | Twin time | Chosen | Final success (exam) | Exam score |
|---|---|---|---|---|---|---|---|---|---|
| `tem_autofocus` | run1_from_nothing | claude-opus-5-5 | 1 | 1 | 9,227 | 13 min | v01 | 100 % | 0.965 |
| `tem_autofocus` | run2_repair | claude-opus-5-5 | 5 | 5 | 87,391 | 73 min | v02 | 100 % | 0.957 |

**Total per task**

| Task | Iterations | LLM calls | Output tokens | Twin time |
|---|---|---|---|---|
| `tem_autofocus` | 6 | 6 | 96,618 | 85 min |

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
