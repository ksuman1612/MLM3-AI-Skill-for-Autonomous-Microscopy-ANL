# `--mode stateless` checked without an LLM call

Evidence that Suman Kumari's loop works as `factory/modes/stateless/` (see its README). **No real LLM call was
made**: the Anthropic key on this machine had no credit, so the loop ran with a stub client from
`tests/stateless_stub_llm.py` that returns her delivered `center_c2_aperture` skill on the first call and a
deliberately broken file on the second.

Reproduce (twin port 7561 must be free):

```
pixi run python -m tests.stateless_mode_check --port 7561 \
    --skill <her delivered center_c2_aperture.py> \
    --out results/center_c2_aperture/stateless_mode_check
```

The skill came from `git show origin/skill-factory-c2-aperture:skill_factory/skills/center_c2_aperture.py`.

| file | what it shows |
|---|---|
| `console.log` | the four checks as they ran |
| `evidence.json` | gate output, seed-guard messages, evaluation metrics, loop state |
| `evaluate/seed*.json` | her skill on her train seeds 1-3, fresh twin, through the mode's worker |
| `loop_run.json`, `loop_summary.md` | the stub run's own run folder (copied out of `runs/`, which is not committed) |
| `seed_ledger.jsonl`, `SEEDS.md` | the seed ledger the run appended to |

Results: gate PASS, seed_guard PASS, evaluate PASS (3/3 seeds, mean 1.4 s), loop PASS (v001 train 3/3, holdout
3/3, score 0.9957; v002 refused by `factory/checker.py` for `getattr`; status "success (score stopped
improving)").

Absolute paths in these files were replaced with `<repo>/` and `<temporary folder>`.
