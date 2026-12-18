# `python -m factory` with Suman Kumari's loop as the frame, checked without an LLM call

No LLM call was made. A stub client (`tests/stateless_stub_llm.py`) replaced both backends of the loop, the
Anthropic API (`--llm api`) and the Claude Code CLI (`--llm cli`). The CLI backend itself was tested with
`subprocess.run` replaced by a fake that returns a canned JSON reply.

Reproduce (twin ports 7611 and 7613 must be free):

```
git show origin/skill-factory-c2-aperture:skill_factory/skills/center_c2_aperture.py > suman_c2.py
pixi run python -m tests.stateless_frame_check --port 7611 --skill suman_c2.py --out results/stateless_frame_check
pixi run python -m pytest tests -q
pixi run python -m factory.selftest --port 7612
pixi run python -m factory all --dry-run --llm cli
```

| file | what it shows |
|---|---|
| `console.log` | the five checks as they ran, one `CHECK <name>: PASS/FAIL` line each |
| `evidence.json` | per check: exit codes, run status, versions, scores, the CLI command's tools, per stress case |
| `dry.log` | the plan for all five tasks, with the seed guard result of each |
| `pytest.log`, `selftest.log` | the offline tests and the self-test of the single loop |

Results:

- `dry_run` PASS. Five plan lines, every seed guard ok. find_particles uses train 1-3 and holdout 21-23.
- `c2_end_to_end` PASS. `python -m factory center_c2_aperture --llm cli`, fresh twin: v001 (her skill) train 3/3,
  holdout 3/3, score 0.99; v002 refused by `factory/checker.py` (getattr); "success (score stopped improving)";
  delivered file written; twin port free before and after.
- `cli_images` PASS. The real repair prompt of that run, given to the CLI backend: its camera thumbnail became
  `image1.png` in the call's own folder, the prompt names it, `--tools Read --allowedTools Read(./**)`.
- `find_particles` PASS. The new task file loads, its seeds pass the guard, and a stub version that returns no
  positions runs on train seed 1 (true 212 particles, F1 0.0), then the loop stops at its one-version limit.
- `stress_stage` PASS (the stage runs). The hand-in `skills/eucentric_height.py` on two stress cases of seed 6:
  tilt backlash 0.05,0.25 on a second fresh twin passed (end 0.05 um); a +150 um height error failed
  ("no usable correlation after relocations", start 143 um). That failure is a finding about the skill.
- pytest: 29 passed. Self-test: pass rate 1.00.

Absolute paths in these files were replaced with `<repo>/`, `<home>`, `<scratchpad>` and `<temporary folder>`.
