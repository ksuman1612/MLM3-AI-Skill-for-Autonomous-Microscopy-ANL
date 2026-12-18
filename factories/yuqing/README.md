# Yuqing's agentic skill factory

**Written by Yuqing Huang.** Everything under `factories/yuqing/` is her work: the loop, the workbench, the
prompts, the configs and the delivered skills. This folder is a copy of `skill_factory/` from her branch
`origin/skill-factory-particles` (commit `5d82dd6`), without her 13 MB of run logs. `RUNS.md` lists those runs and
how to fetch them. `PROVENANCE.md` records what each number is worth and must be read before quoting any of them.
`README_yuqing.md` is her own write-up of the challenge and of her design.

**This is a second factory, not part of `factory/`.** The repository's own factory lives in `factory/` and is what
`CLAUDE.md` describes. Nothing here imports it except the strict checker (below), and nothing in `factory/` imports
this. The two produce skills for the same bench and can be compared, but they are separate programs with separate
prompts, configs and run folders. Folding this into `factory/` as a `--mode agentic` is future work; it was not
attempted.

In the comparison run on 17 December it was the only loop that never collapsed on a task, and the most expensive.

## How it differs from `factory/`

| | `factory/` | `factories/yuqing/` |
|---|---|---|
| LLM's part | one reply per call: it writes a skill, the factory runs it and replies with evidence | one agentic session per call: Claude Code works at a workbench for up to an hour, deciding what to measure |
| LLM's tools | none; it only writes the file | `../tool probe \| test \| offline \| budget`, its only allowed shell command, inside its own workspace folder |
| Twin access | the factory alone touches the twin | the session runs its own probes on development seeds, against a twin-time budget (3600 s per task) |
| Saved evidence | per-call reply and ledger | saved frames and per-frame ground truth the session re-analyses offline for free |
| Sibling skills | each skill stands alone | an accepted skill may be called by a later one (`eucentric_height` loads `tem_autofocus`, `find_particles` loads `raster_count`) |
| Guards | `factory/checker.py`, strict, blocking | `factory/static_check.py`, looser, plus a runtime proxy (`proxy.py`) that refuses forbidden controls, plus an LLM reviewer (Sonnet) that judges hard-coded answers, truth reading and check gaming as `clean` / `suspect` / `cheat` |
| Stopping | `--calls`, or three versions without improvement | dev 5/5 then held-out 4/5 to accept, 3 attempts without progress or 8 in total, plus `stop_same_failure` and `on_cheat` in v5 |
| Interruption | rerun | `--resume` continues a `*_all` folder: finished tasks are kept, a task stopped after its draft continues from the draft |
| Knowledge | `knowledge/`, hand-curated | `knowledge/INSTRUMENT_NOTES.md`, written by the factory itself across tasks and filtered by the reviewer |

`factory/README.md` has the full per-skill workflow and the settings table. `FACTORY_SPEC.md` has the design.

## Run it from this repository

No copying into `MLM3_Challenges/` any more. `mlm3` and EDMORE come from the environment, which pixi's activation
sets (`PYTHONPATH`, `EDMORE`). Every subprocess uses `sys.executable`, so there is no `../.venv/bin/python`.

```
cd factories/yuqing

pixi run python -m factory --help                 # and `<subcommand> --help`
pixi run python -m factory run --task all --config configs/v5.json [--deliver] [--port 7540]
pixi run python -m factory run --task tem_autofocus --config configs/v5.json --port 7540
pixi run python -m factory bench skills --first-seed 800 --seeds 10 --fresh-twin --port 7540
pixi run python -m factory strict-check --skill skills/tem_autofocus.py
pixi run python -m factory report                 # needs factory_runs/, which is only on her branch
```

`run` needs a twin on the port and starts none itself; `bench --fresh-twin` starts and stops its own. The default
port is 7524, the GUI twin's, so give `--port` whenever anything else on the machine uses a twin. `run --port` also
sets the port for every seed run the workbench starts, through `FACTORY_TWIN_PORT`.

A `run` makes LLM calls through the `claude` CLI (`claude -p --bare`; with a Claude Code subscription login set
`FACTORY_CLAUDE_BARE=0`). Developer model `claude-opus-5-5`, reviewer `claude-sonnet-5-5`, both named in
`configs/*.json`. `bench`, `report` and `strict-check` make none.

### What it costs

Per accepted skill, from the `cost_usd` of each run's `summary.json` (see `RUNS.md` for the table): $0.15 to $7.03,
mostly $1.5 to $7 once the workbench was switched on in v2, because the cost is the developer's turns at the
workbench (33 to 253 turns). A task that does not converge costs more than one that does: the v4
`center_c2_aperture` spent $13.35 over 6 calls and 310 turns and was never accepted. A whole five-task `run --task
all` is therefore roughly $20 to $35. The cost columns are lower bounds: a call cut off at the time limit never
reports its own cost and is estimated from its transcript (`recount` in each `summary.json`).

### Portability

Teammates run Windows, so the POSIX-only and macOS-only spots were replaced. `pytest tests/test_portable.py`
covers this folder and passes with no `PENDING` entries. The twin lock is now a file created exclusively under the
system temp folder holding the holder's pid; the LLM call and the bench twin are stopped with `taskkill /F /T` on
Windows and the process group elsewhere; the workbench wrapper is `tool.cmd` on Windows and `tool` on POSIX, with
the permission pattern and the `../tool` in the prompts following the same name; `machine()` reads `sysctl` only on
macOS; and every text file is opened with `encoding="utf-8"`. **Windows itself has not been tested**, only that
nothing POSIX-only is left.

## The strict checker, as a report

A skill this loop accepts is now also run through this repository's `factory/checker.py`, and the verdict is
written into the run's `summary.json` as `strict_checker: "ok"` or the list of violations (and added to `flags`
when it is not ok). `factory strict-check --skill <file>` runs the same check on a file.

**It reports, it does not block, tonight.** Her own `factory/static_check.py` allows `importlib`, `pathlib`, `json`
and `getattr`, and her skills import each other as siblings, loaded by path from their own folder
(`find_particles` loads `raster_count`, `eucentric_height` loads `tem_autofocus`). The strict rules forbid all of
that. On the delivered skills:

| skill | `strict_checker` |
|---|---|
| `tem_autofocus` | ok |
| `center_c2_aperture` | ok |
| `raster_count` | ok |
| `eucentric_height` | `importlib.util`, `pathlib`, `__file__` |
| `find_particles` | `importlib.util`, `pathlib`, `__file__` |

Her sibling-import design conflicts with the strict rule by construction, so **the team has to decide** which rule
set the hand-in follows. Making the gate blocking would reject two of five delivered skills tonight. Her static
check was deliberately not rewritten.

## Known issues

**Two primer lines come from a bench seed.** `configs/v5.json`, item 59 of `_change_from_v4.1`, entries (7) and (8),
records that the v5 primer is "the v4 primer plus six lines", two of them "from the worker's seed-305 study". They
are in `factory/prompts/tem_primer_v5.md:83-86`:

> - Defocus fringes can make an object look larger than it is (by an amount that depends on defocus and contrast),
>   so objects just outside a size limit may pass it; check by measuring the same objects at two defocus values.
> - A faceted crystal may show dark edges and a lighter interior, so a threshold can break one object into bars or
>   an empty outline; check whether neighbouring pieces close into one outline before counting or measuring them.

Seed 305 is a bench seed. Both lines read as general microscope physics, and both are written as a hypothesis to
check rather than as a value to use, which is how the primer is meant to be written. But they were found by
studying one bench seed's answer key, so the question is open: **general microscope knowledge, or knowledge of that
seed?** Nothing was changed; the same entry (7) records that the v4.1 particle section was dropped for exactly this
reason ("its 3-D size line (taken from the seed-305 answer key)"). This needs the operator's ruling before the
primer is used for a scored run.

**The organisers' `find_particles` key.** Her own evaluation scores `find_particles` in the true view
(`evaluations.py`), because the key used to ignore the twin's hidden stage error and the bench scored about 0 for
any skill. `PROVENANCE.md` records that the organisers fixed this on 17 December; her bench folders from before
that date are superseded.

**The outer loop never ran.** `factory/optimize.py` has never chosen a version. v0 to v5 were each written by hand
from failure analysis, so every version comparison is one run per version, not a search result.

**Cost accounting.** See above: lower bounds.

**`factory report` cannot run on this branch.** It reads `factory_runs/`, which stays on her branch, and raises a
bare `FileNotFoundError` for `factory_runs/summary.csv`. Fetch the runs first (`RUNS.md`) or read her
`summary.csv` directly. Her code was left as it is.

## Not verified here

- A full agentic `run` on any task. That costs LLM calls; this merge made none.
- Windows. Only the static portability scan.
- `--resume`.
- Her own `factory/static_check.py`, `proxy.py`, `audit.py` and `optimize.py` logic, which is unchanged.
