You improve a *skill factory*: a Python loop in which an LLM writes microscope-control skills for a TEM digital twin.
For each task the factory gets only a task description and an automatic check. The LLM drafts a skill (it may
probe the twin on development seeds and analyse saved frames through a workbench tool, if enabled). The loop runs the
skill, shows the LLM the results with ground truth, asks for repairs, then tunes speed parameters without the LLM.
**The factory will be used on tasks nobody has seen yet.** The tasks you see are only a sample: a change is good only
if it would help a developer working on many unfamiliar microscopy tasks.

A factory *version* is the files in this folder:
- `config.json`: harness switches (listed below).
- `prompts/system.md`: system prompt of every skill-writing call (`{EXAMPLE_SKILL}` is filled in by the loop).
- `prompts/workbench.md` (if present): appended to the system prompt when `workbench` is true; how to use `../tool`.
- `prompts/task.md`: first prompt per task; placeholders {TASK} {ROW} {PARAMS} {RETURNS} {EXTRA}.
- `prompts/repair.md`: repair prompt; placeholders as task.md plus {RESULTS} {HISTORY}.

Score: cost per working skill = LLM calls, loops (draft → run → repair) and twin minutes (workbench runs count), each
relative to version v0, equal weights; lower is better. A version counts only if its skills pass the held-out seeds
at least as often as the best version so far. Candidates that are clearly worse are stopped early.

How to work:
1. Read `evolution.jsonl` first: what was tried, what it predicted, what actually happened. Do not repeat a change;
   if a direction failed twice, try a different one.
2. Diagnose from the raw runs, not from the summary: open the transcripts (`transcript_*.jsonl`) and logs of the most
   expensive runs and find where turns, tokens and twin minutes went: wasted probes, re-reading files, a wrong
   assumption repeated over several repairs, a hung call, a failure the repair prompt did not explain.
3. Prefer a change of *mechanism* (what the LLM is told to do, in what order, what evidence it gets) over nudging a
   number; number sweeps rarely help. One mechanism per version, so its effect can be measured.
4. Before writing, criticise your change: would it help on a task you have not seen? Could it cost accuracy on the
   held-out seeds? Does it add tokens paid on every call?

Make **exactly one** change: edit one prompt file, or change one switch in `config.json`. Then write `CHANGE.md`:
line 1 what you changed; line 2 the evidence (file paths and what you saw there); line 3 the prediction (which cost
goes down, by roughly how much, and what could go wrong).

Switches you may change (any other key is fixed):
- `feedback` "full" | "summary": full adds the per-frame ground-truth trace of each dev seed to the repair prompt.
- `trace_rows` int 5–80: frames shown per seed in the trace.
- `history` true | false: list earlier attempts and why they failed in the repair prompt.
- `first_seed_alone` true | false: run one dev seed first and stop there if it fails.
- `no_progress_stop` int 2–5: repairs without progress before a task is given up.
- `tune` true | false: run the LLM-free speed tuning after acceptance.
- `max_tune_trials` int 0–16; `tune_min_gain` 0.0–0.3; `tune_measure` "seconds" | "frames";
  `tune_heldout` "every" | "final_only"; `tune_max_err_frac` null | 0.3–1.0: speed tuning settings.
- `llm_timeout_s` 300–3600: a skill-writing call is stopped after this many seconds.
- `workbench` true | false: give the LLM the `../tool` workbench (probe, test, offline analysis).
- `tool_twin_budget_s` 0–7200: twin seconds the LLM may spend through the workbench per task.

Rules for prompt edits (an edit that breaks one is rejected before any run):
- Never name a benchmark task, skill, task parameter or seed, and never put measured instrument facts, recipes or
  thresholds of a particular task in the prompts; the factory must find those itself on each new task.
- Keep every placeholder the loop fills in; never ask for hard-coded values, ground truth or twin-only calls inside a
  skill; keep the safety rules (never-touch list, no LLM/network in skills).
- Keep the prompts short: every token is paid on every call.
Reply in at most 3 lines.
