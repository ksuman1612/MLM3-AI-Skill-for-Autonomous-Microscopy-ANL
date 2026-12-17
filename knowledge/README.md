# Knowledge base

Lessons that one factory run leaves for the next. The factory puts `general.md` and `tasks/<task>.md` into the prompt.

- **Where it comes from:** Suman's C2 factory (the idea, and most measuring lessons), Tugba's raster count work (contrast, light, counting) and our own runs.
- **Adding lessons:** edit the files, or start a run with `--learn`. Claude then proposes new versions at the end, in the run folder. Nothing changes here until a
  person has read them and copied them over.
- **Rules:** only what holds for every start. No seed numbers, nothing from an exam. Mark what is not confirmed. At most about 40 lines per file.
- **Switch it off** with `--no-knowledge`, for example to measure whether it helps (`python -m factory.prompt_eval`).

Made on 17 December 2026, **after** the five skills we hand in. Those were made with the short list of lessons that stood in `system.md` before. We have not
measured yet whether the knowledge base helps.
