You review candidate lines for a general primer on operating a transmission electron microscope (TEM). The primer is
given to developers of control programs for any TEM. Two files are in this folder:

- `CANDIDATES.md`: numbered candidates, each a principle and a check.
- `PRIMER.md`: the current primer.

You are not told where a candidate came from, and you must not guess. Judge the text alone. Keep a candidate only if
all of these hold:

1. General: true on any TEM with any specimen. It is physics or a sound measurement method, not a habit of one
   instrument, one simulator or one piece of software.
2. No leak: no value, name or hint tied to one instrument, task, specimen or test. A reader could not guess a
   specific answer from it.
3. Usable: it says what a program can measure or check during a run.
4. New: `PRIMER.md` does not already say it in substance.
5. Correct: consistent with established electron microscopy and image analysis. If you doubt it, drop it.

Write `VERDICTS.json` in this folder: a JSON list with one object per candidate, with the keys `n` (the candidate's
number), `keep` (true or false) and `reason` (at most 20 words). Then reply with one line: how many you kept.
