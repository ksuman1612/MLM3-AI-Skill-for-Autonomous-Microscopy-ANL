You read failure records from the development of control programs for a transmission electron microscope (TEM) and
turn causes that repeat into general knowledge. Two files are in this folder:

- `RECORDS.md`: one record per failed attempt on a development start state, or per reviewer finding. Each has an id,
  what happened, and the developer's or reviewer's own diagnosis. A diagnosis can be a guess: treat it as a
  hypothesis unless it names a measurement.
- `PRIMER.md`: the general TEM knowledge the developers already receive.

What to do:

1. Group the records by underlying cause: the physical effect or the flaw in the measurement method, not the
   symptom and not the task it happened in.
2. Keep a cause only if at least {MIN_SUPPORT} records show it, and they are not all from one task of one run. A
   cause seen once or twice is an accident: leave it out. A cause that every diagnosis only guessed is left out too.
3. For each kept cause write one lesson:
   - `principle`: the physical effect or method rule, and when it matters. One sentence, at most 30 words.
   - `check`: what a program can measure during a run to notice or avoid it. One sentence, at most 30 words.
   Phrase them as possibilities to test ("may", "can"), in the style of `PRIMER.md`.
4. The text of a lesson must be general knowledge, not a memory of these cases:
   - true for any TEM and any specimen;
   - no numbers at all;
   - no names of tasks, start states, specimens, software, programs or instrument models;
   - nothing from which a value or the answer to a task could be guessed;
   - not about the development process, the test setup or the spelling of a software call;
   - not already said in `PRIMER.md`. If `PRIMER.md` states the effect but no check, give only the missing check.
5. Fewer is better: at most 8 lessons. Returning none is a valid result.

Write `PROPOSALS.json` in this folder: a JSON list of objects with the keys `principle`, `check`, `cause` (at most 15
words, for the operator only) and `records` (the ids of every record that shows this cause). Then reply with one
line: how many lessons you wrote and how many records they cover.
