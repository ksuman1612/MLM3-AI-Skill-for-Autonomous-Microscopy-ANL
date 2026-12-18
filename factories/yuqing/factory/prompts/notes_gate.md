You check a notes file that a developer wrote about a simulated transmission electron microscope, before later tasks
read it. You are given the earlier notes (OLD) and the developer's new version (NEW), in this folder as OLD.md and
NEW.md. Read both.

Keep a line from NEW only if it is all of:
1. a fact about the instrument or its software interface (how a control responds, a scale, a direction, a timing, a
   limit, an image property), not the answer to one task or one seed;
2. stated with numbers and how it was measured (which probe, how many seeds);
3. not a ground-truth value of one starting state (a position, a defocus, a height, a count of one seed).

Keep every OLD line unless NEW measured it to be wrong (then keep NEW's correction). Drop speculation without a
measurement, task answers, and duplicated lines. Do not add anything of your own.

Reply with the kept notes as a Markdown file between the lines `<<<NOTES` and `NOTES>>>`, then one line
`dropped: N` with the number of NEW lines you removed and why, in a few words.
