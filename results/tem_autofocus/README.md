# Autofocus: what failed, and why

The numbers are in [SUMMARY.md](../SUMMARY.md). The causes below are the LLM's own diagnoses, unless marked *measured*. The
diagnosis of a version is in the reply that follows it: v02 is diagnosed in `call03_reply.md`. Run 2 starts from the skill of run 1, there called v00.

| Run | Version | Result | What went wrong | What the LLM changed |
|---|---|---|---|---|
| 1 | v01 | exam 40/40 | nothing on official starts | first draft: fits Thon rings of several images together |
| 2 | v00 | stress 2/9 | on an empty view the fit to pure noise passed its "no signal" gate (r2 0.385, gate 0.35), so it followed noise | (the skill of run 1) |
| 2 | v01 | not run | the rule checker refused `getattr` (*measured*) | empty-view test and a low-magnification search for the specimen |
| 2 | **v02** | stress 6/9, exam 40/40, new specimens 11/12 | SrTiO3 0/3: the search took the edge of its own beam for specimen and followed it | same repair as v01 without `getattr`. **Chosen** |
| 2 | v03 | stress 6/9, slower | SrTiO3 0/3: a first image took 31 s or more, past the skill's own limit, so the search never started; the empty-view test was also wrong on one view | the search spreads the beam and looks only inside the lit area |
| 2 | v04 | stress 6/9 | SrTiO3 0/3: the search saw the specimen but moved the stage in the wrong direction | a slow first image no longer stops the search; crystal reflections no longer count as an empty view |
| 2 | v05 | stress 6/9, slower | SrTiO3 0/3: not diagnosed, the run stopped here | four short probes along the stage axes before the wide search |

The run stopped by its own rule: three versions in a row without improvement. Why SrTiO3 fails is not confirmed.

Stress = 3 starts each on a hole in the film, MgO cubes on lacey carbon, and SrTiO3. Holes and MgO cubes pass 3/3 from v02 on.
In its 21 stress and new-specimen runs, v02 reported `verified` correctly every time.

Organizers' recommended check (`--seeds 5 --first-seed 100`, scorer of 15 December): **5/5, 10.5 s, score 0.966**
([file](official_check_seeds100-104.json)).
