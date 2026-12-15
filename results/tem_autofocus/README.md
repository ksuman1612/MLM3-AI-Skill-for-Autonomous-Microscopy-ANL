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

The run stopped by its own rule: three versions in a row without improvement. What we measured
afterwards about SrTiO3 is below; it contradicts the LLM's last diagnosis (specimen a few um towards -x).

Stress = 3 starts each on a hole in the film, MgO cubes on lacey carbon, and SrTiO3. Holes and MgO cubes pass 3/3 from v02 on.
In its 21 stress and new-specimen runs, v02 reported `verified` correctly every time.

Organizers' recommended check (`--seeds 5 --first-seed 100`, scorer of 15 December): **5/5, 10.5 s, score 0.966**
([file](official_check_seeds100-104.json)).

## Other specimens and high magnification

Tested after the factory run, without LLM calls. Files: [generalisation/](generalisation), and v02's `stress` and `stress_exam` files in
[run2_repair/](run2_repair).

| Specimen (3 starts each) | Factory skill v02 | Hand-made v4 |
|---|---|---|
| FeOx core-shell, ZnO needles, MgO/Au/ZnO powder, Ag nanoprisms, SiN membrane, amorphous carbon, metallic glass | 3/3 each | 3/3 each |
| MgO cubes on lacey carbon | 3/3 | 3/3 |
| Nanotubes on lacey carbon | 3/3 | 1/3 |
| Small MgO cubes | 2/3 | 1/3 |
| SrTiO3, Si3N4 ceramic | 0/3 each | 0/3 each |
| Steel | 0/3 | 1/3 |
| **Total** | **29/39** | **27/39** |

v02 ran with a hidden height offset, v4 without it, so v02's test was slightly harder. Not tested: the three slow specimens
(`Si_wedge_dislocations`, `Si_bicrystal_glued`, `HEA_film`).

| Gold at higher magnification (3 starts each) | Factory skill v02 | Hand-made v4 |
|---|---|---|
| 410 kx | 3/3, 11 s | 3/3, 2 s |
| 660 kx | 3/3, 28 s | 3/3, 18 s |
| 1050 kx | 3/3, 32 s | 1/3, 17 s |

**Why SrTiO3, Si3N4 and steel fail: two causes, both measured.**
1. The start view is empty. Its contrast is pure noise and its FFT has no rings ([figure](generalisation/empty_start_views.png)). From seed 1, along
   the four stage axes, the first material we met was 32 um away for SrTiO3, 10 um for Si3N4 and 15 um for steel.
2. Starting on the material is not enough. Placed there, v02 focused in 1 of 5 runs. We have not found out why.

**Self-check:** in these tests v02 never said `verified` when it was out of focus. Twice it said "not verified" although the focus was
good (gold at 1050 kx, and Si3N4 started on the material).
