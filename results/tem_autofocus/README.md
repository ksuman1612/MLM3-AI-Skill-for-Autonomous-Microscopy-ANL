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

## Hand-in file (17 Dec, evening)

`skills/tem_autofocus.py` is **Suman's**, from his factory on branch `skill-factory-c2-aperture`, commit `4db5a70`,
path `skill_factory/skills/tem_autofocus.py` (his header says run `20261217-133446`, version v005). The file he was scored on has
sha256 `65e14d3d8853...` (`../official_17dec/neutral_900-909/sha_identity.txt`); the file here is that one plus the hand edit below.

Neutral seeds 900-909:

| File | Passed | Mean time | Score | Raw file |
|---|---|---|---|---|
| Suman's (now the hand-in) | 10/10 | 0.70 s | 0.9977 | [`neutral_900-909/suman/existing3/result_900-909.json`](../official_17dec/neutral_900-909/suman/existing3/result_900-909.json) |
| Suman's, second run | 10/10 | 0.71 s | 0.9976 | [`neutral_900-909/suman/existing2/result_900-909.json`](../official_17dec/neutral_900-909/suman/existing2/result_900-909.json) |
| Ours (previous hand-in) | 10/10 | 8.54 s | 0.9723 | [`neutral_900-909/joseph/existing3/result_900-909.json`](../official_17dec/neutral_900-909/joseph/existing3/result_900-909.json) |

### Hand edit, line by line

His file failed `factory/checker.py` with `line 69: getattr is not allowed`. The ban exists so that a skill cannot reach into the
twin by name. `_read_ht` used `getattr` only to walk four fixed attribute paths, so the generic walk was replaced by explicit
attribute access. Full diff: [`equivalence_getattr_fix/hand_edit.diff`](equivalence_getattr_fix/hand_edit.diff).

- Lines 64-65 became lines 64-67. The loop subject changed from four `(a, b)` name pairs to four `(name_pair, reader)` pairs, where
  each reader is `lambda: m.gun.high_voltage`, `lambda: m.optics.high_tension`, `lambda: m.gun.high_tension`,
  `lambda: m.optics.high_voltage`. The order of the four paths is unchanged.
- Lines 67-69 (`o = m`, `for p in path:`, `o = getattr(o, p)`) became the single line `o = read()`.
- Nothing else changed. `path` is still the name pair that the `".".join(path)` report uses, the `try`/`except`, the `.value`
  unwrapping, the two voltage ranges and the `(None, None)` fallback are untouched.

### Proof that the edit changes nothing

`factory.evaluate` on train seeds 1-5 only, fresh twin per file, port 7551, each file once
([`equivalence_getattr_fix/comparison.txt`](equivalence_getattr_fix/comparison.txt)).

| | Passed | Mean time | Score | Raw file |
|---|---|---|---|---|
| His original | 5/5 | 0.75 s | 0.9975 | [`dev_seeds1-5_suman_original.json`](equivalence_getattr_fix/dev_seeds1-5_suman_original.json) |
| After the edit | 5/5 | 0.87 s | 0.9971 | [`dev_seeds1-5_after_edit.json`](equivalence_getattr_fix/dev_seeds1-5_after_edit.json) |

Every seed took the same decision path (`mode: single`, one frame). The returned `lambda_pm` is `1.9687489008101886` in both files,
to every digit: the electron wavelength is computed from the voltage `_read_ht` returns, so an identical wavelength is direct
evidence that the replaced function still finds the same value by the same path. The Thon-ring estimates `E_plus_nm` differ by 1 to
3 nm out of about 6000 nm (0.04 %), which is the twin's shot noise between two acquisitions, not a code difference. The time
difference is 0.12 s on a mean of five runs, and the edited file ran while two `find_particles` twins were busy on the same Mac, so
it is an upper bound.

Our previous hand-in is kept at `previous_handin/tem_autofocus.py`.
