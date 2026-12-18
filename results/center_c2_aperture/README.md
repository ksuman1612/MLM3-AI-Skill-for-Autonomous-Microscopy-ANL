# C2 aperture centring: what failed, and why

The numbers are in [SUMMARY.md](../SUMMARY.md). Causes are the LLM's own diagnoses, unless marked *measured*. This was the first task built with
experiments: the LLM may measure something on two train starts before it writes the skill.

| Run | Call | Result | What was learned or went wrong |
|---|---|---|---|
| 1 | e01, experiment | data | the beam centre moves linearly with the C2 intensity, and the slope is proportional to the aperture error |
| 1 | v02 | 0/5, error 0.29 | nulls that slope, but ends at a constant distance from the scored centre. Seed 5 failed differently (beam probably lost) |
| 1 | e03, experiment | data | the scored centre sits at the null plus about (4.85, 3.26) um on both starts |
| 1 | v04 | 0/5, error 0.0159 (limit 0.01) | a last small correction used an offset that does not hold for that image pair |
| 2 | **v01** | exam **40/40**, 8.7 s, error below 0.001 | one offset per image pair; the second pair only confirms. **Chosen** |

Run 1's exam (0/40) was run on v02, not on the better v04: both had score 0 and the loop kept the first. Versions with equal scores are now
ranked by their remaining error (`error` in the task file). v04 then gave 0.0158 to 0.0159 on all 15 validation seeds (*measured*, not kept as a
file).

**Method.** The skill fits the edge of the beam at two C2 intensities, measures how far the centre moves, corrects beam shift, stigmator and
aperture, and confirms with a second pair.

**Limit.** The distance between the null and the scored centre is a constant in the code, found from the twin's true values during development. The
image does not show it. It holds on every start we tried on this twin, but a real microscope would need its own calibration, and `verified` relies
on it.

Organizers' check with their scorer, together with autofocus (seeds 100-104): **5/5, 8.7 s**
([file](official_check_seeds100-104_with_autofocus.json)). Setting the aperture to zero does not pass (0/5, *measured*).

## Hand-in file (17 Dec, evening)

`skills/center_c2_aperture.py` is **Suman's**, from his factory on branch `skill-factory-c2-aperture`, commit `4db5a70`,
path `skill_factory/skills/center_c2_aperture.py`. sha256 `f1096598624d...`, the same bytes that were scored
(`../official_17dec/neutral_900-909/sha_identity.txt`).

Neutral seeds 900-909, scored with the organizers' scorer on seeds nobody developed against:

| File | Passed | Mean time | Score | Raw file |
|---|---|---|---|---|
| Suman's (now the hand-in) | 10/10 | 1.61 s | 0.9947 | [`neutral_900-909/suman/existing/result_900-909.json`](../official_17dec/neutral_900-909/suman/existing/result_900-909.json) |
| Ours (previous hand-in) | 10/10 | 3.53 s | 0.9884 | [`neutral_900-909/joseph/existing/result_900-909.json`](../official_17dec/neutral_900-909/joseph/existing/result_900-909.json) |

Both are reliable; Suman's is 1.9 s faster per start, which is the whole difference in score.

**Hand edits: none.** The file passes `factory/checker.py` unchanged.

Our previous hand-in is kept at `previous_handin/center_c2_aperture.py`.
