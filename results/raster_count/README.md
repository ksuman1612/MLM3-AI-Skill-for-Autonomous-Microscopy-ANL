# Raster count: how we got there

Goal: count the gold particles in a 2 x 2 um region, within 15 %. 3 Claude calls, 30k output tokens, 1875 s of twin time.

| Step | Result | What was learned or went wrong | What changed |
|---|---|---|---|
| e01, experiment | crashed | the holder has no second tilt axis, and reading it stopped the experiment | - |
| e02, experiment | data | one 20 kx picture (3 um wide) covers the whole region, so no tiles are needed. The edge of a film hole gives a chain of false particles and can double the count | - |
| **v03** | exam **19/20**, 39.8 s on a loaded computer | seed 505 was 15.2 % off (limit 15 %) | one picture slightly under focus, chains along hole edges removed, double peaks merged. **Chosen** |

**What limits it** (*measured*, 40 starts). Counting alone is good to about 2 %. The total error is about 6 %, because the stage is not exactly where it says, so a slightly different region is counted.

**Official order:** 5/5 on seeds 100-104, 4/5 on seeds 110-114 (seed 114: 15.3 % off).

**Loophole, not used:** always answering 225 would pass about 96 % of the time. We will tell the organizers.

## Hand-in file (17 Dec, evening)

`skills/raster_count.py` is **Yuqing's**, from her factory on branch `skill-factory-particles`, commit `5d82dd6`,
path `skill_factory/skills/raster_count.py`. sha256 `5afd81dc490f...`, the same bytes that were scored
(`../official_17dec/neutral_900-909/sha_identity.txt`).

Neutral seeds 900-909:

| File | Passed | Mean time | Score | Raw file |
|---|---|---|---|---|
| Yuqing's (now the hand-in) | 10/10 | 6.66 s | 0.9783 | [`neutral_900-909/yuqing/existing3/result_900-909.json`](../official_17dec/neutral_900-909/yuqing/existing3/result_900-909.json) |
| Ours (previous hand-in) | 10/10 | 11.83 s | 0.9621 | [`neutral_900-909/joseph/existing3/result_900-909.json`](../official_17dec/neutral_900-909/joseph/existing3/result_900-909.json) |
| Suman's | 10/10 | 12.21 s | 0.9609 | [`neutral_900-909/suman/existing3/result_900-909.json`](../official_17dec/neutral_900-909/suman/existing3/result_900-909.json) |

Her worst count on those ten starts is 1.24 % off (seed 904, 238 against 241; tolerance is 15 %), and six of the ten are exact. The
per-seed lines are in [`neutral_900-909/yuqing/existing3/stdout_900-909.txt`](../official_17dec/neutral_900-909/yuqing/existing3/stdout_900-909.txt).

**Hand edits: none.** The file passes `factory/checker.py` unchanged and imports nothing outside the allowed list, so it needs no
sibling file even though her `find_particles.py` now sits beside it.

Our previous hand-in is kept at `previous_handin/raster_count.py`.
