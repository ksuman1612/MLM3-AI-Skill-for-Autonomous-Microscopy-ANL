# Eucentric height: how we got there

Goal: bring the specimen to the height where tilting does not move the picture. 3 Claude calls, 29k output tokens, 1584 s of twin time.

| Step | Result | What was learned or went wrong | What changed |
|---|---|---|---|
| e01, experiment | data | tilting moves the picture by height error x sin(tilt): 323 nm per degree for an 18.4 um error. On one start the shift was a false zero: it had locked onto the rim of the beam | - |
| v02 | not run | the rule checker refused `setattr` | first full skill: tilt left and right, move Z, repeat with larger tilts |
| **v03** | exam **40/40**, 20.7 s, largest error 0.07 um | - | `setattr` removed; the rim of the beam is masked and the picture must be evenly lit. **Chosen** |
| hand edit | official order passes | the skill left the C2 lens at 0.320 instead of 0.457, so the C2 skill after it failed 0/5 | 2 lines by hand: the beam is always put back |

**Method.** Centre and spread the beam, take pictures at +-0.5, then +-4, then +-12 degrees, measure the shift, and correct Z after each pair. The skill learns the direction of Z from its first move.

**Open point.** The 40/40 exam was run before the hand edit. After it, the skill passed both official-order checks (10/10).

## Hand-in file (17 Dec, evening)

`skills/eucentric_height.py` is **Suman's**, from his factory on branch `skill-factory-c2-aperture`, commit `4db5a70`,
path `skill_factory/skills/eucentric_height.py`. sha256 `c00d2fc40a6d...`, the same bytes that were scored
(`../official_17dec/neutral_900-909/sha_identity.txt`).

Neutral seeds 900-909:

| File | Passed | Mean time | Score | Raw file |
|---|---|---|---|---|
| Suman's (now the hand-in) | 10/10 | 1.68 s | 0.9944 | [`neutral_900-909/suman/existing3/result_900-909.json`](../official_17dec/neutral_900-909/suman/existing3/result_900-909.json) |
| Suman's, second run | 10/10 | 1.82 s | 0.9940 | [`neutral_900-909/suman/existing2/result_900-909.json`](../official_17dec/neutral_900-909/suman/existing2/result_900-909.json) |
| Ours (previous hand-in) | 10/10 | 9.02 s | 0.9708 | [`neutral_900-909/joseph/existing3/result_900-909.json`](../official_17dec/neutral_900-909/joseph/existing3/result_900-909.json) |
| Ours, second run | 10/10 | 8.51 s | 0.9724 | [`neutral_900-909/joseph/existing2/result_900-909.json`](../official_17dec/neutral_900-909/joseph/existing2/result_900-909.json) |

Justin's v6 also passed 10/10, at 2.38 s, score 0.9921
([`neutral_900-909/justin_v6/existing2/result_900-909.json`](../official_17dec/neutral_900-909/justin_v6/existing2/result_900-909.json));
his v7 passed 10/10 at 5.56 s, score 0.9818
([`neutral_900-909/justin_v7/existing2/result_900-909.json`](../official_17dec/neutral_900-909/justin_v7/existing2/result_900-909.json)).
Suman's is still the fastest of the three.

**Hand edits: none.** The file passes `factory/checker.py` unchanged.

Our previous hand-in is kept at `previous_handin/eucentric_height.py`.
