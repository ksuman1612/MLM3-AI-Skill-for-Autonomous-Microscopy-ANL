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
