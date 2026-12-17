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
