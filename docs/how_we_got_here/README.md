# How we got there: all five skills

The numbers come from the run logs in `results/`. Each skill has its own page with every version, what failed, why, and what changed.

| Skill | Claude calls | What was hard | What solved it | Evidence | Story |
|---|---|---|---|---|---|
| Autofocus | 6 | empty views: the skill followed noise | a test for an empty view, then a search for material | 40/40 | [page](../../results/tem_autofocus/README.md) |
| C2 aperture | 5 | the beam was centred at the wrong point, always by the same distance | two experiments to measure that distance | 40/40 | [page](../../results/center_c2_aperture/README.md) |
| Eucentric height | 3 | the rim of the beam looked like a specimen that does not move | mask the rim, light the picture evenly | 40/40, before a 2-line hand edit | [page](../../results/eucentric_height/README.md) |
| Raster count | 3 | edges of film holes were counted as particles | remove chains of peaks along edges | 19/20 | [page](../../results/raster_count/README.md) |
| Find particles | 9, then by hand | the stage does not go where it says | a corner of the copper grid as a landmark | alone 11/14, in the official order 0/5; in work | [page](../../results/find_particles/README.md), [notes](../../NOTES.md) |

![Score of every version](progress_all_skills.png)

The same start before and after each skill (development start 1):

![Before and after](before_after.png)

## What worked for every skill
1. **Measure first.** Claude may write an experiment before it writes a skill. That is how the beam rim, the hole edges and the C2 distance were found.
2. **Show numbers, not only pass or fail.** Claude repairs better when it sees what happened on each start.
3. **Test in three steps:** 5 development starts, 15 validation starts, then an exam on starts nobody has looked at.
4. **Rule check before every run.** It stopped two skills that used forbidden functions.
5. **Put every setting back.** One skill left a lens changed, and the next one failed 0/5.
6. **Run all skills together in the official order.** Only that showed the lens problem.

`figure.py` draws the chart from the logs. `pictures.py` makes before and after pictures on the twin.
