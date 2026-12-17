# Official scorer, new rules of 17 December 2026

MLM3_Challenges e87da64, EDMORE 4d8f5d6. Fresh twin per file, all five tasks in the official order, starts 100-104 and 110-114.

| Skill | Passed | Mean time | Score |
|---|---|---|---|
| tem_autofocus | 10/10 | 8.0 s | 0.974 |
| eucentric_height | 10/10 | 8.2 s | 0.973 |
| center_c2_aperture (Suman's, copy in this folder) | 10/10 | 1.3 s | 0.996 |
| find_particles (factory run 2, v03) | 10/10 | 11.2 s | 0.964 |
| raster_count | 10/10 | 11.8 s | 0.962 |
| **Total** | **50/50** | | **0.974** |

- Our own C2 skill failed 0/5 first (`before_c2_fix_100-104.txt`): the organizers removed the lens-axis offset it corrected for. With
  two constants changed by hand it passes 5/5 in 3.2 s, score 0.989 (`our_corrected_c2_100-104.txt`). This is the one in `skills/`.
- find_particles has a thin margin: F1 0.61 to 0.91, limit 0.60. In the gallery run (`../gallery/`) start 103 failed with 0.597.
- `../official_100-104.json`, `../official_110-114.json` and `../official_five_skills_100-104.json` used the old rules.
