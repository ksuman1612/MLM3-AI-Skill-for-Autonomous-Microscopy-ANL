# Scoreboard: every test of every skill

Made by `evaluation/scoreboard.py` from the files in `results/`. 637 single tests, 496 passed; each one is a row in `all_tests.csv` with its start, time, measured value and file.

![](scoreboard.png)

Score of a skill = share of starts passed / (1 + mean time / 300 s). Total = mean of the five; a missing skill counts as 0.

## Official totals

| Run | Rules | What was in it | Passed | Total |
|---|---|---|---|---|
| 16 Dec, 100-104 | official rules until 16 Dec | four skills, no find particles | 20/20 | **0.760** |
| 16 Dec, 110-114 | official rules until 16 Dec | four skills, no find particles | 19/20 | **0.729** |
| 16 Dec, with v5 | official rules until 16 Dec | hand-made find particles v5 | 17/25 | **0.648** |
| 17 Dec, first run | official rules of 17 Dec | factory find particles, our old C2 | 20/25 | **0.777** |
| 17 Dec, 100-104 | official rules of 17 Dec | factory find particles, Suman's C2 | 25/25 | **0.976** |
| 17 Dec, 110-114 | official rules of 17 Dec | factory find particles, Suman's C2 | 25/25 | **0.971** |

## Score and cost of our five skills

| Skill | Passed | Mean time | Score | Factory runs | LLM calls | Output tokens | List price | Twin time |
|---|---|---|---|---|---|---|---|---|
| Autofocus | 10/10 | 8.0 s | 0.974 | 2 | 6 | 96,618 | $2.68 | 85 min |
| Eucentric height | 10/10 | 8.2 s | 0.973 | 1 | 3 | 28,968 | $0.88 | 26 min |
| C2 aperture | 5/5 | 3.2 s | 0.989 | 2 | 5 | 59,470 | $1.90 | 19 min |
| Find particles | 10/10 | 11.2 s | 0.964 | 2 | 9 | 166,375 | $5.50 | 72 min |
| Raster count | 10/10 | 11.8 s | 0.962 | 1 | 3 | 30,113 | $0.86 | 31 min |
| **Total** | **45/45** | | **0.973** | 8 | 26 | 381,544 | $11.83 | 234 min |

C2 aperture is our own corrected skill, scored in a separate run on starts 100 to 104. The runs of the whole set used Suman's C2 skill.

## Autofocus

| Test | Kind | Rules | Passed | Mean time | Score |
|---|---|---|---|---|---|
| organizers' example | other | official rules until 16 Dec | 4/5 | 18.5 s | 0.754 |
| hand-made v4 | other | official rules until 16 Dec | 10/10 | 3.9 s | 0.987 |
| run 1 v01, exam | exam | official rules until 16 Dec | 40/40 | 10.9 s | 0.965 |
| run 2 v00, hard cases | development | official rules until 16 Dec | 2/9 | 33.2 s | 0.200 |
| run 2 v02, hard cases | development | official rules until 16 Dec | 6/9 | 28.5 s | 0.609 |
| run 2 v02, exam | exam | official rules until 16 Dec | 40/40 | 13.6 s | 0.957 |
| run 2 v02, new hard cases | exam | official rules until 16 Dec | 11/12 | 21.5 s | 0.855 |
| run 2 v02, other specimens | other | official rules until 16 Dec | 15/21 | 18.7 s | 0.672 |
| official, 16 Dec, 100-104 | official | official rules until 16 Dec | 5/5 | 13.3 s | 0.958 |
| official, 16 Dec, 110-114 | official | official rules until 16 Dec | 5/5 | 15.1 s | 0.952 |
| official, 16 Dec, with v5 | official | official rules until 16 Dec | 5/5 | 16.0 s | 0.949 |
| official, 17 Dec, first run | official | official rules of 17 Dec | 5/5 | 8.4 s | 0.973 |
| official, 17 Dec, 100-104 | official | official rules of 17 Dec | 5/5 | 8.0 s | 0.974 |
| official, 17 Dec, 110-114 | official | official rules of 17 Dec | 5/5 | 7.9 s | 0.974 |

## Eucentric height

| Test | Kind | Rules | Passed | Mean time | Score |
|---|---|---|---|---|---|
| v03, training | development | official rules until 16 Dec | 5/5 | 23.6 s | 0.927 |
| v03, validation | development | official rules until 16 Dec | 15/15 | 22.2 s | 0.931 |
| v03, exam | exam | official rules until 16 Dec | 40/40 | 20.7 s | 0.935 |
| official, 16 Dec, 100-104 | official | official rules until 16 Dec | 5/5 | 16.5 s | 0.948 |
| official, 16 Dec, 110-114 | official | official rules until 16 Dec | 5/5 | 14.1 s | 0.955 |
| official, 16 Dec, with v5 | official | official rules until 16 Dec | 5/5 | 17.2 s | 0.946 |
| official, 17 Dec, first run | official | official rules of 17 Dec | 5/5 | 8.2 s | 0.973 |
| official, 17 Dec, 100-104 | official | official rules of 17 Dec | 5/5 | 8.1 s | 0.974 |
| official, 17 Dec, 110-114 | official | official rules of 17 Dec | 5/5 | 8.3 s | 0.973 |

## C2 aperture

| Test | Kind | Rules | Passed | Mean time | Score |
|---|---|---|---|---|---|
| run 1 v02, training | development | official rules until 16 Dec | 0/5 | 6.0 s | 0.000 |
| run 1 v04, training | development | official rules until 16 Dec | 0/5 | 8.9 s | 0.000 |
| run 1 v02, exam | exam | official rules until 16 Dec | 0/40 | 6.3 s | 0.000 |
| run 2 v00, training | development | official rules until 16 Dec | 0/5 | 9.1 s | 0.000 |
| run 2 v01, training | development | official rules until 16 Dec | 5/5 | 8.5 s | 0.972 |
| run 2 v01, validation | development | official rules until 16 Dec | 15/15 | 8.5 s | 0.972 |
| run 2 v01, exam | exam | official rules until 16 Dec | 40/40 | 8.7 s | 0.972 |
| official, 16 Dec, 100-104 | official | official rules until 16 Dec | 5/5 | 11.7 s | 0.962 |
| official, 16 Dec, 110-114 | official | official rules until 16 Dec | 5/5 | 5.2 s | 0.983 |
| official, 16 Dec, with v5 | official | official rules until 16 Dec | 5/5 | 8.0 s | 0.974 |
| official, 17 Dec, first run | official | official rules of 17 Dec | 0/5 | 3.3 s | 0.000 |
| official, 17 Dec, 100-104 | official | official rules of 17 Dec | 5/5 | 1.2 s | 0.996 |
| official, 17 Dec, 110-114 | official | official rules of 17 Dec | 5/5 | 1.3 s | 0.996 |
| official, 17 Dec, ours corrected | official | official rules of 17 Dec | 5/5 | 3.2 s | 0.989 |

## Find particles

| Test | Kind | Rules | Passed | Mean time | Score |
|---|---|---|---|---|---|
| run 1 v04, training | development | official rules until 16 Dec | 0/5 | 38.1 s | 0.000 |
| run 1 v05, training | development | official rules until 16 Dec | 0/5 | 54.5 s | 0.000 |
| run 1 v06, training | development | official rules until 16 Dec | 0/5 | 96.9 s | 0.000 |
| run 2 v01, training | development | stage error taken out of the score | 2/5 | 41.7 s | 0.351 |
| run 2 v02, training | development | stage error taken out of the score | 5/5 | 45.7 s | 0.868 |
| run 2 v02, validation | development | stage error taken out of the score | 8/15 | 65.3 s | 0.438 |
| run 2 v03, training | development | stage error taken out of the score | 5/5 | 56.4 s | 0.842 |
| run 2 v03, validation | development | stage error taken out of the score | 15/15 | 24.2 s | 0.925 |
| run 2 v03, exam | exam | stage error taken out of the score | 18/20 | 19.5 s | 0.845 |
| hand-made v2, alone | other | official rules until 16 Dec | 7/12 | 116.2 s | 0.421 |
| hand-made v3, alone | other | official rules until 16 Dec | 6/12 | 81.9 s | 0.393 |
| hand-made v5, alone | other | official rules until 16 Dec | 11/14 | 95.1 s | 0.597 |
| hand-made v6, in order | other | official rules until 16 Dec | 0/5 | 140.4 s | 0.000 |
| hand-made v7, in order | other | official rules until 16 Dec | 1/5 | 228.8 s | 0.113 |
| hand-made v8, in order | other | official rules until 16 Dec | 0/3 | 917.7 s | 0.000 |
| official, 16 Dec, with v5 | official | official rules until 16 Dec | 0/5 | 151.8 s | 0.000 |
| official, 17 Dec, first run | official | official rules of 17 Dec | 5/5 | 7.1 s | 0.977 |
| official, 17 Dec, 100-104 | official | official rules of 17 Dec | 5/5 | 7.0 s | 0.977 |
| official, 17 Dec, 110-114 | official | official rules of 17 Dec | 5/5 | 15.3 s | 0.951 |

## Raster count

| Test | Kind | Rules | Passed | Mean time | Score |
|---|---|---|---|---|---|
| v03, training | development | official rules until 16 Dec | 5/5 | 31.9 s | 0.904 |
| v03, validation | development | official rules until 16 Dec | 15/15 | 31.3 s | 0.906 |
| v03, exam | exam | official rules until 16 Dec | 19/20 | 39.8 s | 0.839 |
| official, 16 Dec, 100-104 | official | official rules until 16 Dec | 5/5 | 22.0 s | 0.932 |
| official, 16 Dec, 110-114 | official | official rules until 16 Dec | 4/5 | 18.6 s | 0.753 |
| official, 16 Dec, with v5 | official | official rules until 16 Dec | 2/5 | 23.2 s | 0.371 |
| official, 17 Dec, first run | official | official rules of 17 Dec | 5/5 | 12.5 s | 0.960 |
| official, 17 Dec, 100-104 | official | official rules of 17 Dec | 5/5 | 12.0 s | 0.961 |
| official, 17 Dec, 110-114 | official | official rules of 17 Dec | 5/5 | 11.6 s | 0.963 |

## Read this before comparing numbers

- **Old and new rules are not the same test.** On 17 December the organizers made the stage exact for the two particle tasks, gave every start a clean column and changed the C2 task.
- find particles run 2 was made with the stage error taken out of the score. That was not official then; it is close to the official rules now.
- Not here, because only their totals were saved: training and validation of the autofocus runs (all passed, see `tem_autofocus/`), and the versions that did not run or broke a rule. Experiments of the LLM are not tests. Hand-made v8 crashed during its fourth start; the other skills also ran in the v5 to v8 order tests, see the logs in `find_particles/`.
- Times were measured on a busy Mac, so compare them with care.
- The gallery run (`../gallery/`, 24/25, find particles start 103 failed with F1 0.597) is for pictures and is not counted here.
