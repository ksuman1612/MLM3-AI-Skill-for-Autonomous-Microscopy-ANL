# Find particles: how we got there

Goal: list the positions of all particles of a given size and shape in a 6 x 6 um box (F1 of at least 0.6). 9 Claude calls in two factory runs, then work by hand.

| Step | Result | What was learned or went wrong | What changed |
|---|---|---|---|
| Run 1: e01-e03, experiments | data | - | - |
| Run 1: v04, v05, v06 | 0/5 each | particles were found, but at wrong positions: the stage covers only about 84 % of each move and does not report it | several detectors and focus methods |
| By hand on the twin | settings | 8300x, C2 0.70, 16 um under focus: one picture shows about 97 % of the particles | start settings given to the factory |
| Run 2: v01 | 2/5 | angle 0.22 degrees and scale 0.13 % off; drift during 10 pictures | - |
| Run 2: v02 | validation 8/15 | a needless focus series let the view drift; needles were cut into beads | 2 pictures instead of 10, corrected angle and scale |
| Run 2: v03 | exam 18/20 **with the stage error removed, so not an official score** | the true position is still unknown in the real test | needles kept whole, drift measured |
| By hand: copper landmark, draft v2 | official check: known starts 5/6, unseen starts 2/6 ([log](landmark_v2_official_check_12_starts.txt)) | three unseen starts ended 170 to 1050 nm off, so a wrong position was accepted. The corner of the copper grid window gives the true position when it is read correctly | walk to the corner, measure, follow the particles back |
| By hand: drafts v3, v4 | v3: 6/12; v4: traced only | after a change of tilt direction the twin ignores small tilts, so old pictures of the copper stayed mixed in | the last matching step is limited; every tilt is read back |
| By hand: **draft v5** | official check: starts seen before 4/6, new starts 7/8 ([log](landmark_v5_official_check_14_starts.txt)) | the three failures are 17 to 38 nm off, too much for very small particles | 6 pictures must agree; weak matches are checked again |

Pictures, data and scripts of the landmark work: `evaluation/find_particles_landmark/`. Tricks and dropped ideas: `NOTES.md`.
