# Neutral seeds 900-909

Every candidate was scored with the organizers' own scorer on starts 900-909, which nobody developed or tuned against
(`factory/config.py` refuses a run whose train or validation seeds touch them). These are copies of the raw files the runs wrote,
one folder per person and per run; `runs/compare/` holds the originals and is not committed.

`sha_identity.txt` lists the sha256 of every scored file next to the git ref it came from, so each number here can be tied to exact
bytes. All five picks matched their branch file exactly.

| Task | Winner | Passed | Mean time | Score | Runner-up |
|---|---|---|---|---|---|
| center_c2_aperture | Suman | 10/10 | 1.61 s | 0.9947 | ours, 0.9884 |
| eucentric_height | Suman | 10/10 | 1.68 s | 0.9944 | Justin v6, 0.9921; ours, 0.9708 |
| tem_autofocus | Suman | 10/10 | 0.70 s | 0.9977 | ours, 0.9723 |
| raster_count | Yuqing | 10/10 | 6.66 s | 0.9783 | ours, 0.9621 |
| find_particles | Yuqing | 10/10 | 19.82 s | 0.9380 | ours, 9/10, 0.8658 |

A folder scores only the tasks whose file it holds; the other tasks read `"no skill"` and 0, so the `score` at the top of each file
is a fifth of the tasks it covers and is not comparable across folders. Read the per-task numbers.
