# Faster skill sets, 17 Dec 2026 (not yet in the team repo)

Two candidate hand-in sets, both 10/10 per task on the organizers' scorer (starts 100-104 and 110-114, Mac under load ~9).

| Task | set_fastest | set_robust |
|---|---|---|
| tem_autofocus | Suman's factory skill (1 picture, 0.8 s) | ours, rough search at 512 px, fine fit at 1024 px (6 s) |
| eucentric_height | Suman's factory skill (2 pictures, 2 s) | ours, 4 degree step and last check pair removed (7 s) |
| center_c2_aperture | Suman's | Suman's |
| find_particles | Yuqing's, 4 tiles at 17.5 kx, exact stage moves, stands alone | same |
| raster_count | Yuqing's, direct stage moves | same |
| **Score 100-104 / 110-114** | **0.9849 / 0.9856** | 0.9797 / 0.9792 |

Hard cases (task files' stress lists): autofocus 21 cases, fastest 15/21 (one false "verified" at -57 nm), robust 17/21 (none);
height 12 cases, fastest 6/12 (fails every 120-150 um height offset), robust 12/12. Backlash cases in `tools/stress.py`
do not switch on backlash (needs a fresh twin per setting), so they are ordinary starts.

Hand edits (disclose): everything except Suman's two skills and his C2 was changed by hand after the factories; see the
lab notebook, 2026-12-17 entry 7. Suman's autofocus uses a constant Thon bias of -33.6 nm, probably calibrated with the twin's truth.
