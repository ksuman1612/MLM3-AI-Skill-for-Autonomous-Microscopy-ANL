Write the skill file `find_particles.py` for the bench task **find_particles**.

Task (from the challenge README): start (seeded): MgO/Au/ZnO powder on holey carbon, stage at a seeded point, about 20 kx. Parameters size_nm [min, max] and aspect [min, max] (round particles vs needles). The skill returns {"positions_nm": [[x, y], ...]} of the matching particles within 3 um of the start (a 6 x 6 um square centred on the start stage position), in absolute stage coordinates (nm). Success: F1 >= 0.6, a find matches a true particle within 0.5 x its equivalent diameter + 5 nm.

Parameters the bench passes to `run`: size_nm=[lo, hi] (lo in {10, 20, 40}, hi = 3 lo), aspect=[1.0, 1.6] or [3.0, 50.0]
What `run` returns: {"positions_nm": [[x_nm, y_nm], ...]}

The skill is scored on starting states (seeds) it has never seen. You have a workbench: `../tool` runs your own probe scripts and your skill on the twin (development seeds only) and analysis scripts offline; see the system prompt. Measured facts about the instrument from earlier tasks are in INSTRUMENT_NOTES.md; read it first. Accepted sibling skills in this folder you may call: eucentric_height, raster_count, tem_autofocus.
