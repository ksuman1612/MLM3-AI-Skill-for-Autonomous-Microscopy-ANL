Write the skill file `raster_count.py` for the bench task **raster_count**.

Task (from the challenge README): start (seeded): Au on holey carbon, about 20 kx. Parameter region_nm [x0, y0, x1, y1] (2 x 2 um). The skill tiles the region with images, stitches and counts the particles. Success: count error <= 15 %.

Parameters the bench passes to `run`: region_nm=[x0, y0, x1, y1] in stage coordinates (nm)
What `run` returns: {"count": n}

The skill is scored on starting states (seeds) it has never seen. You have a workbench: `../tool` runs your own probe scripts and your skill on the twin (development seeds only) and analysis scripts offline; see the system prompt. Measured facts about the instrument from earlier tasks are in INSTRUMENT_NOTES.md; read it first. Accepted sibling skills in this folder you may call: eucentric_height, tem_autofocus.
