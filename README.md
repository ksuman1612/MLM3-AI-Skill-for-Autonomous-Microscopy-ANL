# AI Skill Factory for Autonomous Microscopy

**Use AI to write the microscope script once, then run it without AI.**

[![Watch the video](https://img.youtube.com/vi/718S7Pflam0/maxresdefault.jpg)](https://youtu.be/718S7Pflam0)

**Video:** https://youtu.be/718S7Pflam0

The factory lets Claude write small Python programs, called **skills**, that control an electron microscope. It tests each skill on
a simulated microscope, sends the failures back to Claude, and keeps the best one. A finished skill needs no AI and no internet.

## How it works

![The factory: a job goes to one of three loops, every skill enters the same contest, and the five finished skills run without Claude](docs/workflow/factory_visual.png)

1. **Pick a loop.** Each job starts with the loop that has the best record on it.
   - **Primary:** Claude writes a whole skill in one reply.
   - **Secondary:** Claude tries its ideas on the simulated microscope before it hands in a skill.
   - **Backup:** runs only when the other two deliver nothing.
2. **Test and repair.** A rule check and test runs show what fails. Claude gets the evidence and tries again.
3. **Choose.** Every skill faces the same rule check and the organizers' scorer on ten starts that no loop trained on. The best one
   wins.

Every step in one picture: [docs/workflow/factory_workflow.png](docs/workflow/factory_workflow.png).

## Run it

You need [pixi](https://pixi.sh). To build new skills you also need the [Claude Code CLI](https://claude.com/claude-code), logged in.

```sh
git clone https://github.com/ksuman1612/MLM3-AI-Skill-for-Autonomous-Microscopy-ANL
cd MLM3-AI-Skill-for-Autonomous-Microscopy-ANL
./setup.sh                                # Windows: powershell -ExecutionPolicy Bypass -File setup.ps1
pixi run python -m factory.selftest       # checks the setup, makes no Claude calls
```

**Test the five finished skills** (no Claude calls). Start the simulated microscope, then run the scorer in a second terminal:

```sh
pixi run twin
pixi run bench skills --seeds 5 --first-seed 100
```

**Build the skills again** (uses your Claude account):

```sh
pixi run python -m factory.build_all --llm cli --dry-run    # shows the plan, makes no Claude calls
pixi run python -m factory.build_all --llm cli --install    # builds all five and puts the best of each in skills/
```

We have run this only on an Apple Silicon Mac. The setup also covers Intel Macs, Linux and Windows, but we have not tested those.

## Results

Our own run of the organizers' scorer, on ten new starts per skill:

| Skill | Passed | Mean time | Score |
|---|---|---|---|
| [`tem_autofocus`](skills/tem_autofocus.py) | 10/10 | 0.7 s | 0.998 |
| [`eucentric_height`](skills/eucentric_height.py) | 10/10 | 1.8 s | 0.994 |
| [`center_c2_aperture`](skills/center_c2_aperture.py) | 10/10 | 1.6 s | 0.995 |
| [`find_particles`](skills/find_particles.py) | 10/10 | 20.4 s | 0.936 |
| [`raster_count`](skills/raster_count.py) | 10/10 | 6.7 s | 0.978 |
| **All five** | **50/50** | | **0.980** |

**Known limit:** on harder starts, autofocus passed 16 of 21 and failed all three on SrTiO3. All numbers:
[results/jury_benchmark](results/jury_benchmark/README.md).

## Find your way

| | |
|---|---|
| [`skills/`](skills) | the five finished skills |
| [`factory/`](factory) | the factory: loops, prompts, rule check |
| [`tasks/`](tasks) | one file per job: goal and pass rule |
| [`results/`](results) | scores and logs of the runs |
| [docs/WRITEUP.md](docs/WRITEUP.md) | the write-up |
| [HOW_IT_WORKS.md](HOW_IT_WORKS.md) | a longer explanation in plain words |
| [DETAILS.md](DETAILS.md) | full status, comparisons and credits |

License: [MIT](LICENSE)
