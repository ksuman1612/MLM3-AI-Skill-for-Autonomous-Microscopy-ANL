"""Alternative loops, selected with `python -m factory.loop <task> --mode <name>`.

`single` is the loop in factory/loop.py itself and needs nothing here.
"""
MODES = {"stateless": "factory.modes.stateless.cli"}


def split_mode(argv):
    """(mode name, argv without the --mode option). Accepts `--mode x` and `--mode=x`."""
    rest, mode = [], "single"
    it = iter(range(len(argv)))
    for i in it:
        a = argv[i]
        if a == "--mode":
            if i + 1 >= len(argv):
                raise SystemExit("--mode needs a name; known: single, " + ", ".join(sorted(MODES)))
            mode = argv[i + 1]
            next(it)
        elif a.startswith("--mode="):
            mode = a.split("=", 1)[1]
        else:
            rest.append(a)
    return mode, rest


def run_mode(mode, argv):
    """Hand the remaining command line to the mode's own CLI; returns its exit code."""
    if mode not in MODES:
        raise SystemExit("unknown mode %r; known: single, %s" % (mode, ", ".join(sorted(MODES))))
    import importlib
    return importlib.import_module(MODES[mode]).main(argv)
