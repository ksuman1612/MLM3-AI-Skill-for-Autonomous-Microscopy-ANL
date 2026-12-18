import re, sys

cand = "/private/tmp/claude-503/s/995909305819/scratchpad/cand/"
fp = open(cand + "find_particles.py", encoding="utf-8").read().split("\n")
rc = open(cand + "raster_count.py", encoding="utf-8").read().split("\n")

assert fp[15] == "import importlib.util", fp[15]
assert fp[16] == "import pathlib", fp[16]
del fp[15:17]

i = fp.index("def _sibling(name):")
assert fp[i - 1] == "# ----------------------------------------------------------------------------------------------- procedures"
assert fp[i + 2].endswith("return mod")
del fp[i:i + 4]

j = [k for k, l in enumerate(fp) if 'RC = _sibling("raster_count")' in l]
assert len(j) == 1
fp[j[0]] = fp[j[0]].replace('_sibling("raster_count")', "_raster_count()")

NEEDED = ["SKILL", "acquire", "analyse_register", "analyse_small_shift", "exposure_for", "img_to_spec",
          "measure_defocus", "measure_view_shift", "set_magnification", "setup_light", "z_correct", "_bin_to"]

head = [
    "",
    "",
    "# =============================================================================================== raster_count",
    "# Yuqing Sun's raster_count.py, copied verbatim from origin/skill-factory-particles commit 5d82dd6 and",
    "# indented into this function so that find_particles is one self-contained file. The run-time sibling load",
    "# (importlib + pathlib + __file__) that the original used instead is gone. Nothing else in the copy changed.",
    "def _raster_count():",
]
body = ["    " + l if l.strip() else "" for l in rc]
tail = ["", "    class _Namespace:", '        """Attribute access for the helpers find_particles calls."""',
        "", "    ns = _Namespace()"]
tail += ["    ns.%s = %s" % (n, n) for n in NEEDED]
tail += ["    return ns", ""]

out = "\n".join(fp + head + body + tail)
out = re.sub(r"\n{4,}", "\n\n\n", out)
open("/private/tmp/claude-503/s/995909305819/scratchpad/find_particles_merged.py", "w", encoding="utf-8").write(out)
print("written", len(out.split("\n")), "lines")
