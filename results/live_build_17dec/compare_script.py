"""Score hand-in and newly built skills one after another, one fresh twin each, seeds 900-909."""
import hashlib, json, shutil, subprocess, sys
from pathlib import Path
ROOT, OUT = Path.cwd(), Path("runs/final_compare")
L = Path("runs/build_all/live_17dec")
TASKS = ["raster_count", "eucentric_height", "center_c2_aperture", "tem_autofocus", "find_particles"]
rows, seen = [], set()
for t in TASKS:
    for who, p in (("handin", Path("skills")/f"{t}.py"), ("live_stateless", Path("runs/stateless/delivered")/f"{t}.py"),
                   ("live_single", L/t/"candidates"/"single.py")):
        if not p.is_file():
            print(t, who, "no file", flush=True); continue
        sha = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
        if (t, sha) in seen: continue
        seen.add((t, sha))
        d = OUT/t/who; shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
        shutil.copy(p, d/f"{t}.py")
        gate = subprocess.run([sys.executable, "factory/checker.py", str(d/f"{t}.py")], capture_output=True, text=True, encoding="utf-8").stdout.strip()
        with open(d/"score.log", "w", encoding="utf-8") as f:
            subprocess.run([sys.executable, "-u", "-m", "factory.build_all", "_score", str(d), t, json.dumps(list(range(900, 910))), "7690"],
                           cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
        r = json.loads((d/"result.json").read_text(encoding="utf-8")) if (d/"result.json").is_file() else {"error": "see score.log"}
        rows.append({"task": t, "who": who, "sha": sha, "gate": gate.split()[-1] if gate else "?", "result": r})
        print(t, who, sha, rows[-1]["gate"], {k: r.get(k) for k in ("success_rate", "score", "mean_seconds", "error") if k in r}, flush=True)
(OUT/"compare.json").write_text(json.dumps(rows, indent=1, default=float), encoding="utf-8")
