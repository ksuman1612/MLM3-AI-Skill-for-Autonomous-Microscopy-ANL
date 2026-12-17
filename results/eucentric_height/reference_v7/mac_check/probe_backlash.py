"""Does the backlash setting reach the twin, and is it gone on the next fresh twin? Measures the tilt lost on reversal.

    python -m results.eucentric_height.reference_v7.mac_check.probe_backlash --port 7541   (from the repository root)

Each setting gets its own fresh twin (factory.twin.fresh), in the order default, doubled, off, default. On each, after the
official eucentric_height prepare for seed 6, the stage alternates between +1 and -1 deg alpha eight times; the loss is
|commanded - read back| after each reversal, in degrees."""
import argparse
import json
import math
import tempfile
from pathlib import Path

from autoscript_tem_microscope_client.structures import StagePosition
from mlm3 import skills

from factory import twin

ap = argparse.ArgumentParser()
ap.add_argument("--port", type=int, required=True)
a = ap.parse_args()
log = Path(tempfile.mkdtemp()) / "twin.log"
for setting in (None, "0.05,0.25", "0", None):
    with twin.fresh(a.port, log, setting and {"TEM_TWIN_TILT_BACKLASH": setting}):
        m = skills.connect(a.port)
        skills.prepare(m, "eucentric_height", 6)
        st, lost = m.specimen.stage, []
        st.absolute_move(StagePosition(a=math.radians(-1.0)))
        for k in range(8):
            target = 1.0 if k % 2 == 0 else -1.0
            st.absolute_move(StagePosition(a=math.radians(target)))
            lost.append(round(abs(target - math.degrees(st.position.a)), 4))
        st.absolute_move(StagePosition(a=0.0))
    print(json.dumps({"TEM_TWIN_TILT_BACKLASH": setting or "unset (default 0.02-0.08)", "lost_deg": lost,
                      "min": min(lost), "max": max(lost)}), flush=True)
