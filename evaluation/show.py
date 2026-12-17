"""Put a seeded task state on the twin and take one image, so the GUI shows what a skill starts from."""
import sys
from autoscript_tem_microscope_client.enumerations import CameraType
from mlm3 import skills

task, seed = (sys.argv[1] if len(sys.argv) > 1 else "tem_autofocus"), int(sys.argv[2]) if len(sys.argv) > 2 else 4
m = skills.connect()
params, _ = skills.prepare(m, task, seed)
m.acquisition.acquire_camera_image(CameraType.BM_CETA, 1024, 0.5)
print(task, "seed", seed, "params", params, "defocus_nm %.0f" % skills.metrics(m)["defocus_nm"])
