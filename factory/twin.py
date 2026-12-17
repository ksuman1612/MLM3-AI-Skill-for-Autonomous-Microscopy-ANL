"""A private, fresh headless twin per evaluation: settings left by an earlier run cannot leak into the next one."""
import contextlib
import os
import signal
import socket
import subprocess
import sys
import time

from mlm3 import edmore


@contextlib.contextmanager
def fresh(port, log_path, env=None):
    """env: extra environment for the twin, e.g. {"TEM_TWIN_TILT_BACKLASH": "0.05,0.25"} for a stress case (Justin)."""
    for p in (port, port + 1000):
        with socket.socket() as s:
            if s.connect_ex(("127.0.0.1", p)) == 0:
                raise RuntimeError("port %d is in use; choose another with --port" % p)
    with open(log_path, "w", encoding="utf-8") as log:
        proc = subprocess.Popen([sys.executable, "-m", "tem_twin3", "--headless", "--port", str(port), "--link-port",
                                 str(port + 1000), "--no-workbench"], cwd=edmore.root() / "vendor/talos-twin", stdout=log,
                                stderr=subprocess.STDOUT, start_new_session=True, env=dict(os.environ, **(env or {})))
    try:
        t = time.time()
        while "Twin ready" not in open(log_path, encoding="utf-8", errors="replace").read():
            if proc.poll() is not None or time.time() - t > 120:
                raise RuntimeError("the twin did not start, see %s" % log_path)
            time.sleep(0.5)
        yield
    finally:
        if os.name == "nt":                                          # Windows has no process groups; /T also ends the twin's browser
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(proc.pid)], capture_output=True)
        else:
            with contextlib.suppress(ProcessLookupError):
                os.killpg(proc.pid, signal.SIGTERM)
        with contextlib.suppress(subprocess.TimeoutExpired):
            proc.wait(15)
