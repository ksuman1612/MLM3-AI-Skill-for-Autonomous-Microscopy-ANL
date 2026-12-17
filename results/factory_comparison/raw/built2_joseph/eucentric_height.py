import numpy as np, math, time
from scipy import ndimage
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Eucentric height from focus: true defocus = height error + lens change. Spread the beam, "
                        "find the lens offset of minimum specimen contrast (noise-normalised band power) at 50 kx "
                        "then 98 kx, move Z by that offset, restore lens, verify focus sits at lens 0.",
         "parameters": {}}

FRC = {}
EXP_MAX = 10.0

def acq(m, exp, size=512):
    exp = float(np.clip(exp, 0.01, EXP_MAX))
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
    return np.asarray(r.data, dtype=float)

def illum_ok(img):
    n = img.shape[0]; k = 40
    c = img[n//2-64:n//2+64, n//2-64:n//2+64].mean()
    if c < 50:
        return False, c
    corners = [img[:k, :k].mean(), img[:k, -k:].mean(), img[-k:, :k].mean(), img[-k:, -k:].mean()]
    return (0.7 < min(corners) / c < 1.4), c

def power(img, f1, f2):
    c = img[32:-32, 32:-32]
    lo = ndimage.gaussian_filter(c, 16)
    hp = c / np.maximum(lo, 1e-6) - 1.0
    n0, n1 = hp.shape
    key = (n0, n1)
    if key not in FRC:
        w = np.outer(np.hanning(n0), np.hanning(n1))
        fy = np.fft.fftfreq(n0)[:, None]; fx = np.fft.fftfreq(n1)[None, :]
        FRC[key] = (w, np.sqrt(fx ** 2 + fy ** 2))
    w, fr = FRC[key]
    F = np.abs(np.fft.fft2(hp * w)) ** 2 / (w ** 2).sum()
    sel = (fr >= f1) & (fr < f2)
    nsel = (fr >= 0.4) & (fr < 0.5)
    return float(F[sel].mean() / max(F[nsel].mean(), 1e-30))

def vertex(ds, ps, i, half=2):
    lo = max(0, i - half); hi = min(len(ds), i + half + 1)
    x = np.array(ds[lo:hi]); y = np.array(ps[lo:hi])
    if len(x) >= 3:
        a, b, c = np.polyfit(x, y, 2)
        if a > 0:
            v = -b / (2 * a)
            step = (x.max() - x.min()) / max(len(x) - 1, 1)
            return float(np.clip(v, x.min() - 0.5 * step, x.max() + 0.5 * step)), True
    return float(ds[i]), False

def run(microscope, **params):
    m = microscope
    t0 = time.time()
    log = {}
    mag0 = m.optics.magnification.value
    I0 = m.optics.intensity
    df0 = m.optics.focusing.tem.defocus
    p0 = m.specimen.stage.position
    z0 = p0.z
    zcur = z0
    verified = False
    LIM = 29e-6

    def setlens(d):
        m.optics.focusing.tem.defocus = df0 + float(np.clip(d, -LIM, LIM))

    try:
        vals = list(m.optics.magnification.available_values)
        def setmag(x):
            i = int(np.argmin([abs(v.nominal - x) for v in vals]))
            m.optics.magnification.value = vals[i]
            return vals[i].nominal
        setmag(50000)
        chosen = None; mu = 0
        for I in [0.9, 0.1, 0.75, 0.25, 1.0]:
            m.optics.intensity = I
            img = acq(m, 1.0)
            ok, mu = illum_ok(img)
            log.setdefault("illum", []).append([I, round(float(mu), 1)])
            if ok:
                chosen = I; break
        if chosen is None:
            m.optics.intensity = 0.9
            mu = max(acq(m, 1.0).mean(), 1.0)
        exp50 = float(np.clip(30000.0 / max(mu, 1.0), 0.5, EXP_MAX))
        exp98 = float(np.clip(exp50 * 4.0, 0.5, EXP_MAX))
        log["exp"] = [exp50, exp98]

        dc = None
        for rnd in range(3):
            ds = [x * 1e-6 for x in range(-30, 31, 5)]
            ds[0] = -LIM; ds[-1] = LIM
            setlens(ds[0] - 2e-6)
            ps = []
            for d in ds:
                setlens(d)
                ps.append(power(acq(m, exp50), 0.05, 0.2))
            i = int(np.argmin(ps))
            log.setdefault("coarse", []).append({"z": zcur, "p": [round(p, 3) for p in ps], "i": i})
            if 0 < i < len(ds) - 1:
                dc, _ = vertex(ds, ps, i, 1)
                break
            zcur = zcur + ds[i]
            m.specimen.stage.absolute_move(StagePosition(z=zcur))
        if dc is None:
            dc = 0.0

        setmag(98000)
        ds = [float(np.clip(dc + k * 1e-6, -LIM, LIM)) for k in range(-4, 5)]
        setlens(ds[0] - 2e-6)
        ps = []
        for d in ds:
            setlens(d)
            ps.append(power(acq(m, exp98), 0.08, 0.3))
        i = int(np.argmin(ps))
        dstar, okf = vertex(ds, ps, i, 2)
        log["fine"] = {"ds": ds, "p": [round(p, 3) for p in ps], "dstar": dstar, "ok": okf}
        zcur = zcur + dstar
        m.specimen.stage.absolute_move(StagePosition(z=zcur))

        for it in range(3):
            dv = [-1.5e-6, 0.0, 1.5e-6]
            setlens(-3.5e-6)
            pv = []
            for d in dv:
                setlens(d)
                pv.append(power(acq(m, exp98), 0.08, 0.3))
            a, b, c = np.polyfit(np.array(dv), np.array(pv), 2)
            if a > 0:
                v = -b / (2 * a)
            else:
                v = dv[int(np.argmin(pv))] * 1.5
            v = float(np.clip(v, -3e-6, 3e-6))
            log.setdefault("verify", []).append([zcur, v, [round(p, 3) for p in pv]])
            if a > 0 and abs(v) < 0.3e-6:
                verified = True
                break
            zcur = zcur + v
            m.specimen.stage.absolute_move(StagePosition(z=zcur))
    except Exception as e:
        log["error"] = repr(e)
        verified = False
    finally:
        try:
            m.optics.focusing.tem.defocus = df0
        except Exception:
            pass
        try:
            m.optics.intensity = I0
            m.optics.magnification.value = mag0
        except Exception:
            pass
    log["z_start"] = z0
    log["z_final"] = zcur
    log["time"] = time.time() - t0
    return {"verified": bool(verified), "z_m": zcur, "log": log}
