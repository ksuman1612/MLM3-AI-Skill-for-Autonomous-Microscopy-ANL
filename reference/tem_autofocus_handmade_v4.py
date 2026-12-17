"""TEM autofocus from Thon rings, without a sign ambiguity.

One image gives only the size of the defocus, not its sign. The skill therefore first adds a known offset larger than
the expected error, so the true defocus is certainly positive, and measures it from the rings in the power spectrum.
It repeats the measurement on both sides of focus, where the bias from amplitude contrast has opposite signs and cancels,
goes to the midpoint, and checks
that all three ring fits were good and that the contrast there is lower than on either side. Without rings (a hole in the film) it looks for film nearby and moves back afterwards."""
import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Focus the objective lens from Thon rings measured at a known defocus offset; verifies the result.",
         "parameters": {"max_error_um": "largest start defocus expected, either sign (default 3.2)"}}


def _wavelength_nm(volts):
    return 1.22643 / np.sqrt(volts * (1 + 0.978476e-6 * volts))


def _image(m, size=512, exposure=0.2):
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure)
    return np.asarray(r.data, float), r.metadata.binary_result.pixel_size.x * 1e9


def _contrast(im):
    c = im[64:-64, 64:-64]
    return float(c.std() / max(c.mean(), 1e-9))


def _ring_defocus(im, px, lam, lo, hi):
    """(defocus magnitude in nm within [lo, hi], correlation of the rings with the model)."""
    n = im.shape[0]
    med = np.median(im)
    sd = 1.4826 * np.median(np.abs(im - med)) + 1e-9
    w = np.hanning(n)
    p = np.abs(np.fft.fftshift(np.fft.fft2(np.clip(im - med, -4 * sd, 4 * sd) * w[:, None] * w))) ** 2
    y, x = np.indices(p.shape) - n // 2
    r = np.hypot(x, y).astype(int).ravel()
    prof = np.log(np.bincount(r, p.ravel())[: n // 2] / np.bincount(r)[: n // 2] + 1e-12)
    k = np.arange(n // 2) / (n * px)
    use = slice(max(6, int(0.12 * n * px)), int(0.47 * n))
    ks, ps = k[use], prof[use]
    u = np.linspace(-1, 1, len(ks))
    basis = np.linalg.qr(np.vander(u, 5))[0]                         # smooth background, removed from data and model

    def flat(v):
        v = v - basis @ (basis.T @ v)
        return v / (np.linalg.norm(v) + 1e-12)

    data = flat(ps)

    def score(d):
        return float(data @ flat(np.log(np.sin(np.pi * lam * d * ks ** 2) ** 2 + 0.05)))

    for step in (20.0, 2.0):
        ds = np.arange(lo, hi + step, step)
        s = [score(d) for d in ds]
        best = ds[int(np.argmax(s))]
        lo, hi = max(best - step, 1.0), best + step
    return float(best), float(max(s))


GOOD_RINGS = 0.6                                                      # film gives about 0.95, vacuum below 0.35
SEARCH_UM = [(0, 0), (1.5, 0), (-1.5, 0), (0, 1.5), (0, -1.5), (2.5, 2.5), (-2.5, -2.5), (2.5, -2.5), (-2.5, 2.5)]


def run(microscope, max_error_um=3.2):
    m = microscope
    f = m.optics.focusing.tem
    lam = _wavelength_nm(m.optics.acceleration_voltage.value)
    start, log, reach = f.defocus, [], max_error_um * 1e3
    offset = reach + 1000.0
    f.defocus = start + offset * 1e-9
    home = m.specimen.stage.position
    for dx, dy in SEARCH_UM:
        if dx or dy:
            m.specimen.stage.absolute_move(StagePosition(x=home.x + dx * 1e-6, y=home.y + dy * 1e-6))
        im, px = _image(m)
        d, q = _ring_defocus(im, px, lam, 500.0, offset + reach + 500.0)
        log.append([round(offset), round(d), round(q, 3)])
        if q >= GOOD_RINGS:
            break
    else:                                                            # nothing to focus on: leave the lens as it was
        f.defocus = start
        m.specimen.stage.absolute_move(StagePosition(x=home.x, y=home.y))
        return {"defocus_m": float(start), "verified": False, "reason": "no Thon rings found", "rings": log}
    focus = f.defocus - d * 1e-9                                     # setting at which the defocus is zero
    found, far = [], []
    for side in (1, -1):                                             # amplitude contrast shifts the rings by the same
        f.defocus = focus + side * 1500e-9                           # phase on both sides of focus: the mean cancels it
        im, px = _image(m)
        far.append(_contrast(im))
        d, q = _ring_defocus(im, px, lam, 1000.0, 2000.0)
        log.append([side * 1500, round(d), round(q, 3)])
        found.append(f.defocus - side * d * 1e-9)
    focus = float(np.mean(found))
    f.defocus = focus
    im, px = _image(m)
    near = _contrast(im)
    if dx or dy:
        m.specimen.stage.absolute_move(StagePosition(x=home.x, y=home.y))
    good = min(r[2] for r in log[-2:]) >= GOOD_RINGS and near < min(far)
    return {"defocus_m": float(focus), "verified": bool(good), "moved_um": [dx, dy], "contrast": [near, far], "rings": log}
