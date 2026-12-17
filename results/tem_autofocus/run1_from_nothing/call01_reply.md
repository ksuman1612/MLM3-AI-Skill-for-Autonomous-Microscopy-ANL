The skill measures defocus from Thon rings, not sharpness. All images show the same area, so at each spatial frequency the power is `B(k) + S(k)·sin²(πλk²z + φ)`, where only z changes, by known lens steps. B and S are solved linearly per k, so no background or particle-shape model is needed. One global search finds the focus setting and the amplitude-contrast phase φ. Unequal lens steps resolve the sign.

- **Round 1:** three wide steps locate focus, searching ±7 µm.
- **Round 2:** three new images bracket the estimate. `verified` requires that they alone reproduce the joint result within 40 nm, with a good and unique fit.
- **Recovery:** it does further rounds if the check fails, and moves the stage if the field shows no usable signal.

A normal run takes six 1024 images, roughly 12 to 24 s at the quoted camera speed. The thresholds are reasoned estimates, not yet tested on the twin.

```python
import math
import time

import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {
    "name": "tem_autofocus",
    "task": "tem_autofocus",
    "instrument": "TEM",
    "description": "Focus the objective lens by a joint Thon-ring fit to a "
                   "short defocus series, checked with independent images.",
    "parameters": {},
}

SIZE = 1024
EXPOSURE_S = 1.0
SEARCH_NM = 7000.0      # focus is searched this far either side of the start
TIME_BUDGET_S = 42.0    # no new round is started after this


def wavelength_nm(volts):
    """Relativistic electron wavelength in nm."""
    return 1.226426 / math.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def power_spectrum(image, pixel_nm):
    """Rotationally averaged power in bins that are uniform in k^2 (nm^-2)."""
    a = np.asarray(image, dtype=float)
    n = min(a.shape[0], a.shape[1])
    a = a[:n, :n]
    mean = float(a.mean())
    if mean <= 0:
        mean = 1.0
    a = a / mean - 1.0
    w = np.hanning(n)
    f = np.fft.rfft2(a * w[:, None] * w[None, :])
    p = f.real ** 2 + f.imag ** 2
    ky = np.fft.fftfreq(n, pixel_nm)
    kx = np.fft.rfftfreq(n, pixel_nm)
    k2 = ky[:, None] ** 2 + kx[None, :] ** 2

    kmax = min(0.9 * 0.5 / pixel_nm, 1.4)
    lo, hi, step = 0.02, kmax ** 2, 0.01
    nb = max(int((hi - lo) / step), 10)
    step = (hi - lo) / nb
    idx = np.floor((k2 - lo) / step).astype(int)
    ok = (idx >= 0) & (idx < nb)
    idx = idx[ok]
    count = np.maximum(np.bincount(idx, minlength=nb), 1)
    power = np.bincount(idx, weights=p[ok], minlength=nb) / count
    centre = np.bincount(idx, weights=k2[ok], minlength=nb) / count
    return centre, power


def cost_map(lens, y, k2, lam, zgrid, phis):
    """Residual for each (phi, focus setting).

    y has shape (images, bins) with zero mean over the images. In each bin an
    offset and a non-negative CTF amplitude are solved in closed form.
    """
    tss = np.sum(y ** 2, axis=0)
    out = np.empty((len(phis), len(zgrid)))
    dz = lens[None, :] - zgrid[:, None]
    chi = math.pi * lam * dz[:, :, None] * k2[None, None, :]
    for i, phi in enumerate(phis):
        s = np.sin(chi + phi) ** 2
        s = s - s.mean(axis=1, keepdims=True)
        sy = np.sum(s * y[None, :, :], axis=1)
        ss = np.sum(s * s, axis=1) + 1e-6
        gain = np.where(sy > 0, sy ** 2 / ss, 0.0)
        out[i] = np.sum(tss[None, :] - gain, axis=1)
    return out, float(np.sum(tss))


def fit_focus(records, k2, lam):
    """Lens setting (nm, relative to the start) at which defocus is zero."""
    lens = np.array([r[0] for r in records], dtype=float)
    p = np.array([r[1] for r in records], dtype=float)
    y = p / np.maximum(p.mean(axis=0, keepdims=True), 1e-30) - 1.0

    zgrid = np.arange(-SEARCH_NM, SEARCH_NM + 1.0, 20.0)
    phis = np.linspace(-0.6, 0.6, 13)
    cost, tss = cost_map(lens, y, k2, lam, zgrid, phis)
    i, j = np.unravel_index(int(np.argmin(cost)), cost.shape)
    z0, phi0 = float(zgrid[j]), float(phis[i])

    zfine = z0 + np.arange(-60.0, 61.0, 2.0)
    pfine = np.clip(phi0 + np.linspace(-0.1, 0.1, 9), -0.6, 0.6)
    fine, tss = cost_map(lens, y, k2, lam, zfine, pfine)
    a, b = np.unravel_index(int(np.argmin(fine)), fine.shape)
    best = max(float(fine[a, b]), 1e-12)
    z = float(zfine[b])

    far = np.abs(zgrid - z) > 300.0
    rival = float(cost[:, far].min())
    return {
        "z": z,
        "phi": float(pfine[a]),
        "r2": 1.0 - best / max(tss, 1e-12),
        "margin": rival / best,
        "edge": abs(z) > SEARCH_NM - 100.0,
    }


def run(microscope, **params) -> dict:
    t0 = time.time()
    m = microscope
    tem = m.optics.focusing.tem
    start = float(tem.defocus)
    lam = wavelength_nm(float(m.optics.acceleration_voltage.value))

    k2 = None
    records = []
    history = []
    estimate = None
    verified = False
    images = 0
    moves = 0
    round_s = 0.0

    wide = [0.0, -900.0, 1300.0]
    brackets = [
        [-800.0, 600.0, 0.0],
        [900.0, -500.0, 250.0],
        [-1100.0, 750.0, -300.0],
    ]
    bracket_no = 0

    while True:
        elapsed = time.time() - t0
        if history and elapsed + round_s > TIME_BUDGET_S:
            break
        t_round = time.time()

        first = estimate is None
        if first:
            settings = list(wide)
        else:
            steps = brackets[bracket_no % len(brackets)]
            settings = [estimate + s for s in steps]
            bracket_no += 1

        new = []
        for rel in settings:
            tem.defocus = start + rel * 1e-9
            time.sleep(0.1)
            r = m.acquisition.acquire_camera_image(
                CameraType.BM_CETA, SIZE, EXPOSURE_S)
            pixel_nm = float(r.metadata.binary_result.pixel_size.x) * 1e9
            k2, p = power_spectrum(r.data, pixel_nm)
            new.append((rel, p))
            images += 1
        records.extend(new)

        if first:
            joint = fit_focus(records, k2, lam)
            history.append({"stage": "wide", "joint": joint})
            no_signal = joint["r2"] < 0.35 or joint["edge"]
            if no_signal and moves < 1:
                # Probably an empty hole or solid metal: try a nearby area.
                pos = m.specimen.stage.position
                m.specimen.stage.absolute_move(
                    StagePosition(x=float(pos.x) + 4.0e-7,
                                  y=float(pos.y) + 2.5e-7))
                moves += 1
                records = []
                round_s = time.time() - t_round
                if time.time() - t0 + round_s > TIME_BUDGET_S:
                    estimate = joint["z"]
                    break
                continue
            estimate = joint["z"]
        else:
            alone = fit_focus(new, k2, lam)
            everything = fit_focus(records, k2, lam)
            # Refit without strongly defocused images, whose rings are damped
            # by the limited coherence of the source.
            near = [r for r in records
                    if abs(r[0] - everything["z"]) < 2500.0]
            if len(near) >= 4:
                joint = fit_focus(near, k2, lam)
            else:
                joint = everything
            history.append({"stage": "bracket", "joint": joint,
                            "independent": alone})
            previous = estimate
            estimate = joint["z"]
            verified = bool(
                abs(joint["z"] - alone["z"]) < 40.0
                and abs(joint["z"] - previous) < 150.0
                and joint["r2"] > 0.5
                and joint["margin"] > 1.1
                and alone["margin"] > 1.1
                and not joint["edge"]
            )
            if verified:
                break
        round_s = time.time() - t_round

    if estimate is None:
        estimate = 0.0
    final = start + estimate * 1e-9
    tem.defocus = final

    return {
        "verified": bool(verified),
        "start_lens_defocus_m": start,
        "final_lens_defocus_m": final,
        "estimated_start_defocus_m": -estimate * 1e-9,
        "images": images,
        "stage_moves": moves,
        "fits": history,
        "elapsed_s": time.time() - t0,
    }
```