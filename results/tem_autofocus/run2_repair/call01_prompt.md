# Task
name: tem_autofocus
goal: Bring the objective lens to focus (true defocus zero) in TEM imaging. The start defocus is 0.5 to 3 um, either
  sign, at 200 kx on gold particles on holey carbon.
success: abs(true defocus) < 50 nm
parameters: {}
time_limit_s: 60


## Microscope calls (AutoScript; `m` is the microscope passed to run)

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

- image: r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure_s); r.data (2D array, counts with shot
  noise); r.metadata.binary_result.pixel_size.x (m). size 512, 1024, 2048 or 4096. About 1 s at 512, 2 to 4 s at 1024.
- focus: m.optics.focusing.tem.defocus (m, read and write). The reading is the lens setting, not the true defocus:
  the two differ by an unknown offset of several um that depends on the specimen height, so only changes of it carry meaning.
- stage: m.specimen.stage.position (.x .y .z in m, .a .b in rad); m.specimen.stage.absolute_move(StagePosition(x=, y=, z=, a=))
  with any subset of axes. Alpha tilt is limited to +-70 degrees.
- magnification: v = list(m.optics.magnification.available_values); m.optics.magnification.value = v[i]; v[i].nominal is the
  number. The field of view is about 3.0 um at 20 kx, 1.2 um at 50 kx, 0.6 um at 98 kx and 0.31 um at 190 kx.
- high tension: m.optics.acceleration_voltage.value (V).
- illumination: m.optics.intensity (C2 lens, 0 to 1); m.optics.deflectors.beam_shift = Point(x, y) (m);
  m.optics.stigmators.condenser_stigmator = Point(x, y); m.optics.aperture_mechanisms.C2.position = Point(x, y).

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

# Your latest version (v00)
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

# Evidence
All official seeds pass (score 0.966). ## Stress cases: other specimens, and views that start on a hole
pass rate 0.22, mean time 33.2 s, score 0.200
seed 1 on hole: FAIL, 38.9 s, 24 images, check {"defocus_nm": 4538.114289283865}
seed 2 on hole: FAIL, 41.7 s, 30 images, check {"defocus_nm": 2665.807386414405}
seed 3 on hole: FAIL, 37.6 s, 27 images, check {"defocus_nm": 3209.505222912548}
seed 1 on MgO_cubes_on_lacey: pass, 11.5 s, 6 images, check {"defocus_nm": -9.626082704956627}
seed 2 on MgO_cubes_on_lacey: pass, 10.2 s, 6 images, check {"defocus_nm": -9.58810950206449}
seed 3 on MgO_cubes_on_lacey: FAIL, 38.6 s, 21 images, check {"defocus_nm": 7769.187947815396}
seed 1 on SrTiO3_ion_milled: FAIL, 40.8 s, 27 images, check {"defocus_nm": 2864.473239708833}
seed 2 on SrTiO3_ion_milled: FAIL, 41.4 s, 30 images, check {"defocus_nm": -5149.528634232241}
seed 3 on SrTiO3_ion_milled: FAIL, 38.2 s, 27 images, check {"defocus_nm": 6975.209115781603}

--- seed 1 on hole (FAIL): start {'defocus_nm': 1038.0381930317687}
returned: {"verified": false, "start_lens_defocus_m": 2.795420302284863e-07, "final_lens_defocus_m": 3.7795420302284865e-06, "estimated_start_defocus_m": -3.5000000000000004e-06, "images": 24, "stage_moves": 0, "fits": [{"stage": "wide", "joint": {"z": 1336.0, "phi": 0.0, "r2": 0.3853209639484563, "margin": 1.0237792988764332, "edge": false}}, {"stage": "bracket", "joint": {"z": 1348.0, "phi": 0.09999999999999998, "r2": 0.1909393226297248, "margin": 1.0129020339216015, "edge": false}, "independent": {"z": 4470.0, "phi": -0.47500000000000003, "r2": 0.37573678262169263, "margin": 1.02682957104512, "edge": false}}, {"stage": "bracket", "joint": {"z": -316.0, "phi": -0.6, "r2": 0.11513370507458764, "margi
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 1038.054, "size": 1024, "lens_nm": 280, "stage_xy_um": [4.03, -2.61], "mean": 14515.0, "contrast": 0.0193}
  {"defocus_nm": 138.083, "size": 1024, "lens_nm": -620, "stage_xy_um": [4.03, -2.61], "mean": 14293.5, "contrast": 0.0194}
  {"defocus_nm": 2344.073, "size": 1024, "lens_nm": 1580, "stage_xy_um": [4.03, -2.61], "mean": 14849.6, "contrast": 0.019}
  {"defocus_nm": 1574.07, "size": 1024, "lens_nm": 816, "stage_xy_um": [4.03, -2.61], "mean": 14652.5, "contrast": 0.0192}
  {"defocus_nm": 2980.059, "size": 1024, "lens_nm": 2216, "stage_xy_um": [4.03, -2.61], "mean": 15017.4, "contrast": 0.0189}
  {"defocus_nm": 2374.06, "size": 1024, "lens_nm": 1616, "stage_xy_um": [4.03, -2.61], "mean": 14859.4, "contrast": 0.0191}
  {"defocus_nm": 3292.058, "size": 1024, "lens_nm": 2528, "stage_xy_um": [4.03, -2.61], "mean": 15103.7, "contrast": 0.0189}
  {"defocus_nm": 1886.059, "size": 1024, "lens_nm": 1128, "stage_xy_um": [4.03, -2.61], "mean": 14735.0, "contrast": 0.0191}
  {"defocus_nm": 2642.067, "size": 1024, "lens_nm": 1878, "stage_xy_um": [4.03, -2.61], "mean": 14931.7, "contrast": 0.019}
  {"defocus_nm": -377.917, "size": 1024, "lens_nm": -1136, "stage_xy_um": [4.03, -2.61], "mean": 14172.8, "contrast": 0.0195}
  {"defocus_nm": 1478.065, "size": 1024, "lens_nm": 714, "stage_xy_um": [4.03, -2.61], "mean": 14631.6, "contrast": 0.0192}
  {"defocus_nm": 422.072, "size": 1024, "lens_nm": -336, "stage_xy_um": [4.03, -2.61], "mean": 14368.8, "contrast": 0.0194}
  {"defocus_nm": 2456.073, "size": 1024, "lens_nm": 1692, "stage_xy_um": [4.03, -2.61], "mean": 14884.2, "contrast": 0.019}
  {"defocus_nm": 3856.065, "size": 1024, "lens_nm": 3092, "stage_xy_um": [4.03, -2.61], "mean": 15254.9, "contrast": 0.0188}
  {"defocus_nm": 3250.085, "size": 1024, "lens_nm": 2492, "stage_xy_um": [4.03, -2.61], "mean": 15094.0, "contrast": 0.0189}
  {"defocus_nm": 4158.092, "size": 1024, "lens_nm": 3394, "stage_xy_um": [4.03, -2.61], "mean": 15339.2, "contrast": 0.0187}
  {"defocus_nm": 2752.081, "size": 1024, "lens_nm": 1994, "stage_xy_um": [4.03, -2.61], "mean": 14964.0, "contrast": 0.019}
  {"defocus_nm": 3508.076, "size": 1024, "lens_nm": 2744, "stage_xy_um": [4.03, -2.61], "mean": 15164.4, "contrast": 0.0189}
  {"defocus_nm": 2712.088, "size": 1024, "lens_nm": 1954, "stage_xy_um": [4.03, -2.61], "mean": 14950.5, "contrast": 0.0189}
  {"defocus_nm": 4568.103, "size": 1024, "lens_nm": 3804, "stage_xy_um": [4.03, -2.61], "mean": 15452.0, "contrast": 0.0187}
  {"defocus_nm": 3512.11, "size": 1024, "lens_nm": 2754, "stage_xy_um": [4.03, -2.61], "mean": 15166.3, "contrast": 0.0188}
  {"defocus_nm": 3760.119, "size": 1024, "lens_nm": 2996, "stage_xy_um": [4.03, -2.61], "mean": 15234.8, "contrast": 0.0188}
  {"defocus_nm": 5160.111, "size": 1024, "lens_nm": 4396, "stage_xy_um": [4.03, -2.61], "mean": 15616.0, "contrast": 0.0186}
  {"defocus_nm": 4554.12, "size": 1024, "lens_nm": 3796, "stage_xy_um": [4.03, -2.61], "mean": 15447.4, "contrast": 0.0187}

--- seed 2 on hole (FAIL): start {'defocus_nm': 751.7580998234013}
returned: {"verified": false, "start_lens_defocus_m": -1.8657241291471906e-06, "final_lens_defocus_m": 4.227587085280964e-08, "estimated_start_defocus_m": -1.908e-06, "images": 30, "stage_moves": 0, "fits": [{"stage": "wide", "joint": {"z": 1358.0, "phi": 0.24999999999999994, "r2": 0.43546102860706515, "margin": 1.1050539864905835, "edge": false}}, {"stage": "bracket", "joint": {"z": 1936.0, "phi": 0.14999999999999997, "r2": 0.21325711970355088, "margin": 1.0308432142639008, "edge": false}, "independent": {"z": 1892.0, "phi": -0.6, "r2": 0.4204200620058489, "margin": 1.108660499611009, "edge": false}}, {"stage": "bracket", "joint": {"z": 658.0, "phi": -0.42500000000000004, "r2": 0.11295525420859864, "
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 751.742, "size": 1024, "lens_nm": -1866, "stage_xy_um": [0.27, -3.41], "mean": 14452.4, "contrast": 0.0193}
  {"defocus_nm": -148.246, "size": 1024, "lens_nm": -2766, "stage_xy_um": [0.27, -3.41], "mean": 14231.5, "contrast": 0.0195}
  {"defocus_nm": 2057.767, "size": 1024, "lens_nm": -566, "stage_xy_um": [0.27, -3.41], "mean": 14783.0, "contrast": 0.0191}
  {"defocus_nm": 1309.773, "size": 1024, "lens_nm": -1308, "stage_xy_um": [0.27, -3.41], "mean": 14591.6, "contrast": 0.0192}
  {"defocus_nm": 2715.768, "size": 1024, "lens_nm": 92, "stage_xy_um": [0.27, -3.41], "mean": 14952.1, "contrast": 0.019}
  {"defocus_nm": 2109.763, "size": 1024, "lens_nm": -508, "stage_xy_um": [0.27, -3.41], "mean": 14797.2, "contrast": 0.019}
  {"defocus_nm": 3593.767, "size": 1024, "lens_nm": 970, "stage_xy_um": [0.27, -3.41], "mean": 15187.3, "contrast": 0.0188}
  {"defocus_nm": 2187.772, "size": 1024, "lens_nm": -430, "stage_xy_um": [0.27, -3.41], "mean": 14818.7, "contrast": 0.0191}
  {"defocus_nm": 2943.777, "size": 1024, "lens_nm": 320, "stage_xy_um": [0.27, -3.41], "mean": 15015.8, "contrast": 0.0189}
  {"defocus_nm": 309.778, "size": 1024, "lens_nm": -2308, "stage_xy_um": [0.27, -3.41], "mean": 14347.0, "contrast": 0.0194}
  {"defocus_nm": 2165.767, "size": 1024, "lens_nm": -458, "stage_xy_um": [0.27, -3.41], "mean": 14816.1, "contrast": 0.019}
  {"defocus_nm": 1109.776, "size": 1024, "lens_nm": -1508, "stage_xy_um": [0.27, -3.41], "mean": 14547.2, "contrast": 0.0192}
  {"defocus_nm": 659.773, "size": 1024, "lens_nm": -1958, "stage_xy_um": [0.27, -3.41], "mean": 14434.6, "contrast": 0.0193}
  {"defocus_nm": 2065.789, "size": 1024, "lens_nm": -558, "stage_xy_um": [0.27, -3.41], "mean": 14791.9, "contrast": 0.0191}
  {"defocus_nm": 1459.805, "size": 1024, "lens_nm": -1158, "stage_xy_um": [0.27, -3.41], "mean": 14636.2, "contrast": 0.0192}
  {"defocus_nm": 2345.791, "size": 1024, "lens_nm": -278, "stage_xy_um": [0.27, -3.41], "mean": 14863.0, "contrast": 0.019}
  {"defocus_nm": 939.787, "size": 1024, "lens_nm": -1678, "stage_xy_um": [0.27, -3.41], "mean": 14504.8, "contrast": 0.0193}
  {"defocus_nm": 1695.799, "size": 1024, "lens_nm": -928, "stage_xy_um": [0.27, -3.41], "mean": 14695.2, "contrast": 0.0192}
  {"defocus_nm": 325.82, "size": 1024, "lens_nm": -2292, "stage_xy_um": [0.27, -3.41], "mean": 14356.1, "contrast": 0.0194}
  {"defocus_nm": 2181.812, "size": 1024, "lens_nm": -442, "stage_xy_um": [0.27, -3.41], "mean": 14825.4, "contrast": 0.019}
  {"defocus_nm": 1125.806, "size": 1024, "lens_nm": -1492, "stage_xy_um": [0.27, -3.41], "mean": 14557.2, "contrast": 0.0192}
  {"defocus_nm": 1303.787, "size": 1024, "lens_nm": -1320, "stage_xy_um": [0.27, -3.41], "mean": 14602.7, "contrast": 0.0192}
  {"defocus_nm": 2703.795, "size": 1024, "lens_nm": 80, "stage_xy_um": [0.27, -3.41], "mean": 14961.5, "contrast": 0.019}
  {"defocus_nm": 2097.825, "size": 1024, "lens_nm": -520, "stage_xy_um": [0.27, -3.41], "mean": 14802.5, "contrast": 0.0191}
  {"defocus_nm": 3617.819, "size": 1024, "lens_nm": 994, "stage_xy_um": [0.27, -3.41], "mean": 15202.3, "contrast": 0.0188}
  {"defocus_nm": 2211.823, "size": 1024, "lens_nm": -406, "stage_xy_um": [0.27, -3.41], "mean": 14831.5, "contrast": 0.0191}
  {"defocus_nm": 2967.813, "size": 1024, "lens_nm": 344, "stage_xy_um": [0.27, -3.41], "mean": 15030.8, "contrast": 0.0189}
  {"defocus_nm": 1585.811, "size": 1024, "lens_nm": -1032, "stage_xy_um": [0.27, -3.41], "mean": 14671.2, "contrast": 0.0192}
  {"defocus_nm": 3441.824, "size": 1024, "lens_nm": 818, "stage_xy_um": [0.27, -3.41], "mean": 15155.4, "contrast": 0.0188}
  {"defocus_nm": 2385.815, "size": 1024, "lens_nm": -232, "stage_xy_um": [0.27, -3.41], "mean": 14877.2, "contrast": 0.019}

--- seed 3 on hole (FAIL): start {'defocus_nm': -2336.4383814297476}
returned: {"verified": false, "start_lens_defocus_m": -5.872471540691948e-07, "final_lens_defocus_m": 4.964752845930806e-06, "estimated_start_defocus_m": -5.552e-06, "images": 27, "stage_moves": 0, "fits": [{"stage": "wide", "joint": {"z": 3488.0, "phi": 0.35, "r2": 0.40940670895578024, "margin": 1.0869455385789057, "edge": false}}, {"stage": "bracket", "joint": {"z": 4142.0, "phi": 0.29999999999999993, "r2": 0.30478555448723765, "margin": 1.0327441248648295, "edge": false}, "independent": {"z": -1172.0, "phi": -0.15, "r2": 0.36970448107994425, "margin": 1.0108168465183702, "edge": false}}, {"stage": "bracket", "joint": {"z": 4442.0, "phi": -0.07500000000000004, "r2": 0.155105198511702, "margin": 1.00
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2336.437, "size": 1024, "lens_nm": -587, "stage_xy_um": [-0.26, -4.08], "mean": 13724.7, "contrast": 0.0198}
  {"defocus_nm": -3242.442, "size": 1024, "lens_nm": -1487, "stage_xy_um": [-0.26, -4.08], "mean": 13520.0, "contrast": 0.0199}
  {"defocus_nm": -1036.443, "size": 1024, "lens_nm": 713, "stage_xy_um": [-0.26, -4.08], "mean": 14028.9, "contrast": 0.0196}
  {"defocus_nm": 351.566, "size": 1024, "lens_nm": 2101, "stage_xy_um": [-0.26, -4.08], "mean": 14365.5, "contrast": 0.0194}
  {"defocus_nm": 1751.55, "size": 1024, "lens_nm": 3501, "stage_xy_um": [-0.26, -4.08], "mean": 14716.1, "contrast": 0.0191}
  {"defocus_nm": 1145.542, "size": 1024, "lens_nm": 2901, "stage_xy_um": [-0.26, -4.08], "mean": 14561.4, "contrast": 0.0192}
  {"defocus_nm": 2705.543, "size": 1024, "lens_nm": 4455, "stage_xy_um": [-0.26, -4.08], "mean": 14959.3, "contrast": 0.019}
  {"defocus_nm": 1299.533, "size": 1024, "lens_nm": 3055, "stage_xy_um": [-0.26, -4.08], "mean": 14597.6, "contrast": 0.0192}
  {"defocus_nm": 2055.538, "size": 1024, "lens_nm": 3805, "stage_xy_um": [-0.26, -4.08], "mean": 14790.5, "contrast": 0.0191}
  {"defocus_nm": 999.529, "size": 1024, "lens_nm": 2755, "stage_xy_um": [-0.26, -4.08], "mean": 14522.0, "contrast": 0.0193}
  {"defocus_nm": 2855.535, "size": 1024, "lens_nm": 4605, "stage_xy_um": [-0.26, -4.08], "mean": 14998.6, "contrast": 0.019}
  {"defocus_nm": 1799.525, "size": 1024, "lens_nm": 3555, "stage_xy_um": [-0.26, -4.08], "mean": 14723.2, "contrast": 0.0191}
  {"defocus_nm": 2085.523, "size": 1024, "lens_nm": 3835, "stage_xy_um": [-0.26, -4.08], "mean": 14794.1, "contrast": 0.0191}
  {"defocus_nm": 3485.508, "size": 1024, "lens_nm": 5235, "stage_xy_um": [-0.26, -4.08], "mean": 15161.2, "contrast": 0.0188}
  {"defocus_nm": 2879.5, "size": 1024, "lens_nm": 4635, "stage_xy_um": [-0.26, -4.08], "mean": 14998.9, "contrast": 0.019}
  {"defocus_nm": 3765.492, "size": 1024, "lens_nm": 5515, "stage_xy_um": [-0.26, -4.08], "mean": 15233.7, "contrast": 0.0188}
  {"defocus_nm": 2359.499, "size": 1024, "lens_nm": 4115, "stage_xy_um": [-0.26, -4.08], "mean": 14862.4, "contrast": 0.0191}
  {"defocus_nm": 3115.512, "size": 1024, "lens_nm": 4865, "stage_xy_um": [-0.26, -4.08], "mean": 15061.8, "contrast": 0.0189}
  {"defocus_nm": 2629.499, "size": 1024, "lens_nm": 4385, "stage_xy_um": [-0.26, -4.08], "mean": 14935.2, "contrast": 0.019}
  {"defocus_nm": 4485.518, "size": 1024, "lens_nm": 6235, "stage_xy_um": [-0.26, -4.08], "mean": 15434.3, "contrast": 0.0187}
  {"defocus_nm": 3429.516, "size": 1024, "lens_nm": 5185, "stage_xy_um": [-0.26, -4.08], "mean": 15150.1, "contrast": 0.0189}
  {"defocus_nm": 1307.499, "size": 1024, "lens_nm": 3063, "stage_xy_um": [-0.26, -4.08], "mean": 14596.1, "contrast": 0.0192}
  {"defocus_nm": 2713.508, "size": 1024, "lens_nm": 4463, "stage_xy_um": [-0.26, -4.08], "mean": 14958.4, "contrast": 0.019}
  {"defocus_nm": 2107.527, "size": 1024, "lens_nm": 3863, "stage_xy_um": [-0.26, -4.08], "mean": 14798.5, "contrast": 0.0191}
  {"defocus_nm": 4669.524, "size": 1024, "lens_nm": 6419, "stage_xy_um": [-0.26, -4.08], "mean": 15479.4, "contrast": 0.0187}
  {"defocus_nm": 3263.514, "size": 1024, "lens_nm": 5019, "stage_xy_um": [-0.26, -4.08], "mean": 15097.9, "contrast": 0.0189}
  {"defocus_nm": 4019.502, "size": 1024, "lens_nm": 5769, "stage_xy_um": [-0.26, -4.08], "mean": 15302.0, "contrast": 0.0188}

--- seed 3 on MgO_cubes_on_lacey (FAIL): start {'defocus_nm': 2509.182513229134}
returned: {"verified": false, "start_lens_defocus_m": 4.2584932452207215e-06, "final_lens_defocus_m": 9.518493245220722e-06, "estimated_start_defocus_m": -5.2600000000000005e-06, "images": 21, "stage_moves": 0, "fits": [{"stage": "wide", "joint": {"z": 1364.0, "phi": 0.3999999999999999, "r2": 0.3987373405216401, "margin": 1.0339014011283598, "edge": false}}, {"stage": "bracket", "joint": {"z": 1980.0, "phi": -0.225, "r2": 0.215241415217013, "margin": 1.037201377483101, "edge": false}, "independent": {"z": 760.0, "phi": -0.6, "r2": 0.4209467473190335, "margin": 1.031942530761319, "edge": false}}, {"stage": "bracket", "joint": {"z": 2808.0, "phi": -0.30000000000000004, "r2": 0.1218495649395247, "margin"
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 2509.18, "size": 1024, "lens_nm": 4258, "stage_xy_um": [-1.66, -1.05], "mean": 14891.6, "contrast": 0.019}
  {"defocus_nm": 1603.184, "size": 1024, "lens_nm": 3358, "stage_xy_um": [-1.66, -1.05], "mean": 14656.6, "contrast": 0.0192}
  {"defocus_nm": 3809.216, "size": 1024, "lens_nm": 5558, "stage_xy_um": [-1.66, -1.05], "mean": 15231.1, "contrast": 0.0188}
  {"defocus_nm": 3067.205, "size": 1024, "lens_nm": 4822, "stage_xy_um": [-1.66, -1.05], "mean": 15030.8, "contrast": 0.0189}
  {"defocus_nm": 4473.2, "size": 1024, "lens_nm": 6222, "stage_xy_um": [-1.66, -1.05], "mean": 15405.8, "contrast": 0.0187}
  {"defocus_nm": 3867.188, "size": 1024, "lens_nm": 5622, "stage_xy_um": [-1.66, -1.05], "mean": 15238.7, "contrast": 0.0188}
  {"defocus_nm": 5389.151, "size": 1024, "lens_nm": 7138, "stage_xy_um": [-1.66, -1.05], "mean": 15655.5, "contrast": 0.0186}
  {"defocus_nm": 3983.144, "size": 1024, "lens_nm": 5738, "stage_xy_um": [-1.66, -1.05], "mean": 15269.1, "contrast": 0.0188}
  {"defocus_nm": 4739.161, "size": 1024, "lens_nm": 6488, "stage_xy_um": [-1.66, -1.05], "mean": 15475.4, "contrast": 0.0187}
  {"defocus_nm": 4211.176, "size": 1024, "lens_nm": 5966, "stage_xy_um": [-1.66, -1.05], "mean": 15330.9, "contrast": 0.0187}
  {"defocus_nm": 6067.174, "size": 1024, "lens_nm": 7816, "stage_xy_um": [-1.66, -1.05], "mean": 15845.5, "contrast": 0.0184}
  {"defocus_nm": 5011.166, "size": 1024, "lens_nm": 6766, "stage_xy_um": [-1.66, -1.05], "mean": 15546.3, "contrast": 0.0186}
  {"defocus_nm": 5309.164, "size": 1024, "lens_nm": 7058, "stage_xy_um": [-1.66, -1.05], "mean": 15629.4, "contrast": 0.0186}
  {"defocus_nm": 6709.159, "size": 1024, "lens_nm": 8458, "stage_xy_um": [-1.66, -1.05], "mean": 16028.3, "contrast": 0.0183}
  {"defocus_nm": 6103.183, "size": 1024, "lens_nm": 7858, "stage_xy_um": [-1.66, -1.05], "mean": 15850.7, "contrast": 0.0184}
  {"defocus_nm": 6951.196, "size": 1024, "lens_nm": 8700, "stage_xy_um": [-1.66, -1.05], "mean": 16094.7, "contrast": 0.0183}
  {"defocus_nm": 5545.194, "size": 1024, "lens_nm": 7300, "stage_xy_um": [-1.66, -1.05], "mean": 15689.1, "contrast": 0.0185}
  {"defocus_nm": 6301.209, "size": 1024, "lens_nm": 8050, "stage_xy_um": [-1.66, -1.05], "mean": 15906.4, "contrast": 0.0184}
  {"defocus_nm": 5851.198, "size": 1024, "lens_nm": 7606, "stage_xy_um": [-1.66, -1.05], "mean": 15777.8, "contrast": 0.0185}
  {"defocus_nm": 7707.2, "size": 1024, "lens_nm": 9456, "stage_xy_um": [-1.66, -1.05], "mean": 16321.4, "contrast": 0.0182}
  {"defocus_nm": 6651.175, "size": 1024, "lens_nm": 8406, "stage_xy_um": [-1.66, -1.05], "mean": 16012.7, "contrast": 0.0183}

--- seed 1 on MgO_cubes_on_lacey (pass): start {'defocus_nm': 860.3984741146722}
returned: {"verified": true, "start_lens_defocus_m": 1.018482787803016e-07, "final_lens_defocus_m": -7.681517212196984e-07, "estimated_start_defocus_m": 8.7e-07, "images": 6, "stage_moves": 0, "fits": [{"stage": "wide", "joint": {"z": -866.0, "phi": 0.049999999999999975, "r2": 0.9910325404545909, "margin": 51.40121804959236, "edge": false}}, {"stage": "bracket", "joint": {"z": -870.0, "phi": -2.7755575615628914e-17, "r2": 0.9888948804513991, "margin": 50.144041383958765, "edge": false}, "independent": {"z": -870.0, "phi": 0.0, "r2": 0.9921321748276796, "margin": 53.98638549155812, "edge": false}}], "elapsed_s": 11.483062982559204}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 860.393, "size": 1024, "lens_nm": 102, "stage_xy_um": [0.05, 1.79], "mean": 14470.5, "contrast": 0.0907}
  {"defocus_nm": -39.635, "size": 1024, "lens_nm": -798, "stage_xy_um": [0.05, 1.79], "mean": 14245.6, "contrast": 0.0291}
  {"defocus_nm": 2166.381, "size": 1024, "lens_nm": 1402, "stage_xy_um": [0.05, 1.79], "mean": 14815.6, "contrast": 0.1243}
  {"defocus_nm": -805.623, "size": 1024, "lens_nm": -1564, "stage_xy_um": [0.05, 1.79], "mean": 14065.2, "contrast": 0.0928}
  {"defocus_nm": 600.36, "size": 1024, "lens_nm": -164, "stage_xy_um": [0.05, 1.79], "mean": 14404.0, "contrast": 0.0843}
  {"defocus_nm": -5.631, "size": 1024, "lens_nm": -764, "stage_xy_um": [0.05, 1.79], "mean": 14252.1, "contrast": 0.0218}

Find the cause of the failures in the evidence, then write the repaired complete file.