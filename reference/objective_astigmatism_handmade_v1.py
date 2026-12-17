"""Hand-made objective stigmation, for comparison with the factory's skill (not delivered as a skill).

Principle: on amorphous carbon, a defocused high-magnification image has Thon rings in its power spectrum. Two-fold
astigmatism makes them elliptical: the defocus read along direction theta is df(theta) = df0 + a cos 2theta + b sin 2theta.
(a, b) is the astigmatism vector. The stigmator response (a 2 x 2 matrix, which differs between instruments and
magnifications) is measured at run time with two small probe steps, then the stigmator is set by Newton steps until the
measured astigmatism is below a few nm. Focus and magnification are restored at the end.
"""
import math
import time

import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point, StagePosition

SKILL = {"name": "objective_astigmatism", "task": "objective_astigmatism", "instrument": "TEM",
         "description": "Correct the objective two-fold astigmatism from the Thon rings of amorphous carbon.",
         "parameters": {}}

SECTORS = 24


def _wavelength_nm(volts):
    h, me, e, c = 6.62607015e-34, 9.1093837e-31, 1.602176634e-19, 2.99792458e8
    return h / math.sqrt(2 * me * e * volts * (1 + e * volts / (2 * me * c * c))) * 1e9


def _spectrum(frames):
    n = frames[0].shape[0]
    w = np.outer(np.hanning(n), np.hanning(n))
    P = np.zeros((n, n))
    for f in frames:
        P += np.abs(np.fft.fftshift(np.fft.fft2((f - f.mean()) * w))) ** 2
    return P


def _sector_defocus(P, px_nm, lam, cs_nm):
    """Defocus that best explains the Thon rings in each direction (sector) of the power spectrum."""
    n = P.shape[0]
    c = n // 2
    jj, ii = np.indices(P.shape)
    kx, ky = (ii - c) / (n * px_nm), (jj - c) / (n * px_nm)
    k, ang = np.hypot(kx, ky), np.mod(np.arctan2(ky, kx), np.pi)
    kmax = 0.5 / px_nm
    kb = np.linspace(0.25 * kmax, 0.95 * kmax, 90)
    band = (k >= kb[0]) & (k < kb[-1])
    rb = np.clip(np.searchsorted(kb, k[band]) - 1, 0, len(kb) - 2)
    sb = np.clip((ang[band] / np.pi * SECTORS).astype(int), 0, SECTORS - 1)
    prof, cnt = np.zeros((SECTORS, len(kb) - 1)), np.zeros((SECTORS, len(kb) - 1))
    np.add.at(prof, (sb, rb), np.log(P[band] + 1e-12))
    np.add.at(cnt, (sb, rb), 1)
    prof /= np.maximum(cnt, 1)
    kc = 0.5 * (kb[1:] + kb[:-1])
    pad = np.pad(prof, ((0, 0), (7, 7)), mode="edge")
    bg = np.stack([pad[:, i:i + prof.shape[1]] for i in range(15)]).mean(axis=0)   # smooth background, rings removed
    osc = prof - bg
    osc = (osc - osc.mean(1, keepdims=True)) / (osc.std(1, keepdims=True) + 1e-9)
    d = np.arange(-3000.0, 600.0, 2.0)
    chi = math.pi * lam * d[:, None] * kc[None, :] ** 2 + 0.5 * math.pi * cs_nm * lam ** 3 * kc[None, :] ** 4
    model = np.sin(chi) ** 2
    model = (model - model.mean(1, keepdims=True)) / (model.std(1, keepdims=True) + 1e-9)
    score = osc @ model.T / osc.shape[1]
    theta = (np.arange(SECTORS) + 0.5) * np.pi / SECTORS
    return theta, d[np.argmax(score, 1)], score.max(1)


def _fit(theta, d, q):
    """Robust fit of df(theta) = df0 + a cos 2theta + b sin 2theta; None if the rings are too weak."""
    good = q > max(0.2, 0.5 * float(np.median(q)))
    if good.sum() < 8:
        return None
    good &= np.abs(d - np.median(d[good])) < 800
    keep = good.copy()
    for _ in range(5):
        if keep.sum() < 8:
            return None
        X = np.column_stack([np.ones(keep.sum()), np.cos(2 * theta[keep]), np.sin(2 * theta[keep])])
        coef = np.linalg.lstsq(X, d[keep], rcond=None)[0]
        r = coef[0] + coef[1] * np.cos(2 * theta) + coef[2] * np.sin(2 * theta) - d
        lim = max(15.0, 3 * 1.4826 * float(np.median(np.abs(r[keep]))))
        new = good & (np.abs(r) < lim)
        if np.array_equal(new, keep):
            break
        keep = new
    if keep.sum() < 8:
        return None
    return float(coef[0]), np.array(coef[1:]), float(np.sqrt(np.mean(r[keep] ** 2))), float(q[keep].mean())


def run(microscope, frames=2, size=512, exposure_s=0.5, target_mag=410_000, underfocus_nm=800.0, cs_mm=1.3,
        probe_units=0.015, tolerance_nm=2.5, max_steps=5, **params) -> dict:
    m = microscope
    t0 = time.time()
    st = m.optics.stigmators
    lens = m.optics.focusing.tem
    mags = list(m.optics.magnification.available_values)
    mag0, df0 = m.optics.magnification.value, lens.defocus
    lam = _wavelength_nm(float(m.optics.acceleration_voltage.value))
    log = []

    def measure():
        imgs, px = [], None
        for _ in range(frames):
            r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure_s)
            imgs.append(np.asarray(r.data, float))
            px = r.metadata.binary_result.pixel_size.x * 1e9
        if np.mean([i.mean() for i in imgs]) < 50:
            return None
        return _fit(*_sector_defocus(_spectrum(imgs), px, lam, cs_mm * 1e6))

    out = {"verified": False}
    try:
        m.optics.magnification.value = min(mags, key=lambda v: abs(math.log(v.nominal / target_mag)))
        lens.defocus = df0 - underfocus_nm * 1e-9
        # 1. find carbon film with clear rings, and bring the mean defocus near the chosen underfocus
        fit, p0 = None, m.specimen.stage.position
        for i, (dx, dy) in enumerate([(0, 0), (1.5, 0), (0, 1.5), (-1.5, 0), (0, -1.5), (3, 3), (-3, -3)]):
            if i:
                m.specimen.stage.absolute_move(StagePosition(x=p0.x + dx * 1e-6, y=p0.y + dy * 1e-6))
            fit = measure()
            if fit is not None and fit[2] < 60:
                if abs(fit[0] + underfocus_nm) > 300:            # the lens reading is not the true defocus: correct it once
                    lens.defocus = lens.defocus - (fit[0] + underfocus_nm) * 1e-9
                    fit = measure()
                if fit is not None and fit[2] < 60:
                    break
            fit = None
        if fit is None:
            out["reason"] = "no Thon rings found (no amorphous film in view)"
            return out
        s0 = st.objective_stigmator
        s0 = np.array([s0.x, s0.y])
        v0 = fit[1]
        log.append({"stig": s0.round(5).tolist(), "astig_nm": round(float(np.hypot(*v0)), 1)})
        # 2. stigmator response, from two probe steps
        J = np.zeros((2, 2))
        for j in range(2):
            s = s0.copy()
            s[j] += probe_units
            st.objective_stigmator = Point(float(s[0]), float(s[1]))
            fj = measure()
            if fj is None:
                st.objective_stigmator = Point(float(s0[0]), float(s0[1]))
                out["reason"] = "rings lost during the stigmator calibration"
                return out
            J[:, j] = (fj[1] - v0) / probe_units
        if abs(np.linalg.det(J)) < 1e-6 * np.abs(J).max() ** 2:
            st.objective_stigmator = Point(float(s0[0]), float(s0[1]))
            out["reason"] = "stigmator response is singular"
            return out
        # 3. Newton steps; keep the best setting seen
        best, s, v = (float(np.hypot(*v0)), s0.copy()), s0.copy(), v0
        for _ in range(max_steps):
            s = s - np.linalg.solve(J, v)
            st.objective_stigmator = Point(float(s[0]), float(s[1]))
            f = measure()
            if f is None:
                break
            v = f[1]
            a = float(np.hypot(*v))
            log.append({"stig": s.round(5).tolist(), "astig_nm": round(a, 1), "rms_nm": round(f[2], 1)})
            if a < best[0]:
                best = (a, s.copy())
            if a < tolerance_nm:
                break
        st.objective_stigmator = Point(float(best[1][0]), float(best[1][1]))
        out.update(verified=best[0] < 2 * tolerance_nm, astigmatism_nm=round(best[0], 1),
                   start_astigmatism_nm=round(float(np.hypot(*v0)), 1), stigmator=best[1].round(5).tolist())
        return out
    finally:
        lens.defocus = df0
        m.optics.magnification.value = mag0
        out.update(seconds=round(time.time() - t0, 1), steps=log)
