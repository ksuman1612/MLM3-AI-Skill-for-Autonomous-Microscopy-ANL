# Hand-made in a human-and-Claude chat session, NOT factory output. Kept for comparison only; the factory never sees it.
# Tested with ground truth on seeds 31-40, 101-112 and 201-210 (see tasks/eucentric_height.yaml for the seeds this rules out).
# v7 = v6 + a lens defocus kick during measurement (contrast near focus) + a mandatory check measurement after a correction.
"""Eucentric height from the image shift under stage tilt, in three frames (v7).

v7: near the eucentric height the specimen is also in focus and shows almost no contrast, so a reading there is weak.
The objective is defocused by KICK while measuring (a lens change does not move the picture under stage tilt) and put
back at the end. Every correction is followed by a check measurement; "verified" is True only when that check is clean
and small.

A specimen that is dz above the eucentric point moves sideways by dz*sin(alpha) when the stage is tilted by alpha.
Frames at -alpha and +alpha shift by dz*(sin(a2) - sin(a1)); the pixel size turns that shift into dz.
* Magnitude: from the pixel size and the tilt actually read back (backlash makes a commanded tilt unreliable).
* Sign: a third frame after a small +Y stage step (at the same tilt): a tilt and a +Y step shift the picture along
  the same line, so the sign of their dot product is the sign of dz.
* Dose: the specimen does not degrade, so the current is maximal (spot size 1, condenser just spread enough to light
  the whole field evenly) and the exposure is set to about half the camera's full well. That removes the noise, so
  one low magnification and a tiny tilt cover errors from <1 um to about +-150 um in a single measurement; if
  that fails the magnification is lowered (wider field), and only then raised for a near-focus reading.
* Speed: no probe frames (the first exposure is a good guess and is rescaled only if the frame is too dark or too
  bright), relative moves, and the magnification list is fetched once per connection. Every call to a remote twin has a
  fixed cost, so calls are what is counted.
* Range: the largest dz a mode can read is worked out from the pixel size and the tilt actually made (a shift near
  half the frame wraps round and gives a confident wrong answer). A signal beyond it is read again at a lower
  magnification, then the residual is measured at 20 kx; a large reading is always measured again after the move.
"""
import math

import numpy as np
from scipy import ndimage
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Set the stage Z to the eucentric height from the image shift under +/- stage tilt, "
                        "at maximum beam current and with the exposure scaled to the camera's full well.",
         "parameters": {}}

N = 512                                  # frame size (px); the Ceta is 4096 native px, so binning = 4096 / N
FULL_WELL = 8000.0 * (4096 // N) ** 2    # counts at which a Ceta pixel clips (8000 per native pixel)
TARGET = 0.45 * FULL_WELL                # median counts aimed at: high signal, no clipping
WRAP = 0.45                              # largest tilt-pair shift, as a fraction of the frame (beyond it a shift wraps round)
Q_STRONG = 15.0                          # a correlation peak this sharp is a real shift, not noise
Q_MIN = 9.0                              # correlation peak over its noise floor (pure noise gives ~6)
KICK = 5e-6                              # m of objective defocus while measuring: contrast even at the eucentric height
SETTLED = 1.0                            # um: a clean check reading below this ends the run as verified
PRELOAD_DEG = 0.3                        # overshoot before the tilt pair, larger than any backlash seen (0.25 deg doubled)
TINY = 0.25                             # um: a clean reading below this is settled whatever its (unreliable) sign
INTENSITIES = (0.7, 0.8, 0.9, 1.0, 0.2, 0.0)   # condenser settings that spread the beam over the field, brightest first
# (magnification, tilt +-deg, largest |dz| um the shift can show without wrapping round the frame, first exposure s)
MODES = ((20000, 0.25, 100.0, 6.0),
         (5000, 0.25, 600.0, 1.0),         # no clean reading, or a dz too large for 20 kx: lower the magnification (the
         (100000, 1.0, 14.0, 10.0))       # lowest non-LM one the twin has): a wider field reads a larger dz, and defocus blur
                                          # covers fewer pixels. Only a weak signal then goes UP, for a near-focus reading


def _grab(m, expo):
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, N, float(expo))
    return np.asarray(r.data, float), float(r.metadata.binary_result.pixel_size.x) * 1e9   # image, pixel (nm)


def _shift(a, b):
    """(dx, dy) in px of the content of a -> b (x right, y down) and a quality score (peak over the noise)."""
    def prep(x):
        x = x - ndimage.gaussian_filter(x, 12)                 # drop illumination gradients and the beam edge
        return x * np.outer(np.hanning(x.shape[0]), np.hanning(x.shape[1]))
    A, B = np.fft.fft2(prep(a)), np.fft.fft2(prep(b))
    R = B * np.conj(A)
    r = np.fft.ifft2(R / (np.abs(R) + 1e-9)).real
    n = r.shape[0]
    j, i = np.unravel_index(int(np.argmax(r)), r.shape)

    def sub(vm, v0, vp):
        d = vm - 2 * v0 + vp
        return 0.0 if d == 0 else 0.5 * (vm - vp) / d
    di = i + sub(r[j, (i - 1) % n], r[j, i], r[j, (i + 1) % n])
    dj = j + sub(r[(j - 1) % n, i], r[j, i], r[(j + 1) % n, i])
    di = di - n if di > n / 2 else di
    dj = dj - n if dj > n / 2 else dj
    return np.array([di, dj]), float((r.max() - np.median(r)) / (r.std() + 1e-12))


def _first_frame(m, expo):
    """First tilt frame. The condenser is set to the spread side before any exposure (the twin starts at crossover: a
    bright spot); the exposure is rescaled to TARGET if the frame is too dark or near the full well; the beam must
    light the field evenly, otherwise the next condenser setting is tried."""
    for inten in INTENSITIES:
        m.optics.intensity = inten
        for _ in range(2):
            im, px = _grab(m, expo)
            med = float(np.median(im))
            if np.percentile(im, 99.9) > 0.8 * FULL_WELL or med < 0.05 * FULL_WELL:
                new = float(np.clip(expo * TARGET / max(med, 1.0), 0.002, 10.0))
                if abs(new - expo) < 0.05 * expo:
                    break
                expo = new
                continue
            break
        if np.percentile(im, 2) > 0.6 * med and im.std() < 0.3 * med:
            break
    return im, px, expo


def _measure(m, alpha_deg, expo):
    """One estimate of the Z error (um; + means the stage is above the eucentric point), the cosine between the tilt
    shift and the +Y-step shift, the quality of the tilt pair and of the sign pair, the field of view (m) and the
    largest |dz| (um) whose tilt shift still fits in the frame at this pixel size. The tilt pair is -alpha/+alpha:
    symmetric about zero, so an even-order term in the tilt geometry cancels (a one-sided pair measured worse with a
    sloppy goniometer). Leaves the stage tilted at +alpha, shifted by the sign step."""
    st = m.specimen.stage
    a = math.radians(alpha_deg)
    # backlash is lost only when the tilt reverses: overshoot below -alpha and come back up, so the reversal happens before
    # the first frame and the -alpha -> +alpha step keeps one direction (the pair then gets the full tilt)
    st.absolute_move(StagePosition(a=-a - math.radians(PRELOAD_DEG)))
    st.absolute_move(StagePosition(a=-a)); a1 = float(st.position.a)
    j1, px, expo = _first_frame(m, expo)
    st.absolute_move(StagePosition(a=+a)); a2 = float(st.position.a)
    j2, _ = _grab(m, expo)
    st.relative_move(StagePosition(y=0.25 * N * px * 1e-9))               # sign reference: a +Y stage step
    j3, _ = _grab(m, expo)
    s_t, q_t = _shift(j1, j2)
    s_cal, q_cal = _shift(j2, j3)
    ds = math.sin(a2) - math.sin(a1)
    if abs(ds) < 1e-5:                                                    # backlash swallowed the whole tilt: no measurement
        return 0.0, 0.0, 0.0, 0.0, N * px * 1e-9, 1.0
    cos = float(np.dot(s_t, s_cal) / (np.linalg.norm(s_t) * np.linalg.norm(s_cal) + 1e-12))
    zE = math.copysign(1.0, cos) * float(np.hypot(*s_t)) * px / (1000.0 * ds)
    zwrap = WRAP * N * px / (1000.0 * abs(ds))
    return zE, cos, q_t, q_cal, N * px * 1e-9, zwrap


_VALS = {}                               # connection id -> available non-LM magnifications (one remote call, once)


def _mag_values(m, fresh=False):
    if fresh or id(m) not in _VALS:
        vals = list(m.optics.magnification.available_values)
        _VALS[id(m)] = [v for v in vals if v.objective_lens_mode != "LM"] or vals
    return _VALS[id(m)]


def _set_mag(m, nominal):
    for fresh in (False, True):                          # a cached value the twin refuses: fetch the list again
        try:
            vals = _mag_values(m, fresh)
            m.optics.magnification.value = min(vals, key=lambda v: abs(math.log(v.nominal / nominal)))
            return
        except Exception:
            if fresh:
                raise


def _estimate(m, log, fov, residual=False):
    """One Z-error estimate (um) from the first site and mode that give a clean reading, else None. The second value
    says the reading is coarse (lowered magnification), so a residual measurement must follow. With
    residual=True (the stage is already close) a weak signal means 'nothing left' and no higher magnification is tried."""
    st = m.specimen.stage
    for site in range(1 if residual else 3):
        if site:                                               # no usable texture here: look elsewhere
            dx, dy = ((1, 0), (0, 1))[site - 1]
            st.relative_move(StagePosition(x=dx * 0.9 * fov[0], y=dy * 0.9 * fov[0]))
        # the lowered magnification is for a dz that is too large for 20 kx; moving to other sites hunts for texture,
        # which it does not help, so it is tried at the first site only (this also bounds the time when there is no signal)
        for k, (mag, alpha, zmax, expo) in [km for km in enumerate(MODES) if km[0] != 1 or site == 0]:
            _set_mag(m, mag)
            zE, cos, q_t, q_cal, f, zwrap = _measure(m, alpha, expo)
            ok = q_t > Q_MIN and q_cal > Q_MIN and abs(cos) > 0.7
            fov[0] = fov[0] or f
            log.append((mag, round(zE, 3), ok, round(min(q_t, q_cal), 1), round(zwrap)))
            if not ok and q_t > Q_MIN and q_cal > Q_MIN and abs(zE) < TINY:  # a sub-pixel tilt shift has no reliable direction, so
                return 0.0, False                              # its cosine means nothing: settled, not wrapped
            wrapped = q_t > Q_STRONG and q_cal > Q_STRONG and abs(cos) <= 0.7    # sharp peaks that disagree: wrapped
            if wrapped or (ok and abs(zE) > min(zmax, zwrap)):  # a real signal this mode cannot read: its shift would wrap
                if k >= 1:                                     # round the frame, so only a LOWER magnification can help
                    return None, True                          # (a higher one would wrap even more): out of reach
                st.relative_move(StagePosition(y=-0.25 * f))
                continue
            if ok:
                return zE, k == 1                              # a reading from the lowered magnification is coarse
            if residual:
                return 0.0, None                               # no clean check reading: nothing to correct, not verified
            st.relative_move(StagePosition(y=-0.25 * f))        # undo the sign step before the next mode looks here
    return None, False


def run(m):
    st = m.specimen.stage
    try:
        m.optics.spot_size_index = 1                           # largest beam current (spot size 1 on a Titan)
    except Exception:
        pass
    lens = m.optics.focusing.tem
    df0 = float(lens.defocus)
    try:                                                       # kick toward zero so the lens stays inside its range
        lens.defocus = df0 - KICK if df0 > 0 else df0 + KICK
    except Exception:
        df0 = None
    log, fov, total, found, verified = [], [None], 0.0, False, False
    for rnd in range(3):
        zE, coarse = _estimate(m, log, fov, residual=bool(rnd))
        if zE is None:
            break
        found = True
        total += zE
        st.relative_move(StagePosition(z=-zE * 1e-6))
        # every correction is checked: a shift beyond half the frame wraps and reads as a smaller one, tilt-readback
        # error grows with dz, and only a clean small check reading shows the height is right
        if rnd and coarse is False and abs(zE) < SETTLED:
            verified = True
            break
    if df0 is not None:
        lens.defocus = df0
    st.absolute_move(StagePosition(a=0.0))                     # leave the stage untilted
    return {"z_corrected_um": total, "ok": found, "verified": verified, "log": log}
