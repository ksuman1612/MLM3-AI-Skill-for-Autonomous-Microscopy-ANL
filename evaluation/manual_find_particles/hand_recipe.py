"""The hand-found recipe as a plain skill file: reference to test the scoring, NOT made by the factory."""
import numpy as np
from scipy import ndimage as nd
from autoscript_tem_microscope_client.enumerations import CameraType

SKILL = {"name": "find_particles", "description": "hand recipe", "parameters": {}, "instrument": "TEM"}


def run(microscope, size_nm, aspect):
    m, t = microscope, np.deg2rad(276.5)
    o, f = m.optics, m.optics.focusing.tem
    p0, i0, d0, g0 = m.specimen.stage.position, o.intensity, f.defocus, o.magnification.value
    try:
        o.magnification.value = min(o.magnification.available_values, key=lambda v: abs(v.nominal - 8300))
        o.intensity, f.defocus = 0.70, d0 - 16e-6
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 2048, 1.0)
    finally:
        o.intensity, f.defocus, o.magnification.value = i0, d0, g0
    px, a = r.metadata.binary_result.pixel_size.x * 1e9, np.asarray(r.data, float)
    a = nd.gaussian_filter(a / nd.uniform_filter(a, 301), 0.5)
    a -= np.median(a)
    dark = nd.binary_closing(np.pad(a < -5 * 1.4826 * np.median(abs(a)), 6), iterations=1)[6:-6, 6:-6]
    lab, _ = nd.label(nd.binary_fill_holes(dark))
    out = []
    for k, sl in enumerate(nd.find_objects(lab), 1):
        i, j = np.nonzero(lab[sl] == k)
        if len(i) < 8:
            continue
        w, l = np.sqrt(12 * np.linalg.eigvalsh(np.cov(np.vstack([j, i])) + np.eye(2) / 12)) * px
        ratio = l / w
        e = (1.5 * w * w * l) ** (1 / 3) if ratio > 1.7 else 1.2407 * max(np.sqrt(len(i)) * px - 5, 1)
        if not size_nm[0] <= e <= size_nm[1] or not (ratio < 1.5 if aspect[0] < 2 else ratio >= 2.6):
            continue
        u = (j.mean() + sl[1].start - (len(a) - 1) / 2) * px
        v = -(i.mean() + sl[0].start - (len(a) - 1) / 2) * px
        x, y = u * np.cos(t) + v * np.sin(t), -u * np.sin(t) + v * np.cos(t)
        if max(abs(x), abs(y)) < 3000:
            out.append([float(p0.x * 1e9 + x), float(p0.y * 1e9 + y)])
    return {"positions_nm": out, "verified": False}
