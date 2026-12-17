import math
import time
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import label, regionprops
from skimage.morphology import disk
from skimage.segmentation import watershed
from skimage.feature import peak_local_max
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

SKILL = {
    "name": "find_particles",
    "task": "find_particles",
    "instrument": "TEM",
    "description": "Finds the true stage position from a corner of the copper grid window and follows the "
                   "particles back to the start (the stage does not travel what it is told), then takes one in-focus check image and one underfocused overview, selects particles by "
                   "equivalent diameter and aspect ratio; runs a through-focus series only if the "
                   "focus check fails, and then removes the drift it caused.",
    "parameters": {"size_nm": "[min, max]", "aspect": "[min, max]"},
}

MAG = 8300.0
C2 = 0.70
UNDERFOCUS_UM = 16.0
# Image to specimen calibration at 8300x.
ANGLE_DEG = 276.28
SCALE = 0.9987
VIEW_OFFSET_NM = (-8.5, -6.0)   # view centre at 8300x minus start position
HALF_BOX_NM = 3000.0

# --- True position from the copper grid ---------------------------------------------------------
# A stage move covers only about 84 % of the command and the reading does not show it, so the reading
# cannot be trusted. The opening of the 200-mesh grid (90 um wide, rounded corners, centred on the
# specimen origin) is the only fixed mark on the specimen.
GRID_HALF = 45000.0     # nm, half width of the grid opening
GRID_RADIUS = 6000.0    # nm, radius of its corners
TRAVEL = 0.84           # part of a commanded move that the stage really covers
CORNER = 42200.0        # nm, view centre (x and y) that shows the corner well
SCALE_T = 0.9999        # image scale in the tracking pictures (with the distortion term removed)
K3 = -0.002             # third-order distortion of the image at 8300x
# The twin draws copper on coarse nodes and interpolates between them (measured at 8300x):
NODE_VIEW = 1047.12     # nm, node distance of the picture, counted from the view centre
NODE_MAP = 1042.47      # nm, node distance of the live map drawing, counted from its own centre
PIC = 512               # pixels of the tracking pictures
GOOD_FIT = 0.036        # misfit below which the corner model explains the whole picture
STEP_UM = 6.0
# Start contrast / contrast at 16 um underfocus. In focus the start image still
# holds absorption contrast and noise (ratio about 0.3); an error of 2.5 um
# more than doubles its contrast.
FOCUS_RATIO_MAX = 0.6
FOCUS_KEEP_UM = 3.0     # a smaller focus error does not need a new image
NECK = 0.75             # a neck must be narrower than this part of the smaller body


LIGHT = [1.0]         # exposure factor, set from the brightness of the first picture


def grab(m, size, exposure):
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, min(exposure * LIGHT[0], 10.0))
    px = float(r.metadata.binary_result.pixel_size.x) * 1e9
    return np.asarray(r.data, dtype=np.float32), px


G = np.arange(-3200, 3201, 100.0)
GX, GY = np.meshgrid(G, G)
KV = np.arange(-6, 7)


def rot(x, y, back=False):
    """Specimen axes -> image axes (u right, v up), or back."""
    t = math.radians(ANGLE_DEG)
    c, s = math.cos(t), math.sin(t)
    return (x * c + y * s, -x * s + y * c) if back else (x * c - y * s, x * s + y * c)


def inside(x, y, soft=4.0):
    """1 in the open grid window, 0 on copper, with a transition soft nm wide."""
    dx = np.abs(x) - GRID_HALF + GRID_RADIUS
    dy = np.abs(y) - GRID_HALF + GRID_RADIUS
    sd = (np.hypot(np.maximum(dx, 0), np.maximum(dy, 0))
          + np.minimum(np.maximum(dx, dy), 0) - GRID_RADIUS)
    return np.clip(0.5 - sd / soft, 0, 1)


def to_specimen_axes(im, px):
    """Picture resampled along the specimen axes every 100 nm, open area = 1."""
    n = im.shape[0]
    b = n // 256
    small = ndi.median_filter(im.reshape(256, b, 256, b).mean((1, 3)), 5)
    u, v = rot(GX, GY)
    c, r = u / px / SCALE_T, -v / px / SCALE_T
    f = 1 - K3 * (c * c + r * r) / (n / 2) ** 2
    q = ndi.map_coordinates(small, [((r * f + (n - 1) / 2) - (b - 1) / 2) / b,
                                    ((c * f + (n - 1) / 2) - (b - 1) / 2) / b], order=1, cval=np.nan)
    return q / np.nanmedian(q[q > 0.85 * np.nanpercentile(q, 95)])


def square(c, half, step):
    a = np.arange(-half, half + 0.1, step)
    return np.stack(np.meshgrid(c[0] + a, c[1] + a), -1).reshape(-1, 2)


def in_parts(fn, x, n=400):
    return np.concatenate([fn(x[i:i + n]) for i in range(0, len(x), n)])


HAT = np.clip(1 - np.abs(G[:, None] / NODE_VIEW - KV[None]), 0, 1)


def node_values(p, spacing=NODE_VIEW, soft=4.65):
    return inside(p[:, 0, None, None] + KV[None, None] * spacing,
                  p[:, 1, None, None] + KV[None, :, None] * spacing, soft)


def corner_misfit(q, p, off):
    """Misfit of the picture q for view centres p (n, 2). The copper is drawn twice: on nodes counted from
    the view centre, and on nodes counted from the centre of the live map, which is off nm away from it."""
    ok = np.isfinite(q)
    bits = np.concatenate([node_values(p).reshape(len(p), -1),
                           node_values(p + off, NODE_MAP, 12.4).reshape(len(p), -1)], 1)
    code = np.round(bits * 5).astype(np.uint8)       # partly covered nodes in steps of 0.2
    code = code[:, code.min(0) != code.max(0)]       # only nodes that differ between the candidates
    _, first, idx = np.unique(code, axis=0, return_index=True, return_inverse=True)
    hx, hy = (np.clip(1 - np.abs((G[:, None] - o) / NODE_MAP - KV[None]), 0, 1) for o in off)
    k = len(KV)
    bits = bits[first]

    def cost(b):
        model = (HAT @ b[:, :k * k].reshape(-1, k, k) @ HAT.T) * (hy @ b[:, k * k:].reshape(-1, k, k) @ hx.T)
        return np.minimum(((model - q)[:, ok] / 0.02) ** 2, 9).mean(1)
    return in_parts(cost, bits)[idx.ravel()]


def rough_place(q):
    """View centre to about 0.2 um from a smooth picture of the corner."""
    ok = np.isfinite(q)

    def cost(p):
        x = np.abs(p[:, 0, None, None] + GX[None]) - GRID_HALF + GRID_RADIUS
        y = np.abs(p[:, 1, None, None] + GY[None]) - GRID_HALF + GRID_RADIUS
        sd = np.hypot(np.maximum(x, 0), np.maximum(y, 0)) + np.minimum(np.maximum(x, y), 0) - GRID_RADIUS
        return np.abs(np.clip(0.35 - sd / 1300.0, 0, 1) - q)[:, ok].mean(1)
    c = square((41500, 41500), 4600, 200.0)
    best = c[in_parts(cost, c).argmin()]
    c = square(best, 150, 30.0)
    return c[in_parts(cost, c).argmin()]


def particles_only(im):
    """Picture without distortion, background and copper, for following the particles."""
    n = im.shape[0]
    a = np.arange(n) - (n - 1) / 2
    u, v = np.meshgrid(a, a)
    f = 1 - K3 * (u * u + v * v) / (n / 2) ** 2
    b = ndi.map_coordinates(im, [v * f + (n - 1) / 2, u * f + (n - 1) / 2], order=1, mode="nearest")
    w = 12 * n / 1024
    g = ndi.gaussian_filter(b, w)
    k = ndi.binary_erosion(g > 0.35 * np.percentile(g, 95), iterations=int(round(w)), border_value=1)
    d = np.where(k, np.clip(b / np.maximum(g, 1) - 1, -0.3, 0.3), 0)
    return d - d[k].mean() * k if k.any() else d


def travel(a, b, px, guess, reach):
    """True view travel (nm, specimen axes) between two prepared pictures, near guess, and the match quality."""
    n = a.shape[0]
    gu, gv = rot(*guess)
    s = (2 * n, 2 * n)
    c = np.fft.irfft2(np.fft.rfft2(a, s) * np.fft.rfft2(b, s).conj(), s)
    one = np.fft.rfft2(np.ones((n, n)), s)
    area = np.maximum(np.fft.irfft2(one * one.conj(), s), 0.005 * n * n)
    c = np.fft.fftshift(c / np.sqrt(area))
    y, x = np.mgrid[-n:n, -n:n]
    near = (x - gu / px) ** 2 + (y + gv / px) ** 2 < (reach / px) ** 2
    i, j = np.unravel_index(np.where(near, c, -np.inf).argmax(), c.shape)
    i, j = min(max(i, 1), 2 * n - 2), min(max(j, 1), 2 * n - 2)

    def sub(l, m, r):
        den = l - 2 * m + r
        return 0.5 * (l - r) / den if den < 0 else 0.0
    col = j - n + sub(c[i, j - 1], c[i, j], c[i, j + 1])
    row = i - n + sub(c[i - 1, j], c[i, j], c[i + 1, j])
    return (np.array(rot(col * px * SCALE_T, -row * px * SCALE_T, back=True)),
            float(c[i, j] / max(np.std(c[near]), 1e-12)))


def move(m, d):
    """Move the view by about d (nm), in short steps. Every move has its own random error, so many short ones average
    out, and the stage reading stays closer to the truth for whatever runs next."""
    parts = max(1, int(math.ceil(np.abs(d).max() / 500.0)))
    for _ in range(parts):
        p = m.specimen.stage.position
        m.specimen.stage.absolute_move(StagePosition(x=p.x + d[0] / parts / TRAVEL * 1e-9,
                                                     y=p.y + d[1] / parts / TRAVEL * 1e-9))


def align_beam_tilt(m, base, info):
    """Rotation centre: with a tilted beam the picture moves when the focus changes (shift = focus change x tilt), so
    an underfocused picture shows everything at a wrong place. Measure that shift and tilt the beam back."""
    tem, defl = m.optics.focusing.tem, m.optics.deflectors

    def tilt():
        pics = []
        for under in (6.0, 12.0, 6.0):                    # there and back, so that drift cancels
            tem.defocus = base - under * 1e-6
            im, px = grab(m, 1024, 0.3)
            pics.append(particles_only(im))
        a, qa = travel(pics[0], pics[1], px, np.zeros(2), 250)
        b, qb = travel(pics[2], pics[1], px, np.zeros(2), 250)
        return (a + b) / 2 / 6.0, min(qa, qb)             # nm per um = mrad

    log = []
    now, match = tilt()
    log.append([round(float(v), 2) for v in now] + [round(match)])
    for _ in range(3):
        if match < 10 or np.hypot(*now) < 0.5:
            break
        old = defl.beam_tilt
        ox, oy = float(old.x), float(old.y)
        defl.beam_tilt = Point(x=ox + now[0] * 1e-3, y=oy + now[1] * 1e-3)
        new, match = tilt()
        log.append([round(float(v), 2) for v in new] + [round(match)])
        if match < 10 or np.hypot(*new) > np.hypot(*now):     # not better: undo
            defl.beam_tilt = Point(x=ox, y=oy)
            break
        now = new
    tem.defocus = base
    info["beam_tilt_mrad"] = log


def find_corner(m):
    """Bring the corner of the grid opening into view. Returns the picture."""
    for _ in range(34):
        im, px = grab(m, PIC, 0.3)
        if im.max() < 500 or (im < 0.5 * np.percentile(im, 99)).mean() > 0.85:
            move(m, (-3500, -3500))
            continue
        q = to_specimen_axes(im, px)
        edge = [(np.nanmedian(q[2:14], 0) < 0.5).any(), (np.nanmedian(q[:, 2:14], 1) < 0.5).any()]
        if all(edge):
            d = CORNER - rough_place(q)
            if np.abs(d).max() < 1100:
                return im, px, q
        else:
            d = np.array([0.0 if e else 3600.0 for e in edge])
        move(m, np.clip(d, -3600, 3600))
    return None


def new_map(m, used):
    """Tilt the holder by 0.01 degrees, so that the twin draws a new live map of the view. Without it, pieces of older
    maps stay mixed into the picture. Small tilts are lost after a change of direction (backlash), so the reading is
    checked. The tilt stays within 0.03 degrees, because larger tilts would move the edge of the thick copper."""
    stage = m.specimen.stage

    def tilt():
        return int(round(math.degrees(float(stage.position.a or 0.0)) * 100))
    now = tilt()
    way = 1 if len(used) < 2 or used[-1] >= used[-2] else -1
    if abs(now - used[0]) >= 3:                       # turn round before the tilt gets too large
        way = -1 if now > used[0] else 1
    goal = now + way if now + way != used[0] else now + 2 * way     # not the tilt of all the older maps
    for _ in range(12):
        stage.absolute_move(StagePosition(a=math.radians(goal / 100.0)))
        if tilt() not in (now, used[0]):
            break
    used.append(tilt())


def map_place(q, p, guess=None):
    """Where the live map is centred (nm from the view centre, up to whole nodes), for view centres p (n, 2).
    Returns the best misfit, map place and view centre."""
    best = None
    ok = np.isfinite(q)
    for c in p:
        view = HAT @ node_values(c[None])[0] @ HAT.T
        if guess is None and ((view - q)[ok] < -0.04).mean() > 0.01:    # a bright point cannot lie on copper
            continue
        e, spans = (np.zeros(2), ((500, 50.0), (45, 15.0), (12, 4.0))) if guess is None else (guess, ((24, 6.0), (4, 2.0)))
        for h, step in spans:
            ee = square(e, h, step)
            hx = np.clip(1 - np.abs((G[None, :, None] - ee[:, 0, None, None]) / NODE_MAP - KV), 0, 1)
            hy = np.clip(1 - np.abs((G[None, :, None] - ee[:, 1, None, None]) / NODE_MAP - KV), 0, 1)
            model = view * (hy @ node_values(c + ee, NODE_MAP, 12.4) @ hx.transpose(0, 2, 1))
            f = np.minimum(((model - q)[:, ok] / 0.02) ** 2, 9).mean(1)
            e = ee[f.argmin()]
        if best is None or f.min() < best[0]:
            best = (float(f.min()), e, c)
    return best


FULL_LEVEL = 84000.0  # median of a 512 px, 0.3 s picture on an aligned microscope at this C2 setting
SPREAD_NM = 10.0      # stop when the remaining positions lie within this
MIN_AGREE = 6         # corner pictures that must agree before the position is believed
GOOD_MATCH = 20.0     # right matches of two overlapping pictures score above about 55, wrong ones about 5


def candidates(q):
    """First picture: view centres that explain it, their misfits and the place of the live map."""
    x = square(rough_place(q), 560, 20.0)
    code = (node_values(x) > 0.5).reshape(len(x), -1)
    _, idx = np.unique(code, axis=0, return_inverse=True)
    idx = idx.ravel()
    found = map_place(q, np.array([x[idx == j].mean(0) for j in range(idx.max() + 1)]))
    if found is None:
        return None, None, None
    x = square(found[2], 500, 5.0)
    n = int(round(math.sqrt(len(x))))
    c = corner_misfit(q, x, found[1]).reshape(n, n)
    return x, ndi.minimum_filter(c, footprint=ndi.generate_binary_structure(2, 1)).ravel(), found[1]


def different(p):
    """A few view centres for each different drawing among the candidates p."""
    code = (node_values(p) > 0.5).reshape(len(p), -1)
    _, idx = np.unique(code, axis=0, return_inverse=True)
    idx = idx.ravel()
    out = []
    for j in range(idx.max() + 1):
        g = p[idx == j]
        out += [g.mean(0), g[0], g[-1]]
    return np.array(out[:90])


def next_goal(good, gone, centre, seed):
    """The small move (total travel, nm) that splits the remaining candidates best, also if the stage falls short."""
    rng = np.random.default_rng(seed)
    some = good[rng.permutation(len(good))[:100]]
    best = None
    for goal in centre + rng.uniform(-600, 600, (90, 2)):
        v = 0
        for z in (0.9, 1.0, 1.1):
            pat = node_values(some + gone + (goal - gone) * z) > 0.5
            cnt = np.unique(pat.reshape(len(some), -1), axis=0, return_counts=True)[1]
            v += int((cnt * cnt).sum())
        if best is None or v < best[0]:
            best = (v, goal)
    return best[1]


def locate(m, log):
    """True view centre (nm, specimen axes) at the grid corner, and the last picture taken there."""
    seen = find_corner(m)
    if seen is None:
        return None
    tilt = float(m.specimen.stage.position.a or 0.0)
    tilts = [int(round(math.degrees(tilt) * 100))]
    used, missed = 0, 0
    x = cost = good = None
    prev, gone = particles_only(seen[0]), np.zeros(2)     # gone: travel since the first corner picture
    place, d = None, np.zeros(2)                          # place: live map centre minus (view centre minus gone)
    try:
        new_map(m, tilts)
        for k in range(44):
            im, px = grab(m, PIC, 0.3)
            q, p = to_specimen_axes(im, px), particles_only(im)
            went, match = travel(prev, p, px, d, 1000 if d.any() else 300)
            gone, prev = gone + went, p
            d, fit = np.zeros(2), 9.0
            if x is None:
                y, c, e = candidates(q)
                if y is not None and c.min() < GOOD_FIT:
                    fit, x, cost, place = float(c.min()), y - gone, c, e + gone
            else:
                some = different(good + gone)
                found = None if place is None else map_place(q, some, place - gone)
                if found is None or found[0] > GOOD_FIT:      # a new map was drawn meanwhile
                    found = map_place(q, some)
                if found is not None:
                    act = cost < cost.min() + 0.1
                    add = np.full(len(x), 1.0)
                    for e in found[1] + square((0, 0), 4, 4.0):       # the map place is known to a few nm
                        for off in ((0, 0), (5, 0), (-5, 0), (0, 5), (0, -5)):   # and so is the travel
                            add[act] = np.minimum(add[act], corner_misfit(q, x[act] + gone + off, e))
                    fit = float(add.min())
                    if fit < GOOD_FIT:
                        cost, place = cost + add, found[1] + gone
            if fit < GOOD_FIT:
                used, missed = used + 1, 0
                good = x[cost < cost.min() + 0.015 * math.sqrt(used)]
            log.append([round(fit, 3), None if good is None else round(float(np.ptp(good, 0).max()), 1),
                        round(match)])
            if fit >= GOOD_FIT:
                missed += 1
                if missed >= 6 and x is not None:         # the pictures contradict the position so far: start again
                    x = cost = good = place = None
                    used = missed = 0
                    new_map(m, tilts)
                    continue
                if missed % 2 == 0:                       # still an old map: ask for a new one
                    place = None
                    new_map(m, tilts)
                if missed % 4 == 0:                       # stuck: try another spot
                    if good is not None:
                        d = next_goal(good, gone, np.zeros(2), k) - gone
                    else:
                        d = np.random.default_rng(k).uniform(-600, 600, 2) - gone
                    move(m, d)
                continue
            if used >= MIN_AGREE and np.ptp(good, 0).max() <= SPREAD_NM:
                break
            d = next_goal(good, gone, np.zeros(2), k) - gone
            move(m, d)
    finally:
        m.specimen.stage.absolute_move(StagePosition(a=tilt))
        log.append(tilts)
    if good is None or used < MIN_AGREE or np.ptp(good, 0).max() > 40:
        return None
    return good.mean(0) + gone, prev, px


def walk_back(m, pos, prev, goal, info):
    """Follow the particles in overlapping pictures until the view is at goal."""
    weakest = 1e9
    for _ in range(24):
        d = goal - pos
        far = np.abs(d).max()
        if far < 200:
            break
        d = d * min(1.0, 4500.0 / far)
        move(m, d)
        im, px = grab(m, PIC, 0.3)
        p = particles_only(im)
        step, match = travel(prev, p, px, d, 3000)
        if match < GOOD_MATCH:                            # too little overlap: come halfway back and look again
            move(m, -d / 2)
            im, px = grab(m, PIC, 0.3)
            p = particles_only(im)
            step, match = travel(prev, p, px, d / 2, 3500)
        weakest = min(weakest, match)
        pos, prev = pos + step, p
    info["weakest_match"] = round(weakest, 1)
    return pos, prev


def evenness(im):
    """Darkest / brightest block of a 8 x 8 grid of block medians."""
    n = im.shape[0] // 8
    b = np.array([[np.median(im[i * n:(i + 1) * n, j * n:(j + 1) * n])
                   for j in range(8)] for i in range(8)])
    return float(b.min() / max(b.max(), 1e-6)), float(b.mean())


def contrast(im):
    """Variance of fine detail relative to the local brightness."""
    bg = np.maximum(ndi.gaussian_filter(im, 15), 1e-3)
    f = im / bg
    g = ndi.gaussian_filter(f, 0.7) - ndi.gaussian_filter(f, 3.0)
    return float(np.var(np.clip(g, -0.2, 0.2)))


def rms_contrast(im):
    """Standard deviation of the image divided by its wide local mean."""
    bg = np.maximum(ndi.uniform_filter(im, 51), 1e-3)
    return float(np.std(im / bg))


def bin2(im):
    n = im.shape[0] // 2 * 2
    k = im.shape[1] // 2 * 2
    return im[:n, :k].reshape(n // 2, 2, k // 2, 2).mean(axis=(1, 3))


def drift_between(a, b, reach=40):
    """Shift (rows, cols) of the specimen from image a to image b, and a
    flag. Uses the size of the contrast, so its sign does not matter."""
    def prep(im):
        bg = np.maximum(ndi.uniform_filter(im, 101), 1e-3)
        e = np.clip(np.abs(im / bg - 1.0), 0, 0.3)
        e = ndi.gaussian_filter(e, 2.0)
        return np.fft.rfft2(e - e.mean())
    cc = np.fft.irfft2(np.conj(prep(a)) * prep(b), s=a.shape)
    cc = np.fft.fftshift(cc)
    r0, c0 = a.shape[0] // 2, a.shape[1] // 2
    win = cc[r0 - reach:r0 + reach + 1, c0 - reach:c0 + reach + 1]
    i, j = np.unravel_index(int(np.argmax(win)), win.shape)
    ok = (win[i, j] > 6.0 * float(np.std(cc))
          and 0 < i < 2 * reach and 0 < j < 2 * reach)
    if not ok:
        return (0.0, 0.0), False
    return (float(i - reach), float(j - reach)), True


def fit_focus(d, v):
    """Symmetric, saturating well: a + b s^2 / (1 + s^2 / w^2), s = d - c."""
    d = np.asarray(d, float)
    v = np.asarray(v, float)
    scale = max(float(v.max()), 1e-12)
    y = v / scale
    best = None
    for w in (3.0, 5.0, 8.0, 12.0, 20.0, 40.0):
        for c in np.arange(d.min(), d.max() + 0.01, 0.25):
            s2 = (d - c) ** 2
            q = s2 / (1.0 + s2 / w ** 2)
            q0 = q - q.mean()
            den = float((q0 ** 2).sum())
            if den <= 0:
                continue
            b = float((q0 * (y - y.mean())).sum()) / den
            if b <= 0:
                continue
            res = float(((y - y.mean() - b * q0) ** 2).sum())
            if best is None or res < best[0]:
                best = (res, float(c), w)
    if best is None:
        return None, 0.0
    tot = max(float(((y - y.mean()) ** 2).sum()), 1e-12)
    return best[1], 1.0 - best[0] / tot


def focus_series(m, base, first):
    """Full through-focus series; returns centre (um from base), ok, info."""
    scan = {0.0: contrast(first)}

    def measure(rel):
        rel = round(float(rel), 2)
        if rel not in scan:
            m.optics.focusing.tem.defocus = base + rel * 1e-6
            scan[rel] = contrast(grab(m, 1024, 0.5)[0])

    for k in (-3, -2, -1, 1, 2, 3):
        measure(k * STEP_UM)
    centre, r2 = None, 0.0
    for attempt in range(4):
        ds = sorted(scan)
        vs = [scan[d] for d in ds]
        centre, r2 = fit_focus(ds, vs)
        guess = centre if centre is not None else ds[int(np.argmin(vs))]
        low = guess < ds[0] + STEP_UM
        high = guess > ds[-1] - STEP_UM
        if attempt == 3 or not (low or high):
            break
        for k in (1, 2):
            measure(ds[0] - k * STEP_UM if low else ds[-1] + k * STEP_UM)
    if centre is not None:
        measure(centre - 3.0)
        measure(centre + 3.0)
        ds = sorted(scan)
        centre, r2 = fit_focus(ds, [scan[d] for d in ds])
    ds = sorted(scan)
    vs = np.array([scan[d] for d in ds])
    rise = float(vs.max() / max(vs.min(), 1e-12))
    ok = (centre is not None and r2 > 0.75 and rise > 1.15
          and ds[0] + 3 < centre < ds[-1] - 3)
    if centre is None:
        centre = float(ds[int(np.argmin(vs))])
    info = dict(focus_fit_r2=round(r2, 3), focus_rise=round(rise, 3),
                focus_scan=[[d, float("%.4g" % scan[d])] for d in ds])
    return centre, bool(ok), info


def shape_of(coords):
    """Centre, length and width (pixels) of a set of pixels."""
    c = coords.mean(axis=0)
    q = coords - c
    cov = q.T @ q / len(coords) + np.eye(2) / 12.0
    e, vec = np.linalg.eigh(cov)
    return c, math.sqrt(12 * e[1]), math.sqrt(12 * e[0]), vec[:, 1]


def solidity_of(mask):
    p = regionprops(mask.astype(np.uint8))
    return float(p[0].solidity) if p else 0.0


def merge_without_neck(lab, dist, n):
    """Join watershed parts unless a real neck lies between them. A needle of
    constant width has no neck, so its pieces are joined again."""
    peak = {i: float(dist[lab == i].max()) for i in range(1, n + 1)
            if np.any(lab == i)}
    saddle = {}
    h, w = lab.shape
    pairs = ((lab[:, :-1], lab[:, 1:], dist[:, :-1], dist[:, 1:]),
             (lab[:-1, :], lab[1:, :], dist[:-1, :], dist[1:, :]))
    for la, lb, da, db in pairs:
        sel = (la != lb) & (la > 0) & (lb > 0)
        for a, b, s in zip(la[sel], lb[sel], np.minimum(da[sel], db[sel])):
            key = (int(min(a, b)), int(max(a, b)))
            saddle[key] = max(saddle.get(key, 0.0), float(s))
    lab = lab.copy()
    while saddle:
        key = max(saddle, key=lambda k: saddle[k] / max(min(peak[k[0]], peak[k[1]]), 1e-6))
        a, b = key
        if saddle[key] / max(min(peak[a], peak[b]), 1e-6) <= NECK:
            break
        lab[lab == b] = a
        peak[a] = max(peak[a], peak[b])
        del peak[b]
        new = {}
        for (p, q), s in saddle.items():
            p = a if p == b else p
            q = a if q == b else q
            if p == q:
                continue
            k2 = (min(p, q), max(p, q))
            new[k2] = max(new.get(k2, 0.0), s)
        saddle = new
    return lab, sorted(peak)


def split_mask(mask):
    """Split touching particles at the real necks of the distance map."""
    dist = ndi.gaussian_filter(ndi.distance_transform_edt(mask), 0.7)
    md = max(2, int(round(0.6 * dist.max())))
    pk = peak_local_max(dist, min_distance=md, threshold_abs=0.4 * dist.max(),
                        labels=mask.astype(np.int32), exclude_border=False)
    if len(pk) < 2:
        return [np.argwhere(mask)]
    mk = np.zeros(mask.shape, np.int32)
    for i, (r, c) in enumerate(pk):
        mk[r, c] = i + 1
    lab = watershed(-dist, mk, mask=mask)
    lab, ids = merge_without_neck(lab, dist, len(pk))
    out = [np.argwhere(lab == i) for i in ids]
    out = [o for o in out if len(o) >= 8]
    return out if out else [np.argwhere(mask)]


def close_outline(image, area, elongated):
    """Close an open outline locally. Returns pixel coordinates or None."""
    for rad in (2, 3):
        pad = np.pad(image, 8)
        cl = ndi.binary_fill_holes(ndi.binary_closing(pad, structure=disk(rad)))
        grown = cl.sum() > 1.25 * area
        if not (grown or elongated):
            continue
        if solidity_of(cl) <= 0.85:
            continue
        co = np.argwhere(cl) - 8
        if elongated:
            # The closed shape must still be a needle.
            _, L, W, _ = shape_of(co.astype(float))
            if L / W < 2.3:
                continue
        return co
    return None


def detect(im, want_round):
    """List of (row, col, area, length, width), all in pixels."""
    bg = np.maximum(ndi.uniform_filter(im, 101), 1e-3)
    f = ndi.gaussian_filter(im / bg, 0.5)
    med = float(np.median(f))
    sig = 1.4826 * float(np.median(np.abs(f - med)))
    mask = f < med - 5.0 * max(sig, 1e-6)
    mask = ndi.binary_closing(mask, iterations=1) | mask
    mask = ndi.binary_fill_holes(mask)
    out = []
    for p in regionprops(label(mask, connectivity=2)):
        if p.area < 8:
            continue
        off = np.array(p.bbox[:2], float)
        coords = np.argwhere(p.image)
        parts = [coords]
        if p.area >= 40:
            c, L, W, ax = shape_of(coords.astype(float))
            ratio = L / W
            sol = float(p.solidity)
            elongated = ratio >= 2.6
            if sol < 0.85:
                closed = close_outline(p.image, p.area, elongated)
                if closed is not None:
                    parts = [closed]
                elif elongated and sol >= 0.70:
                    parts = [coords]        # a needle with a rough edge
                elif p.area >= 80:
                    parts = [q - 1 for q in split_mask(np.pad(p.image, 1))]
            elif want_round and 1.5 <= ratio < 2.6 and p.area >= 80:
                parts = [q - 1 for q in split_mask(np.pad(p.image, 1))]
                if len(parts) < 2:
                    s = (coords - c) @ ax
                    parts = [coords[s < 0], coords[s >= 0]]
        for q in parts:
            if len(q) < 8:
                continue
            c, L, W, ax = shape_of(q.astype(float))
            out.append((c[0] + off[0], c[1] + off[1], float(len(q)), L, W))
    return out, sig


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    size = params.get("size_nm") or [0.0, 1e9]
    asp = params.get("aspect") or [0.0, 1e9]
    smin, smax = float(size[0]), float(size[1])
    amin, amax = float(asp[0]), float(asp[1])
    want_round = amin <= 1.1 and amax >= 1.0

    pos = m.specimen.stage.position
    x0, y0 = float(pos.x) * 1e9, float(pos.y) * 1e9
    mag0 = m.optics.magnification.value
    int0 = float(m.optics.intensity)
    df0 = float(m.optics.focusing.tem.defocus)
    info = {}
    drift = (0.0, 0.0)
    drift_ok = True
    try:
        vals = list(m.optics.magnification.available_values)
        target = min(vals, key=lambda v: abs(float(v.nominal) - MAG))
        m.optics.magnification.value = target
        info["magnification"] = float(target.nominal)
        mag_ok = abs(float(target.nominal) / MAG - 1.0) < 0.03

        # Illumination: keep the known value unless the view is unevenly lit.
        m.optics.intensity = C2
        base = float(m.optics.focusing.tem.defocus)

        # A misaligned gun makes the beam dim and the pictures noisy: expose longer, up to 12 times.
        LIGHT[0] = 1.0
        level0 = float(np.median(grab(m, 512, 0.3)[0]))
        LIGHT[0] = min(max(FULL_LEVEL / max(level0, 1.0), 1.0), 12.0)
        info["exposure_factor"] = round(LIGHT[0], 2)
        info["first_level"] = round(level0)
        align_beam_tilt(m, base, info)

        # Where is the view really? Go to the grid corner, measure, and follow the particles back.
        m.optics.focusing.tem.defocus = base - UNDERFOCUS_UM * 1e-6
        goal, steps = np.array([x0, y0]), []
        move(m, CORNER - goal)
        place = locate(m, steps)
        info["corner_pictures"] = steps
        info["seconds_locate"] = round(time.time() - t0, 1)
        if place is not None:
            true_pos, prev, tpx = place
            true_pos, prev = walk_back(m, true_pos, prev, goal, info)
        else:
            m.specimen.stage.absolute_move(StagePosition(x=x0 * 1e-9, y=y0 * 1e-9))
        info["seconds_back"] = round(time.time() - t0, 1)
        m.optics.focusing.tem.defocus = base
        first, px = grab(m, 1024, 0.5)
        even, level = evenness(first)
        c2 = C2
        if even < 0.5:
            tried = [(even, C2, first)]
            for trial in (0.76, 0.82, 0.64, 0.90):
                m.optics.intensity = trial
                im2, px = grab(m, 1024, 0.5)
                e2, l2 = evenness(im2)
                if l2 > 5:
                    tried.append((e2, trial, im2))
                if e2 >= 0.6 and l2 > 5:
                    break
            even, c2, first = max(tried, key=lambda q: q[0])
            m.optics.intensity = c2
        info["intensity"] = c2

        # The measuring image, taken at once so that drift stays small.
        m.optics.focusing.tem.defocus = base - UNDERFOCUS_UM * 1e-6
        im, px = grab(m, 2048, 1.0)

        # Focus check: the start must show far less contrast than this image.
        c_start = rms_contrast(first)
        c_under = rms_contrast(bin2(im))
        ratio_f = c_start / max(c_under, 1e-9)
        focus_ok = ratio_f < FOCUS_RATIO_MAX and c_under > 0.02
        info.update(contrast_start=round(c_start, 4),
                    contrast_under=round(c_under, 4),
                    focus_ratio=round(ratio_f, 3), focus_series_run=False)
        if not focus_ok:
            centre, focus_ok, finfo = focus_series(m, base, first)
            info.update(finfo)
            info.update(focus_series_run=True, focus_rel_um=round(centre, 2))
            # A small error leaves the early image valid, and it has no drift.
            if not (focus_ok and abs(centre) <= FOCUS_KEEP_UM):
                early = im
                m.optics.focusing.tem.defocus = base + (centre - UNDERFOCUS_UM) * 1e-6
                im, px = grab(m, 2048, 1.0)
                drift, drift_ok = drift_between(early, im)
                info.update(drift_px=list(drift), drift_ok=bool(drift_ok))
        even, level = evenness(im)
        centre_off = np.array(VIEW_OFFSET_NM)
        if place is not None:                          # tie the measuring image to the followed pictures
            b = im.shape[0] // PIC
            small = particles_only(im.reshape(PIC, b, PIC, b).mean((1, 3)))
            step, match = travel(prev, small, px * b, np.zeros(2), 60)    # the stage stands still: only drift
            drift, centre_off = (0.0, 0.0), true_pos + step - goal
            info.update(position_found=True, view_minus_start_nm=[round(float(v), 1) for v in centre_off],
                        last_match=round(match, 1))
    finally:
        m.optics.magnification.value = mag0
        m.optics.intensity = int0
        m.optics.focusing.tem.defocus = df0

    objs, sig = detect(im, want_round)
    t = math.radians(ANGLE_DEG)
    ct, st = math.cos(t), math.sin(t)
    cr, cc = (im.shape[0] - 1) / 2.0, (im.shape[1] - 1) / 2.0
    found, all_d, all_r = [], [], []
    for row, col, area, L, W in objs:
        ratio = L / W
        if ratio < 1.5:
            d = 1.2407 * (math.sqrt(area) * px - 5.0)
            shape_ok = want_round
        else:
            d = (1.5 * (W * px) ** 2 * (L * px)) ** (1.0 / 3.0)
            # The outline adds to the width, so the measured ratio reads low.
            shape_ok = 0.87 * amin <= ratio <= 1.1 * amax
            if ratio < 2.6 and amin >= 2.95:
                shape_ok = False
        all_d.append(d)
        all_r.append(ratio)
        if not shape_ok or not (smin <= d <= smax):
            continue
        u = (col - drift[1] - cc) * px * SCALE
        v = -(row - drift[0] - cr) * px * SCALE
        dx = u * ct + v * st + centre_off[0]
        dy = -u * st + v * ct + centre_off[1]
        if abs(dx) <= HALF_BOX_NM and abs(dy) <= HALF_BOX_NM:
            found.append([float(x0 + dx), float(y0 + dy)])

    n = len(objs)
    if n:
        r = np.array(all_r)
        info["diameter_percentiles_nm"] = [
            round(float(q), 1) for q in np.percentile(all_d, [5, 25, 50, 75, 95])]
        info["n_round"] = int((r < 1.5).sum())
        info["n_between"] = int(((r >= 1.5) & (r < 2.6)).sum())
        info["n_needle"] = int((r >= 2.6).sum())
    info.update(n_detected=n, n_selected=len(found), pixel_nm=round(px, 4),
                noise_sigma=round(float(sig), 5), final_evenness=round(even, 3),
                final_level=round(level, 1), seconds=round(time.time() - t0, 1))
    covers = px * im.shape[0] >= 2 * HALF_BOX_NM
    verified = bool(place is not None and mag_ok and focus_ok and drift_ok and covers and even > 0.4
                    and n >= 10 and len(found) > 0)
    return {"positions_nm": found, "verified": verified, "diagnostics": info}
