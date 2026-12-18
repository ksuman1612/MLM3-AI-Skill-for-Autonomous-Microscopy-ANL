"""find_particles: positions of particles of a given size and shape class (TEM, ~20 kx, MgO/Au/ZnO on holey carbon).

Method (all positions from measurements made in the run):
1. Lighting (C2) and true defocus by beam-tilt pairs (raster_count helpers). The true defocus is brought to
   -df_target (objective, plus stage z when out of reach); particles are phase-like and need underfocus.
2. Anchor: at true focus the view centre equals the start stage reading; the view moves linearly with defocus,
   D (nm per um) is measured from tilt-0 frames at two settings, so true view centre = R0 + D x df.
3. 3 x 3 survey tiles (1024 px, high dose, 2 um apart, field 3 um) over the 6 x 6 um square; the stage is moved
   in ~1.1 um hops and every frame is registered to the previous one (stage moves are 0.5-1.1 x command).
4. Per tile: dark-side segmentation of the local contrast, hole filling (outlined cubes), border regions
   dropped; per region area, convex hull, moment length/width, fill, mean contrast. Rods: aspect >= 2.2 and
   rectangular, width = area/length, length at least the run's population aspect x width; rounds: heavy
   (dark) spheres vs light cubes, linear sqrt(hull area) -> volume-equivalent diameter calibrations.
5. Merge duplicates from overlapping tiles, keep the square, select size and aspect ranges.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree, ConvexHull
try:
    from autoscript_tem_microscope_client.structures import StagePosition
except ImportError:                      # offline analysis
    StagePosition = None

SKILL = {
    "name": "find_particles", "task": "find_particles", "instrument": "TEM",
    "description": "Find particles of a size/aspect class within 3 um of the start position.",
    "parameters": {
        "half_um": {"default": 3.0, "min": 1.0, "max": 5.0},
        "mag_nominal": {"default": 20000.0, "min": 8300.0, "max": 50000.0},
        "tile_px": {"default": 1024, "min": 512, "max": 2048, "faster": "lower"},
        "tile_counts": {"default": 40000.0, "min": 5000.0, "max": 100000.0},
        "tile_exp_max_s": {"default": 10.0, "min": 1.0, "max": 20.0},
        "df_target_um": {"default": 12.0, "min": 6.0, "max": 20.0},
        "df_tol_um": {"default": 1.5, "min": 0.5, "max": 5.0, "faster": "higher"},
        "z_margin_um": {"default": 2.0, "min": 0.0, "max": 10.0},
        "d_pair_um": {"default": 10.0, "min": 4.0, "max": 20.0},
        "hop_um": {"default": 1.1, "min": 0.6, "max": 2.0, "faster": "higher"},
        "nav_tol_nm": {"default": 300.0, "min": 50.0, "max": 450.0, "faster": "higher"},
        "max_hops": {"default": 6, "min": 2, "max": 20, "faster": "lower"},
        "pred_tol_frac": {"default": 0.45, "min": 0.2, "max": 0.8},
        "pred_tol_nm": {"default": 150.0, "min": 50.0, "max": 400.0},
        "retry_exp_x": {"default": 3.0, "min": 1.0, "max": 10.0},
        "tile_as_reg": {"default": 1, "min": 0, "max": 1},
        "tile_step_um": {"default": 2.0, "min": 1.5, "max": 2.8, "faster": "higher"},
        "edge_px": {"default": 3, "min": 0, "max": 50},
        "dup_nm": {"default": 12.0, "min": 3.0, "max": 40.0},
        "dup_frac": {"default": 0.4, "min": 0.0, "max": 1.0},
        "cam_rot_deg": {"default": 6.23, "min": -180.0, "max": 180.0},
        "px_scale": {"default": 0.998, "min": 0.95, "max": 1.05},
        "seg_bg_nm": {"default": 40.0, "min": 15.0, "max": 150.0},
        "seg_sigma_nm": {"default": 3.0, "min": 0.0, "max": 8.0},
        "seg_k": {"default": 3.0, "min": 1.5, "max": 8.0},
        "seg_k_low": {"default": 0.0, "min": 0.0, "max": 4.0},
        "use_hull": {"default": 1, "min": 0, "max": 1},
        "seg_close_nm": {"default": 3.0, "min": 0.0, "max": 10.0},
        "seg_min_area_nm2": {"default": 40.0, "min": 5.0, "max": 400.0},
        "blur_nm": {"default": 0.0, "min": -10.0, "max": 15.0},
        "rod_aspect_min": {"default": 2.2, "min": 1.5, "max": 3.0},
        "round_eqd_k": {"default": 1.18, "min": 1.0, "max": 1.35},
        "rod_d_a": {"default": 0.873, "min": 0.6, "max": 1.3},
        "rod_d_b": {"default": 0.87, "min": -5.0, "max": 5.0},
        "rod_aspect_pop": {"default": 5.0, "min": 3.0, "max": 10.0},
        "rod_pop_q": {"default": 0.6, "min": 0.5, "max": 0.95},
        "rod_rect_min": {"default": 0.85, "min": 0.5, "max": 0.95},
        "rod_fill_min": {"default": 0.95, "min": 0.5, "max": 1.0},
        "round_aspect_max": {"default": 1.7, "min": 1.4, "max": 3.0},
        "rod_pop_min_n": {"default": 20, "min": 5, "max": 200},
        "rod_use_pop": {"default": 1, "min": 0, "max": 1},
        "mat_s0": {"default": 5.0, "min": 0.0, "max": 10.0},
        "mat_slope": {"default": 0.01, "min": 0.003, "max": 0.03},
        "au_a": {"default": 1.263, "min": 1.0, "max": 2.0},
        "au_b": {"default": -5.24, "min": -15.0, "max": 5.0},
        "mg_a": {"default": 1.041, "min": 0.8, "max": 1.5},
        "mg_b": {"default": -2.49, "min": -15.0, "max": 5.0},
    },
}


# ----------------------------------------------------------------------------------------------- geometry
def img_to_spec(v, px, p):
    """Pixel offset (d_row, d_col) -> stage-frame offset (dx, dy) in nm (camera rotation, no mirror)."""
    a = np.deg2rad(p["cam_rot_deg"]); c, s = np.cos(a), np.sin(a)
    q = px * p["px_scale"]
    v = np.asarray(v, float)
    return np.stack([q * (c * v[..., 0] + s * v[..., 1]), q * (-s * v[..., 0] + c * v[..., 1])], axis=-1)


def spec_to_img(w, px, p):
    """Inverse of img_to_spec: nm offset -> pixel offset (d_row, d_col)."""
    a = np.deg2rad(p["cam_rot_deg"]); c, s = np.cos(a), np.sin(a)
    q = px * p["px_scale"]
    w = np.asarray(w, float)
    return np.stack([(c * w[..., 0] - s * w[..., 1]) / q, (s * w[..., 0] + c * w[..., 1]) / q], axis=-1)


# ----------------------------------------------------------------------------------------------- analysis
def analyse_segment(im, px, p):
    """Particle mask of a defocused bright-field frame: local contrast (frame / smooth background - 1), high-passed,
    smoothed; pixels beyond seg_k robust noise units (either polarity: dark cores and Fresnel edges), closed and
    hole-filled (outlined cubes become solid). Returns (label image, number of regions, contrast image)."""
    im = im.astype(float)
    bg = ndi.gaussian_filter(im, p["seg_bg_nm"] / px)
    c = im / np.maximum(bg, 1e-9) - 1.0
    sg = p["seg_sigma_nm"] / px
    cs = ndi.gaussian_filter(c, sg) if sg > 0.3 else c
    med = np.median(cs)
    noise = 1.4826 * np.median(np.abs(cs - med)) + 1e-12
    z = (cs - med) / noise
    zz = -z if p.get("polarity", -1) < 0 else z
    mask = zz > p["seg_k"]
    if 0 < p["seg_k_low"] < p["seg_k"]:               # hysteresis: weak parts of outlines connected to strong
        low, nlow = ndi.label(zz > p["seg_k_low"])
        keep = np.zeros(nlow + 1, bool)
        keep[np.unique(low[mask])] = True
        keep[0] = False
        mask = keep[low]
    r = int(round(p["seg_close_nm"] / px))
    if r >= 1:
        st = ndi.generate_binary_structure(2, 1)
        mask = ndi.binary_closing(mask, st, iterations=r)
    raw = mask
    mask = ndi.binary_fill_holes(mask)
    if p.get("clear_border", 1):                       # truncated particles: measured in a neighbouring tile
        lab0, _ = ndi.label(mask)
        border = np.unique(np.concatenate([lab0[0], lab0[-1], lab0[:, 0], lab0[:, -1]]))
        mask &= ~np.isin(lab0, border[border > 0])
    lab, nlab = ndi.label(mask)
    return lab, nlab, cs - med, raw


def analyse_regions(lab, nlab, z, raw, px, p):
    """Per region: centroid (row, col), area (nm^2), length and width (nm, from second moments of a rectangle,
    corrected by blur_nm), aspect, equivalent (volume) diameter: rods (1.5 d^2 L)^(1/3), round k sqrt(area);
    fill (fraction of the region above threshold before hole filling), mean z, min z."""
    if nlab == 0:
        return np.zeros((0, 11))
    idx = np.arange(1, nlab + 1)
    ones = np.ones(lab.shape)
    area = ndi.sum(ones, lab, idx)
    fill = ndi.sum(raw.astype(float), lab, idx) / area
    zmean = ndi.mean(z, lab, idx)
    zmin = ndi.minimum(z, lab, idx)
    rr, cc = np.indices(lab.shape, dtype=float)
    mr = ndi.sum(rr, lab, idx) / area
    mc = ndi.sum(cc, lab, idx) / area
    srr = ndi.sum(rr * rr, lab, idx) / area - mr ** 2
    scc = ndi.sum(cc * cc, lab, idx) / area - mc ** 2
    src = ndi.sum(rr * cc, lab, idx) / area - mr * mc
    tr, det = srr + scc, srr * scc - src ** 2
    disc = np.sqrt(np.maximum(tr ** 2 / 4 - det, 0))
    l1, l2 = tr / 2 + disc, np.maximum(tr / 2 - disc, 0)
    L = np.sqrt(12 * (l1 + 1.0 / 12)) * px - p["blur_nm"]      # +1/12: pixel area of the moments
    W = np.sqrt(12 * (l2 + 1.0 / 12)) * px - p["blur_nm"]
    L, W = np.maximum(L, 0.5 * px), np.maximum(W, 0.5 * px)
    asp = L / W
    a_nm = area * px * px
    a_corr = np.maximum(L * W, 0.25 * px * px)
    eqd = np.where(asp >= p["rod_aspect_min"], (1.5 * W * W * L) ** (1 / 3), p["round_eqd_k"] * np.sqrt(a_corr))
    hull = analyse_hull(lab, nlab, area) * px * px
    return np.stack([mr, mc, a_nm, L, W, asp, eqd, fill, zmean, zmin, hull], axis=1)


def analyse_hull(lab, nlab, area):
    """Convex-hull area (px^2) of each region (pixel corners); an outline with a gap (open ring around a cube)
    then still measures the particle's projected area."""
    out = np.asarray(area, float).copy()
    corners = np.array([[-0.5, -0.5], [-0.5, 0.5], [0.5, -0.5], [0.5, 0.5]])
    for k, sl in enumerate(ndi.find_objects(lab)):
        if sl is None or area[k] < 6:
            continue
        reg = lab[sl] == k + 1
        edge = reg & ~ndi.binary_erosion(reg)
        r, c = np.nonzero(edge)
        pts = (np.stack([r, c], 1)[:, None, :] + corners[None]).reshape(-1, 2)
        try:
            out[k] = max(ConvexHull(pts).volume, area[k])
        except Exception:
            pass
    return out


def analyse_frame(im, px, df_um, p):
    """Regions of one tile frame with features (see analyse_regions); polarity from the defocus sign."""
    q = dict(p)
    q["polarity"] = -1 if df_um < 0 else 1
    lab, nl, z, raw = analyse_segment(im, px, q)
    R = analyse_regions(lab, nl, z, raw, px, q)
    if len(R):
        R = R[R[:, 2] >= p["seg_min_area_nm2"]]
    return R


def analyse_estimate(F, p):
    """True equivalent (volume) diameter and aspect of each find (columns as analyse_regions).
    Elongated finds (measured aspect >= rod_aspect_min) are rods: width d = W / rod_w_scale; rods tilted out
    of the plane project shorter, so the length is at least the population aspect (a high quantile of the
    measured L/d among the rods of this run) times d; eqd = (1.5 d^2 L)^(1/3).
    Compact finds: strongly dark ones (mean contrast below a size-dependent line) are heavy spheres (Au),
    the others light cubes (MgO); each has a linear sqrt(area) -> eqd calibration (Fresnel blur at the
    working defocus)."""
    if len(F) == 0:
        return np.zeros(0), np.zeros(0)
    sA = np.sqrt(F[:, 10] if p["use_hull"] else F[:, 2])
    L, W, asp_m, cmean = F[:, 3], F[:, 4], F[:, 5], F[:, 8]
    rect = F[:, 2] / np.maximum(L * W, 1e-6)
    rod = (asp_m >= p["rod_aspect_min"]) & (rect >= p["rod_rect_min"]) & (F[:, 7] >= p["rod_fill_min"])
    junk = ~rod & (asp_m >= p["round_aspect_max"])      # merged blobs, film/hole edges: neither class
    d = np.maximum((F[:, 2] / np.maximum(L, 1e-6) - p["rod_d_b"]) / p["rod_d_a"], 1.0)   # area / length
    a_pop = p["rod_aspect_pop"]
    if rod.sum() >= p["rod_pop_min_n"]:
        a_pop = float(np.quantile(L[rod] / d[rod], p["rod_pop_q"]))
    L_est = np.maximum(L, a_pop * d) if p["rod_use_pop"] else L
    eqd_rod = (1.5 * d * d * L_est) ** (1.0 / 3.0)
    heavy = cmean < -(sA - p["mat_s0"]) * p["mat_slope"]
    eqd_au = p["au_a"] * sA + p["au_b"]
    eqd_mg = p["mg_a"] * sA + p["mg_b"]
    eqd = np.where(rod, eqd_rod, np.where(heavy, eqd_au, eqd_mg))
    asp = np.where(rod, L_est / d, 1.0)
    eqd = np.where(junk, -1.0, eqd)
    return eqd, asp


def analyse_select(F, size, aspect, p):
    """Boolean selection of the merged finds F (columns as analyse_regions) for a size range (equivalent
    diameter, nm) and an aspect range."""
    if len(F) == 0:
        return np.zeros(0, bool)
    eqd, asp = analyse_estimate(F, p)
    return (eqd >= size[0]) & (eqd <= size[1]) & (asp >= aspect[0]) & (asp <= aspect[1])


def analyse_merge(dets, p):
    """Merge finds from overlapping tiles: list of arrays [x_nm, y_nm, edge distance px, features...]; for
    finds closer than dup_nm keep the one farthest from its frame edge."""
    if not dets:
        return np.zeros((0, 3))
    D = np.concatenate(dets, axis=0)
    order = np.argsort(-D[:, 2])
    D = D[order]
    keep = np.ones(len(D), bool)
    tree = cKDTree(D[:, :2])
    rad = np.maximum(p["dup_nm"], p["dup_frac"] * np.sqrt(np.maximum(D[:, 3 + 2], 0)))
    for i in range(len(D)):
        if not keep[i]:
            continue
        for j in tree.query_ball_point(D[i, :2], rad[i]):
            if j > i:
                keep[j] = False
    return D[keep]


# ----------------------------------------------------------------------------------------------- procedures

def rc_params(RC, p):
    """Parameters for the raster_count helpers (lighting, defocus measurement, navigation)."""
    q = {k: v["default"] for k, v in RC.SKILL["parameters"].items()}
    for k in ("mag_nominal", "df_target_um", "z_margin_um", "hop_um", "cam_rot_deg", "px_scale"):
        q[k] = p[k]
    q["pos_df_penalty_um"] = 100.0                     # underfocus only
    q["max_hops"] = 6
    return q


def prepare(m, RC, q, p, R0, log):
    """Light the field, measure the true defocus (beam-tilt pairs), bring the true defocus to -df_target with
    the objective (and stage z when out of reach). Returns ctx with the anchored true view centre ctx['pos']
    (stage frame, nm) and the true defocus ctx['df'] (m)."""
    f = m.optics.focusing.tem
    st = m.specimen.stage
    rate = RC.setup_light(m, q, log)
    err, ref = RC.measure_defocus(m, q, rate, log)
    ctx = {"exp_reg": RC.exposure_for(q, rate, 512, q["reg_counts"]), "gain": q["stage_gain0"], "gains": [],
           "bad_reg": 0, "rate": rate}
    if err is None:                                    # near focus at both settings is impossible; retry after z
        z0 = float(st.position.z)
        st.absolute_move(StagePosition(z=z0 + 20e-6))
        err, ref = RC.measure_defocus(m, q, rate, log)
        log["retry_z"] = True
    if err is None:
        raise RuntimeError("defocus measurement failed")
    T = -p["df_target_um"] * 1e-6
    L = q["defocus_limit_um"] * 1e-6
    s_set = float(np.clip(T - err, -L, L))
    D = None
    if abs(s_set + err - T) > p["df_tol_um"] * 1e-6:
        if len(ref) == 2:                              # view shift per defocus from the two references
            (sa, ima), (sb, imb) = ref
            r, pnr_d = RC.analyse_small_shift(ima, imb)
            if pnr_d >= q["pnr_min"]:
                D = -RC.img_to_spec(r, log["px_reg"], q) / (sb - sa)
                log["D_nm_per_um"] = [round(float(x) * 1e-6, 3) for x in D]
        lo = p["z_margin_um"] + (p["d_pair_um"] if D is None else 0.0)
        s_new = float(np.clip(T - err, -L + lo * 1e-6, L - p["z_margin_um"] * 1e-6))
        err_goal = T - s_new
        err = RC.z_correct(m, q, ctx, err, s_new, err_goal - err, log)
        s_set = s_new
    else:
        f.defocus = s_set
        im, px_reg = RC.acquire(m, 512, ctx["exp_reg"])
        ctx["prev"] = im
        if ref:
            D = RC.measure_view_shift(q, ref, im, s_set, log)
            if log.pop("D_failed", False):
                D = None
    if D is None:                                      # measure it here with a defocus step
        D = measure_view_shift_pair(m, RC, q, p, ctx, s_set, log)
    df = s_set + err
    ctx["pos"] = R0 + D * df
    ctx["df"] = df
    log["setting_um"] = round(s_set * 1e6, 2)
    log["df_um"] = round(df * 1e6, 2)
    log["anchor_offset_nm"] = [round(float(x), 1) for x in D * df]
    return ctx


def measure_view_shift_pair(m, RC, q, p, ctx, s_now, log):
    """View shift per metre of defocus (nm/m, stage frame) from frames at the current setting and at a step
    d_pair further into underfocus (or towards overfocus when out of range); the setting is restored."""
    f = m.optics.focusing.tem
    L = q["defocus_limit_um"] * 1e-6
    dlt = -p["d_pair_um"] * 1e-6
    if s_now + dlt < -L:
        dlt = -dlt
    exp = min(ctx["exp_reg"] * p["retry_exp_x"], q["exp_max_s"])
    f.defocus = float(s_now)
    a, px = RC.acquire(m, 512, exp)
    f.defocus = float(s_now + dlt)
    b, _ = RC.acquire(m, 512, exp)
    f.defocus = float(s_now)
    r, pnr = RC.analyse_small_shift(a, b)
    log["D_pair_pnr"] = round(pnr, 1)
    ctx["prev"] = a
    if pnr < q["pnr_min"]:
        log["D_failed"] = True
        return np.zeros(2)
    D = -img_to_spec(r, px, p) / dlt
    log["D_pair_nm_per_um"] = [round(float(x) * 1e-6, 3) for x in D]
    return D


def plan_tiles(R0, p, start):
    """Tile centres (nm) on a grid of tile_step covering the square of half-width half_um around R0, ordered
    by a greedy nearest-neighbour path starting from the current view."""
    h = p["half_um"] * 1e3
    step = p["tile_step_um"] * 1e3
    n = max(1, int(np.ceil(2 * h / step - 1e-9)))
    offs = (np.arange(n) - (n - 1) / 2) * step
    left = [np.array([R0[0] + ox, R0[1] + oy]) for oy in offs for ox in offs]
    tiles, cur = [], np.asarray(start, float)
    while left:
        k = int(np.argmin([np.linalg.norm(t - cur) + 1e-6 * i for i, t in enumerate(left)]))
        cur = left.pop(k)
        tiles.append(cur)
    return tiles


def navigate(m, RC, q, p, ctx, target, log):
    """Hop the stage until the true view centre ctx['pos'] (from the registration chain) is within nav_tol of
    target. Hops are at most hop_um so consecutive 512-px frames overlap by more than half (stage moves land at
    0.5-1.1 x the command); each frame is registered to the previous one in a window around the shift predicted
    from the command and the median stage gain so far. A weak registration is retried with a longer exposure
    and a wider window before falling back on the prediction.
    On the last hop the survey frame itself is taken (binned for the registration); it is returned when the
    view landed within tolerance (else None and the caller takes the survey frame)."""
    st = m.specimen.stage
    hop_max = p["hop_um"] * 1e3
    full, pxf = None, None
    for _ in range(int(p["max_hops"])):
        delta = target - ctx["pos"]
        dist = float(np.linalg.norm(delta))
        if dist <= p["nav_tol_nm"]:
            return full, pxf
        full = None
        nstep = int(np.ceil(dist / hop_max))
        step = delta / nstep
        cmd = step / ctx["gain"]
        pos = st.position
        st.absolute_move(StagePosition(x=float(pos.x) + cmd[0] * 1e-9, y=float(pos.y) + cmd[1] * 1e-9))
        pv = ctx["gain"] * cmd
        move, ok = None, False
        for attempt in range(2):
            if attempt == 0 and nstep == 1 and p["tile_as_reg"]:
                full, pxf = acquire_tile(m, RC, q, p, ctx, log)
                k = full.shape[0] // 512
                im, px = RC._bin_to(full, 512), pxf * k
            else:
                full = None
                exp = ctx["exp_reg"] * (1.0 if attempt == 0 else p["retry_exp_x"])
                im, px = RC.acquire(m, 512, min(exp, q["exp_max_s"]))
            pred = -spec_to_img(pv, px, p)
            frac = p["pred_tol_frac"] * (1.0 if attempt == 0 else 2.0)
            tol_px = (frac * float(np.linalg.norm(pv)) + p["pred_tol_nm"]) / px
            s, pnr, ratio = RC.analyse_register(ctx["prev"], im, pred, tol_px)
            ok = pnr >= q["pnr_min"] or (pnr >= q["reg_pnr_weak"] and ratio >= q["reg_ratio_min"])
            log.setdefault("hops", []).append([[round(float(c), 1) for c in cmd], round(pnr, 1), round(ratio, 2)])
            if ok:
                move = -img_to_spec(s, px, p)
                break
        if ok:
            ctx["gains"].append(float(move @ cmd / max(cmd @ cmd, 1e-9)))
            ctx["gain"] = float(np.clip(np.median(ctx["gains"]), 0.3, 1.5))
        else:
            move = pv
            ctx["bad_reg"] += 1
        ctx["pos"] = ctx["pos"] + move
        ctx["prev"] = im
        if not ok:
            full = None                                # position uncertain: do not use as survey frame
    log["nav_miss"] = log.get("nav_miss", 0) + 1
    return full, pxf


def acquire_tile(m, RC, q, p, ctx, log):
    """One survey frame at the current position; finds mapped to stage coordinates."""
    n = int(p["tile_px"])
    exp = float(np.clip(q["reg_counts"] * 0 + p["tile_counts"] / max(ctx["rate"] * (512.0 / n) ** 2, 1e-6),
                        0.05, p["tile_exp_max_s"]))
    im, px = RC.acquire(m, n, exp)
    return im, px


def analyse_tile(im, px, centre, df_um, p):
    """Finds of one tile: [x_nm, y_nm, edge distance px, features (analyse_regions columns)]."""
    R = analyse_frame(im, px, df_um, p)
    if len(R) == 0:
        return np.zeros((0, 3 + 11))
    n = im.shape[0]
    rc = R[:, :2] - (n - 1) / 2.0
    xy = centre + img_to_spec(rc, px, p)
    edge = np.minimum.reduce([R[:, 0], R[:, 1], n - 1 - R[:, 0], n - 1 - R[:, 1]])
    out = np.concatenate([xy, edge[:, None], R], axis=1)
    return out[edge >= p["edge_px"]]


def restore(m, pos0, df0, log):
    """Return stage x, y, z and the defocus setting to their start values, so the stage frame in which the
    finds are reported is the start frame (z moves shift the specimen sideways relative to the reading)."""
    st = m.specimen.stage
    try:
        st.absolute_move(StagePosition(x=float(pos0.x), y=float(pos0.y), z=float(pos0.z)))
        m.optics.focusing.tem.defocus = df0
    except Exception as e:                             # reporting does not depend on it
        log["restore_error"] = str(e)


# ----------------------------------------------------------------------------------------------- run
def run(microscope, **params):
    p = {k: v["default"] for k, v in SKILL["parameters"].items()}
    p.update(params)
    size = [float(v) for v in p.get("size_nm", [20.0, 60.0])]
    aspect = [float(v) for v in p.get("aspect", [1.0, 1.6])]
    m = microscope
    RC = _raster_count()
    q = rc_params(RC, p)
    log = {}
    pos0 = m.specimen.stage.position
    R0 = np.array([float(pos0.x), float(pos0.y)]) * 1e9
    df0 = float(m.optics.focusing.tem.defocus)
    RC.set_magnification(m, q, log)
    ctx = prepare(m, RC, q, p, R0, log)
    if "prev" not in ctx:
        ctx["prev"], _ = RC.acquire(m, 512, ctx["exp_reg"])
    dets = []
    for centre in plan_tiles(R0, p, ctx["pos"]):
        im, px = navigate(m, RC, q, p, ctx, centre, log)
        if im is None:
            im, px = acquire_tile(m, RC, q, p, ctx, log)
        dets.append(analyse_tile(im, px, ctx["pos"].copy(), ctx["df"] * 1e6, p))
        ctx["prev"] = RC._bin_to(im, 512)
        log.setdefault("tiles", []).append([round(float(c), 1) for c in ctx["pos"]] + [len(dets[-1])])
    restore(m, pos0, df0, log)
    F = analyse_merge(dets, p)
    h = p["half_um"] * 1e3
    inside = (np.abs(F[:, 0] - R0[0]) <= h) & (np.abs(F[:, 1] - R0[1]) <= h)
    F = F[inside]
    sel = analyse_select(F[:, 3:], size, aspect, p)
    pos = [[round(float(x), 1), round(float(y), 1)] for x, y in F[sel, :2]]
    log["n_found_all"] = int(len(F))
    log["n_selected"] = len(pos)
    log["bad_reg"] = ctx["bad_reg"]
    return {"positions_nm": pos, "log": log}


# =============================================================================================== raster_count
# Yuqing Sun's raster_count.py, copied verbatim from origin/skill-factory-particles commit 5d82dd6 and
# indented into this function so that find_particles is one self-contained file. The run-time sibling load
# (importlib + pathlib + __file__) that the original used instead is gone. Nothing else in the copy changed.
def _raster_count():
    """raster_count: count the Au particles in a stage-coordinate region (TEM, ~20 kx, Au on holey carbon).

    What the twin showed (dev seeds 1-5, see INSTRUMENT_NOTES.md):
    - Au particles are phase-like: no contrast at true focus, dark/bright blobs with Fresnel rings out of focus.
      Detection is best at moderate underfocus (|df| ~ 5-25 um), with high exposure (exposure does not cost time).
    - The specimen sits tens of um from eucentric height (true defocus = setting + error, setting clamped +-30 um).
    - Stage x/y moves land with ~20 % scale error and cross-coupling: positions come from image registration only.
    - The view shifts linearly with defocus (a few nm per um, direction seed dependent); at true focus the view
      centre equals the start stage reading. So the start reading plus (shift per defocus) x (true defocus) anchors
      the image chain in stage coordinates.
    Method:
    1. Light the field uniformly (C2), exposure from the measured count rate.
    2. Beam-tilt pairs at two defocus settings: shift per defocus (calibrated at run time) gives the true defocus;
       the tilt-0 frames at the two settings give the view shift per defocus (anchor).
    3. Set the defocus for a moderate underfocus (closest reachable).
    4. Hop the stage towards the tile centre(s) with overlapping frames, each registered to the previous one
       (zero-padded phase correlation, search window from the commanded move); accumulate the true position.
    5. Counting frame(s) covering the region: band-pass blob detection (scale set by the defocus), non-maximum
       suppression of Fresnel ring fragments, map detections to stage coordinates, count each particle once.
    """
    import numpy as np
    from scipy import ndimage as ndi
    from scipy.spatial import cKDTree
    from autoscript_tem_microscope_client.enumerations import CameraType
    from autoscript_tem_microscope_client.structures import StagePosition, Point

    SKILL = {
        "name": "raster_count", "task": "raster_count", "instrument": "TEM",
        "description": "Count particles in a stage-coordinate region: lighting, beam-tilt true-defocus measurement, "
                       "anchor from the defocus-dependent view shift, registered stage hops, band-pass blob counting "
                       "in high-exposure frames covering the region.",
        "parameters": {
            "mag_nominal": {"default": 20000.0, "min": 8300.0, "max": 50000.0},
            "reg_px": {"default": 512, "min": 512, "max": 1024, "faster": "lower"},
            "count_px": {"default": 1024, "min": 512, "max": 2048, "faster": "lower"},
            "reg_counts": {"default": 20000.0, "min": 1000.0, "max": 50000.0},
            "reg_pnr_weak": {"default": 6.0, "min": 3.0, "max": 12.0},
            "reg_ratio_min": {"default": 1.4, "min": 1.1, "max": 3.0},
            "count_counts": {"default": 12000.0, "min": 3000.0, "max": 30000.0},
            "exp_min_s": {"default": 0.05, "min": 0.01, "max": 0.5},
            "exp_max_s": {"default": 4.0, "min": 0.5, "max": 8.0},
            "light_exp_s": {"default": 0.05, "min": 0.02, "max": 0.2},
            "lit_min_counts": {"default": 10.0, "min": 5.0, "max": 50.0},
            "uniform_min": {"default": 0.6, "min": 0.3, "max": 0.9},
            "tilt_mrad": {"default": 0.5, "min": 0.1, "max": 1.0},
            "probe_df_um": {"default": 30.0, "min": 10.0, "max": 30.0},
            "defocus_limit_um": {"default": 30.0, "min": 10.0, "max": 30.0},
            "df_target_um": {"default": 12.0, "min": 5.0, "max": 25.0},
            "pos_df_penalty_um": {"default": 10.0, "min": 0.0, "max": 40.0},
            "df_max_ok_um": {"default": 25.0, "min": 15.0, "max": 80.0, "faster": "higher"},
            "z_margin_um": {"default": 3.0, "min": 0.0, "max": 10.0},
            "pnr_min": {"default": 8.0, "min": 4.0, "max": 20.0},
            "k_ratio_lo": {"default": 0.5, "min": 0.2, "max": 0.9},
            "k_ratio_hi": {"default": 2.0, "min": 1.1, "max": 5.0},
            "cam_rot_deg": {"default": 6.23, "min": -180.0, "max": 180.0},
            "px_scale": {"default": 0.998, "min": 0.95, "max": 1.05},
            "hop_um": {"default": 1.3, "min": 0.5, "max": 2.0, "faster": "higher"},
            "stage_gain0": {"default": 0.8, "min": 0.5, "max": 1.2},
            "pred_tol_frac": {"default": 0.35, "min": 0.1, "max": 0.8},
            "pred_tol_nm": {"default": 120.0, "min": 30.0, "max": 400.0},
            "edge_margin_nm": {"default": 60.0, "min": 20.0, "max": 200.0},
            "centre_tol_frac": {"default": 0.6, "min": 0.2, "max": 1.0},
            "tile_overlap_nm": {"default": 200.0, "min": 50.0, "max": 800.0},
            "max_hops": {"default": 12, "min": 3, "max": 30, "faster": "lower"},
            "det_a": {"default": 0.55, "min": 0.2, "max": 1.5},
            "det_smin_px": {"default": 0.7, "min": 0.4, "max": 2.0},
            "det_k": {"default": 6.0, "min": 3.0, "max": 12.0},
            "det_nms_b": {"default": 1.5, "min": 0.0, "max": 4.0},
            "det_bg_nm": {"default": 30.0, "min": 10.0, "max": 100.0},
            "lambda_pm": {"default": 2.51, "min": 1.9, "max": 3.7},
        },
    }


    # ----------------------------------------------------------------------------------------------- geometry
    def img_to_spec(v, px, p):
        """Pixel offset (d_row, d_col) -> specimen/stage-frame offset (dx, dy) in nm (camera rotation, no mirror)."""
        a = np.deg2rad(p["cam_rot_deg"]); c, s = np.cos(a), np.sin(a)
        q = px * p["px_scale"]
        v = np.asarray(v, float)
        return np.stack([q * (c * v[..., 0] + s * v[..., 1]), q * (-s * v[..., 0] + c * v[..., 1])], axis=-1)


    def spec_to_img(w, px, p):
        """Inverse of img_to_spec: nm offset -> pixel offset (d_row, d_col)."""
        a = np.deg2rad(p["cam_rot_deg"]); c, s = np.cos(a), np.sin(a)
        q = px * p["px_scale"]
        w = np.asarray(w, float)
        return np.stack([(c * w[..., 0] - s * w[..., 1]) / q, (s * w[..., 0] + c * w[..., 1]) / q], axis=-1)


    # ----------------------------------------------------------------------------------------------- acquisition
    def acquire(m, n, exp):
        """One camera frame: (image as float array, pixel size in nm)."""
        img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, int(n), float(exp))
        return np.asarray(img.data, dtype=float), float(img.metadata.binary_result.pixel_size.x) * 1e9


    def exposure_for(p, rate512, n, counts):
        """Exposure (s) giving `counts` per pixel in an n-px frame; rate512 = counts/s per pixel at 512 px."""
        rate = rate512 * (512.0 / n) ** 2
        return float(np.clip(counts / max(rate, 1e-6), p["exp_min_s"], p["exp_max_s"]))


    def set_magnification(m, p, log):
        """Use the magnification the camera rotation was calibrated at (if available and not already set)."""
        cur = m.optics.magnification.value
        log["mag0"] = float(cur.nominal)
        if abs(float(cur.nominal) - p["mag_nominal"]) < 1.0:
            return
        vals = list(m.optics.magnification.available_values)
        match = [v for v in vals if abs(float(v.nominal) - p["mag_nominal"]) < 1.0]
        if match:
            m.optics.magnification.value = match[0]
            log["mag_set"] = float(match[0].nominal)


    def setup_light(m, p, log):
        """Keep the C2 setting if the field is lit uniformly, else try settings away from crossover (both sides)
        until one is. Returns counts/s per pixel at 512 px."""
        order = [None, 0.3, 0.25, 0.7, 0.35, 0.65, 0.2, 0.8, 0.15, 0.9, 0.6, 0.1, 1.0, 0.05, 0.4]
        best = None
        for v in order:
            if v is not None:
                m.optics.intensity = float(v)
            im, _ = acquire(m, 512, p["light_exp_s"])
            mu, un = analyse_lighting(im)
            log.setdefault("light", []).append([float(m.optics.intensity), round(mu, 1), round(un, 2)])
            if mu >= p["lit_min_counts"] and un >= p["uniform_min"]:
                return mu / p["light_exp_s"]
            if best is None or (un, mu) > best[0]:
                best = ((un, mu), float(m.optics.intensity), mu)
        m.optics.intensity = best[1]
        return max(best[2], 1.0) / p["light_exp_s"]


    # ----------------------------------------------------------------------------------------------- analysis
    def analyse_lighting(im):
        """(mean counts, uniformity = min/max of 4x4 block means)."""
        n = im.shape[0] // 4 * 4
        b = im[:n, :n].reshape(4, n // 4, 4, n // 4).mean(axis=(1, 3))
        return float(im.mean()), float(b.min() / max(b.max(), 1e-9))


    def _subpx(c, i, j):
        n0, n1 = c.shape

        def sub(cm, c0, cp):
            den = cm - 2 * c0 + cp
            return 0.5 * (cm - cp) / den if den < 0 else 0.0
        return (sub(c[(i - 1) % n0, j], c[i, j], c[(i + 1) % n0, j]),
                sub(c[i, (j - 1) % n1], c[i, j], c[i, (j + 1) % n1]))


    def analyse_small_shift(a, b):
        """Shift (d_row, d_col) of b relative to a for small shifts (Hann window phase correlation) and the
        correlation peak-to-noise ratio."""
        n0, n1 = a.shape
        w = np.outer(np.hanning(n0), np.hanning(n1))
        F = np.conj(np.fft.fft2((a - a.mean()) * w)) * np.fft.fft2((b - b.mean()) * w)
        c = np.fft.fftshift(np.fft.ifft2(F / (np.abs(F) + 1e-12)).real)
        i, j = np.unravel_index(int(np.argmax(c)), c.shape)
        di, dj = _subpx(c, i, j)
        pnr = (c[i, j] - np.median(c)) / max(float(c.std()), 1e-12)
        return np.array([i - n0 // 2 + di, j - n1 // 2 + dj]), float(pnr)


    def _bandpass(x, s1, s2):
        return ndi.gaussian_filter(x, s1) - ndi.gaussian_filter(x, s2)


    def analyse_register(a, b, pred, tol, excl=3.0):
        """Shift s (d_row, d_col) with b(p + s) ~ a(p), for shifts up to the frame size: band-passed, tapered,
        zero-padded phase correlation; the peak is searched within `tol` px of the predicted shift `pred`
        (excluding |s| < excl, where fixed camera patterns correlate). Returns (s, peak-to-noise)."""
        n0, n1 = a.shape
        t0 = np.ones(n0); r = n0 // 16
        t0[:r] = 0.5 - 0.5 * np.cos(np.pi * np.arange(r) / r); t0[-r:] = t0[:r][::-1]
        w = np.outer(t0, t0[:n1] if n1 == n0 else np.ones(n1))
        A = np.zeros((2 * n0, 2 * n1)); B = np.zeros_like(A)
        fa = _bandpass(a, 0.8, 6.0); fb = _bandpass(b, 0.8, 6.0)
        A[:n0, :n1] = (fa - fa.mean()) * w; B[:n0, :n1] = (fb - fb.mean()) * w
        F = np.conj(np.fft.fft2(A)) * np.fft.fft2(B)
        c = np.fft.fftshift(np.fft.ifft2(F / (np.abs(F) + 1e-9 * np.abs(F).max())).real)
        yy, xx = np.mgrid[-n0:n0, -n1:n1]
        mask = (np.hypot(yy - pred[0], xx - pred[1]) <= tol) & (np.hypot(yy, xx) >= excl)
        if not mask.any():
            mask = np.hypot(yy, xx) >= excl
        cm = np.where(mask, c, -np.inf)
        i, j = np.unravel_index(int(np.argmax(cm)), c.shape)
        di, dj = _subpx(c, i, j)
        mu, sd = c.mean(), max(float(c.std()), 1e-12)
        pnr = (c[i, j] - mu) / sd
        cm[max(i - 4, 0):i + 5, max(j - 4, 0):j + 5] = -np.inf        # second-best peak in the window
        second = float(cm.max()) if np.isfinite(cm).any() else mu
        ratio = (c[i, j] - mu) / max(second - mu, 1e-12 * sd)
        return np.array([i - n0 + di, j - n1 + dj]), float(pnr), float(ratio)


    def analyse_particles(im, px, df_um, p):
        """Particle centres (row, col) in a frame taken at true defocus df_um: difference-of-Gaussians band-pass
        (core scale ~ a sqrt|df|), polarity from the defocus sign (underfocus: dark cores), threshold in robust
        noise units, one peak per connected component, then non-maximum suppression within the Fresnel-ring
        radius ~ b sqrt(lambda |df|)."""
        sig_nm = max(p["det_smin_px"] * px, p["det_a"] * np.sqrt(abs(df_um)))
        s1 = sig_nm / px
        s2 = max(p["det_bg_nm"], 4.0 * sig_nm) / px
        g = _bandpass(im.astype(float), s1, s2)
        med = np.median(g)
        z = (g - med) / (np.median(np.abs(g - med)) * 1.4826 + 1e-12)
        z = z if df_um > 0 else -z
        lab, n = ndi.label(z > p["det_k"])
        if n == 0:
            return np.zeros((0, 2))
        cm = np.array(ndi.maximum_position(z, lab, range(1, n + 1)), float)
        rpx = p["det_nms_b"] * np.sqrt(p["lambda_pm"] * 1e-3 * abs(df_um) * 1e3) / px
        if rpx > 0 and len(cm) > 1:
            val = z[cm[:, 0].astype(int), cm[:, 1].astype(int)]
            keep = np.ones(len(cm), bool)
            for i, j in cKDTree(cm).query_pairs(rpx):
                if val[i] >= val[j]:
                    keep[j] = False
                else:
                    keep[i] = False
            cm = cm[keep]
        return cm


    # ----------------------------------------------------------------------------------------------- procedures
    def measure_defocus(m, p, rate, log):
        """Beam-tilt pairs (+-a) and a tilt-0 frame at defocus settings -L and +L. The pair shift is K x true
        defocus, K calibrated from the two settings; the tilt-0 frames give the view shift per defocus.
        Returns (err = true defocus - setting [m] or None, view shift per metre of defocus [nm/m, (x, y)])."""
        f = m.optics.focusing.tem
        dfl = m.optics.deflectors
        t0 = dfl.beam_tilt
        a = p["tilt_mrad"] * 1e-3
        L = min(p["probe_df_um"], p["defocus_limit_um"]) * 1e-6
        n = int(p["reg_px"])
        exp = exposure_for(p, rate, n, p["reg_counts"])
        sets, vs, oks, f0s = [-L, L], [], [], []
        px = None
        try:
            for s in sets:
                f.defocus = float(s)
                im0, px = acquire(m, n, exp)
                dfl.beam_tilt = Point(float(t0.x) + a, float(t0.y))
                imp, _ = acquire(m, n, exp)
                dfl.beam_tilt = Point(float(t0.x) - a, float(t0.y))
                imm, _ = acquire(m, n, exp)
                dfl.beam_tilt = t0
                v, pnr = analyse_small_shift(imp, imm)
                ok = pnr >= p["pnr_min"]
                vs.append(v if ok else np.zeros(2)); oks.append(ok); f0s.append(im0)
                log.setdefault("tilt_pairs", []).append([round(s * 1e6, 1), [round(float(x), 2) for x in v], round(pnr, 1)])
        finally:
            dfl.beam_tilt = t0
        log["px_reg"] = px
        ref = [(s, im) for s, im, ok in zip(sets, f0s, oks) if ok]      # tilt-0 frames with contrast
        k_theory = 2 * a / (px * 1e-9)                                  # px per metre of defocus (2a x df)
        if not any(oks):
            return None, ref
        if all(oks):
            K = (vs[1] - vs[0]) / (sets[1] - sets[0])
            nk = float(np.linalg.norm(K))
            ratio = nk / k_theory
            log["K_ratio"] = round(ratio, 3)
            if nk < 1e-30:
                return None, ref
            if not (p["k_ratio_lo"] <= ratio <= p["k_ratio_hi"]):
                K = K / nk * k_theory
            err = float(np.mean([float(v @ K / (K @ K)) - s for v, s in zip(vs, sets)]))
        else:
            # one setting is near true focus (no contrast): the good pair gives |df| from the theoretical scale,
            # its sign from lying on the far side of the near-focus setting
            i = 0 if oks[0] else 1
            mag = float(np.linalg.norm(vs[i])) / k_theory
            sgn = 1.0 if sets[i] > sets[1 - i] else -1.0
            err = sgn * mag - sets[i]
            log["one_pair"] = True
        log["err_um"] = round(err * 1e6, 2)
        return err, ref


    def measure_view_shift(p, ref, im, s_now, log):
        """View shift per metre of defocus (nm/m, (x, y)) from the tilt-0 reference frames and a frame at the
        current setting s_now: the reference farthest in setting is tried first."""
        for s, r_im in sorted(ref, key=lambda t: -abs(t[0] - s_now)):
            if abs(s - s_now) < 5e-6:
                continue
            r, pnr = analyse_small_shift(r_im, im)
            if pnr >= p["pnr_min"]:
                px = log["px_reg"]
                D = -img_to_spec(r, px, p) / (s_now - s)
                log["D_nm_per_um"] = [round(float(x) * 1e-6, 3) for x in D]
                log["D_pnr"] = round(pnr, 1)
                return D
        log["D_failed"] = True
        return np.zeros(2)


    def choose_setting(p, err):
        """Defocus setting giving the most useful true defocus: |df| near the target, underfocus preferred
        (overfocus Fresnel rings fragment into false detections), within the setting limit."""
        lim = p["defocus_limit_um"]
        T = p["df_target_um"]
        best = None
        for s in np.arange(-lim, lim + 1e-9, 0.25):
            df = s + err * 1e6
            cost = abs(abs(df) - T) + (p["pos_df_penalty_um"] if df > 0 else 0.0)
            if best is None or cost < best[0]:
                best = (cost, float(s))
        return best[1] * 1e-6


    def plan_tiles(p, region, half_nm):
        """Tile centres and owned cells covering the region [x0, y0, x1, y1] (nm) with frames of half-width
        half_nm. Returns (list of (centre, cell [x0, y0, x1, y1])), centre tolerance in nm)."""
        x0, y0, x1, y1 = [float(v) for v in region]
        usable = half_nm - p["edge_margin_nm"]
        ncell = []
        for L in (x1 - x0, y1 - y0):
            k = 1
            while L / (2 * k) > usable - p["tile_overlap_nm"] / 2 and k < 20:
                k += 1
            ncell.append(k)
        nx, ny = ncell
        cw, ch = (x1 - x0) / nx, (y1 - y0) / ny
        slack = usable - max(cw, ch) / 2
        tol = max(p["centre_tol_frac"] * slack, 20.0)
        tiles = []
        for j in range(ny):
            cols = range(nx) if j % 2 == 0 else range(nx - 1, -1, -1)
            for i in cols:
                cell = [x0 + i * cw, y0 + j * ch, x0 + (i + 1) * cw, y0 + (j + 1) * ch]
                tiles.append((np.array([(cell[0] + cell[2]) / 2, (cell[1] + cell[3]) / 2]), cell))
        return tiles, tol


    def navigate(m, p, ctx, target, tol, log):
        """Hop the stage until the true view centre (ctx["pos"], nm, from the registration chain) is within tol
        of target. Each hop is at most hop_um, so consecutive frames overlap; each new frame is registered to the
        previous one with a search window around the shift predicted from the command and the stage gain
        learned so far."""
        st = m.specimen.stage
        n = int(p["reg_px"])
        hop_max = p["hop_um"] * 1e3
        for _ in range(int(p["max_hops"])):
            delta = target - ctx["pos"]
            dist = float(np.linalg.norm(delta))
            if dist <= tol:
                return True
            step = delta if dist <= hop_max else delta * hop_max / dist
            cmd = step / ctx["gain"]
            pos = st.position
            st.absolute_move(StagePosition(x=float(pos.x) + cmd[0] * 1e-9, y=float(pos.y) + cmd[1] * 1e-9))
            im, px = acquire(m, n, ctx["exp_reg"])
            pv = ctx["gain"] * cmd
            pred = -spec_to_img(pv, px, p)
            tol_px = (p["pred_tol_frac"] * float(np.linalg.norm(pv)) + p["pred_tol_nm"]) / px
            s, pnr, ratio = analyse_register(ctx["prev"], im, pred, tol_px)
            if pnr >= p["pnr_min"] or (pnr >= p["reg_pnr_weak"] and ratio >= p["reg_ratio_min"]):
                move = -img_to_spec(s, px, p)
                ctx["gains"].append(float(move @ cmd / max(cmd @ cmd, 1e-9)))
                ctx["gain"] = float(np.clip(np.median(ctx["gains"]), 0.3, 1.5))
            else:
                move = pv
                ctx["bad_reg"] += 1
            log.setdefault("hops", []).append([[round(float(c), 1) for c in cmd], [round(float(c), 1) for c in move],
                                               round(pnr, 1), round(ratio, 2)])
            ctx["pos"] = ctx["pos"] + move
            ctx["prev"] = im
        return float(np.linalg.norm(target - ctx["pos"])) <= tol


    def z_correct(m, p, ctx, err, s_new, dz_total, log):
        """Bring the true defocus into the useful range with stage z (z adds 1:1 to the defocus) and set the
        defocus to s_new. The z move shifts the view sideways (tens of nm per um), but the stage x/y has not moved:
        the bench's stage frame stays with the stage, so the anchor is re-derived afterwards from the start
        reading and the new true defocus; no registration across the z move is needed. Returns the new height
        error (true defocus - setting)."""
        st = m.specimen.stage
        f = m.optics.focusing.tem
        n = int(p["reg_px"])
        f.defocus = float(s_new)
        z0 = float(st.position.z)
        st.absolute_move(StagePosition(z=z0 + float(dz_total)))
        dz_act = float(st.position.z) - z0
        im, px = acquire(m, n, ctx["exp_reg"])
        mu, un = analyse_lighting(im)
        if mu < p["lit_min_counts"] or un < p["uniform_min"]:            # big z moves can move the beam
            rate = setup_light(m, p, log)
            ctx["exp_reg"] = exposure_for(p, rate, n, p["reg_counts"])
            ctx["rate"] = rate
            im, px = acquire(m, n, ctx["exp_reg"])
        ctx["prev"] = im
        log["z_move_um"] = round(dz_act * 1e6, 2)
        return err + dz_act


    def _bin_to(im, n):
        k = im.shape[0] // n
        if k <= 1:
            return im
        return im[:n * k, :n * k].reshape(n, k, n, k).mean(axis=(1, 3))


    # ----------------------------------------------------------------------------------------------- run
    def run(microscope, **params):
        p = {k: v["default"] for k, v in SKILL["parameters"].items()}
        p.update(params)
        m = microscope
        st = m.specimen.stage
        f = m.optics.focusing.tem
        region = [float(v) for v in p.get("region_nm", [0.0, 0.0, 2000.0, 2000.0])]
        log = {}
        pos0 = st.position
        R0 = np.array([float(pos0.x), float(pos0.y)]) * 1e9            # start reading, nm
        set_magnification(m, p, log)
        rate = setup_light(m, p, log)
        err, ref = measure_defocus(m, p, rate, log)
        n_reg, n_cnt = int(p["reg_px"]), int(p["count_px"])
        ctx = {"exp_reg": exposure_for(p, rate, n_reg, p["reg_counts"]), "gain": p["stage_gain0"], "gains": [],
               "bad_reg": 0, "rate": rate}
        s_set = choose_setting(p, err) if err is not None else float(f.defocus)
        need_z = err is not None and abs(s_set + err) > p["df_max_ok_um"] * 1e-6 and len(ref) == 2
        if need_z:
            # view shift per defocus from the two tilt-0 references (both have contrast this far from focus)
            (sa, ima), (sb, imb) = ref
            r, pnr_d = analyse_small_shift(ima, imb)
            px_reg = log["px_reg"]
            D = -img_to_spec(r, px_reg, p) / (sb - sa) if pnr_d >= p["pnr_min"] else np.zeros(2)
            log["D_nm_per_um"] = [round(float(x) * 1e-6, 3) for x in D]
            log["D_pnr"] = round(pnr_d, 1)
            T, L = p["df_target_um"] * 1e-6, p["defocus_limit_um"] * 1e-6
            err_goal = np.sign(err) * (T + L - p["z_margin_um"] * 1e-6)
            s_plan = choose_setting(p, err_goal)
            err = z_correct(m, p, ctx, err, s_plan, err_goal - err, log)
            s_set = s_plan
            df = s_set + err
            ctx["pos"] = R0 + D * df                                    # stage x/y unchanged: re-anchor here
            log["anchor_offset_nm"] = [round(float(x), 1) for x in D * df]
            log["err_after_z_um"] = round(err * 1e6, 2)
        else:
            df = s_set + err if err is not None else -p["df_target_um"] * 1e-6
            f.defocus = float(s_set)
            im, px_reg = acquire(m, n_reg, ctx["exp_reg"])
            log["px_reg"] = px_reg
            D = measure_view_shift(p, ref, im, s_set, log) if err is not None else np.zeros(2)
            ctx["prev"] = im
            ctx["pos"] = R0 + D * df                                    # true view centre (stage frame), nm
            log["anchor_offset_nm"] = [round(float(x), 1) for x in D * df]
        log["setting_um"] = round(s_set * 1e6, 2)
        log["df_um"] = round(df * 1e6, 2)
        exp_cnt = exposure_for(p, ctx["rate"], n_cnt, p["count_counts"])
        half = n_reg * px_reg * p["px_scale"] / 2
        tiles, tol = plan_tiles(p, region, half)
        log["tiles"] = len(tiles)
        log["tol_nm"] = round(tol, 1)
        count = 0
        for centre, cell in tiles:
            navigate(m, p, ctx, centre, tol, log)
            img, px = acquire(m, n_cnt, exp_cnt)
            det = analyse_particles(img, px, df * 1e6, p)
            nc = img.shape[0]
            xy = ctx["pos"] + img_to_spec(det - nc / 2.0, px, p) if len(det) else np.zeros((0, 2))
            inside = ((xy[:, 0] >= cell[0]) & (xy[:, 0] < cell[2]) & (xy[:, 1] >= cell[1]) & (xy[:, 1] < cell[3]))
            count += int(inside.sum())
            log.setdefault("tile_counts", []).append([int(inside.sum()), [round(float(c), 1) for c in ctx["pos"]]])
            ctx["prev"] = _bin_to(img, n_reg)
        log["bad_reg"] = ctx["bad_reg"]
        log["gain"] = round(ctx["gain"], 3)
        return {"count": int(count), "log": log}


    class _Namespace:
        """Attribute access for the helpers find_particles calls."""

    ns = _Namespace()
    ns.SKILL = SKILL
    ns.acquire = acquire
    ns.analyse_register = analyse_register
    ns.analyse_small_shift = analyse_small_shift
    ns.exposure_for = exposure_for
    ns.img_to_spec = img_to_spec
    ns.measure_defocus = measure_defocus
    ns.measure_view_shift = measure_view_shift
    ns.set_magnification = set_magnification
    ns.setup_light = setup_light
    ns.z_correct = z_correct
    ns._bin_to = _bin_to
    return ns
