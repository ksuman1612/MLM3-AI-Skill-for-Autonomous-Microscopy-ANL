"""What the factory knows about each bench task: the README's task row (given to the LLM), the guard rules of the
logging wrapper, and how a result is turned into one quality number. Texts are taken from skill_factory/README.md
and mlm3/skills.py; nothing here is tuned to a seed."""
from __future__ import annotations

# The README's start-state and frame paragraphs (organisers' bench of 17 Dec 2026, MLM3 main e87da64), given to the
# developer with every task row, verbatim.
BENCH_NOTES = (
    "Start state: prepare(m, task, seed) gives the same start for a seed whatever ran before: stage at the seeded x, y "
    "with z = 0 and no tilt, the hidden stage-calibration offset cleared, beam controls (intensity, spot size, beam and "
    "image shift, beam tilt) at the twin's defaults, the seed's column misalignment at the level \"slight\" (the "
    "eucentric-height and C2-aperture tasks with their own larger errors; in the C2-aperture task the beam runs on the "
    "C2 lens axis, so the aperture that stops the beam from moving with the intensity is the centred one), and the "
    "objective focused on the eucentric plane. The defocus readback (optics.focusing.tem.defocus) reads 0 at the start "
    "of every task: as on a real microscope its zero is arbitrary, so it tells nothing about where true focus is; use "
    "it for relative steps only. Positions and regions are in the frame a skill can observe: the stage readout plus "
    "the position in the image. The stage readout is not exact (hidden stage calibration error, magnification-"
    "dependent image offset, as on the real instrument), so the check measures the offset of the true start view from "
    "the readout at the end of prepare and grades positions_nm and region_nm in that frame. In find_particles and "
    "raster_count the stage moves exactly (no backlash, no move-scale error; prepare sets this), so the readout stays "
    "in that frame while a skill searches or tiles. In the other tasks the stage moves as the Talos stage did: a move "
    "shifts the picture only part of the way, with backlash on reversals, so register your images rather than "
    "trusting the readout. Scored on 3 unseen seeds; find_particles and raster_count also on specimens the factory "
    "has not seen.")

COMMON_BLOCK = ("source", "optics.acceleration_voltage", "auto_functions")
APERTURES = ("optics.aperture_mechanisms",)

TASKS = {
    "tem_autofocus": dict(
        row="start (seeded): 0.5-3 um defocus either way (readback 0 at the start), 200 kx, Au on holey carbon. "
            "The skill focuses the "
            "objective. Success: abs(defocus) < 50 nm (true defocus, read by the bench after run returns).",
        params="none (run(microscope) is called without task parameters)",
        returns="any dict, e.g. {\"defocus_m\": value}; the bench reads the microscope state, not the dict",
        block=COMMON_BLOCK + APERTURES, allow_tilt=False,
        # no harness z offset any more: since 17 Dec 2026 prepare puts z = 0, focuses on the eucentric plane, sets
        # the seed's defocus and reads 0 there, so no constant focus value passes (and an offset would be undone)
        perturb_z_um=None,
        metric=("defocus_nm", 50.0)),
    "eucentric_height": dict(
        row="start (seeded): hidden eucentric-height error of 5-15 um, either sign, 100 kx, Au on holey carbon. The skill sets "
            "stage Z to the eucentric height. Success: abs(error) < 0.5 um.",
        params="none",
        returns="any dict; the bench reads the stage state",
        block=COMMON_BLOCK + APERTURES, allow_tilt=True, perturb_z_um=None,
        metric=("end_um", 0.5)),
    "center_c2_aperture": dict(
        row="start (seeded): C2 aperture off centre, 20 kx, Au on holey carbon. The skill centres it (TEM, beam "
            "spread and converged). Success: misalignment metric < 0.01.",
        params="none",
        returns="any dict; the bench reads the aperture state",
        block=COMMON_BLOCK, allow_tilt=False, perturb_z_um=None,
        metric=("end", 0.01)),
    "find_particles": dict(
        row="start (seeded): MgO/Au/ZnO powder on holey carbon, stage at a seeded point, about 20 kx. Parameters "
            "size_nm [min, max] and aspect [min, max] (round particles vs needles). The skill returns "
            "{\"positions_nm\": [[x, y], ...]} of the matching particles within 3 um of the start (a 6 x 6 um square "
            "centred on the start stage position), in the frame described under Start state (nm). Success: F1 >= 0.6, a find "
            "matches a true particle within 0.5 x its equivalent diameter + 5 nm.",
        params="size_nm=[lo, hi] (lo in {10, 20, 40}, hi = 3 lo), aspect=[1.0, 1.6] or [3.0, 50.0]",
        returns="{\"positions_nm\": [[x_nm, y_nm], ...]}",
        block=COMMON_BLOCK + APERTURES, allow_tilt=False, perturb_z_um=None,
        metric=("f1", 0.6)),
    "raster_count": dict(
        row="start (seeded): Au on holey carbon, about 20 kx. Parameter region_nm [x0, y0, x1, y1] (2 x 2 um). The "
            "skill tiles the region with images, stitches and counts the particles. Success: count error <= 15 %.",
        params="region_nm=[x0, y0, x1, y1] in stage coordinates (nm)",
        returns="{\"count\": n}",
        block=COMMON_BLOCK + APERTURES, allow_tilt=False, perturb_z_um=None,
        metric=("relative_error", 0.15)),
}


def quality(task, details):
    """Per-seed closeness to success in [0, 1] (1 = at or beyond the threshold), for progress decisions."""
    key, thr = TASKS[task]["metric"]
    v = details.get(key)
    if v is None:
        return 0.0
    if key == "f1":
        return min(1.0, float(v) / thr)
    return min(1.0, thr / max(abs(float(v)), 1e-12))


def error_fraction(task, details):
    """How much of the allowed error a seed used: 0 = perfect, 1 = exactly at the threshold, > 1 = failed.
    Used by tuning so that a faster setting cannot spend the whole accuracy margin on the development seeds."""
    key, thr = TASKS[task]["metric"]
    v = details.get(key)
    if v is None:
        return float("inf")
    if key == "f1":
        return thr / max(float(v), 1e-12)
    return abs(float(v)) / thr
