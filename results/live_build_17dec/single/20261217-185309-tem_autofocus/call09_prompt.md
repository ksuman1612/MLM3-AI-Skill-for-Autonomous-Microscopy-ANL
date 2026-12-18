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
  The camera clips at 8000 counts per native pixel times binning squared (binning = 4096 / size); exposure 0.001 to 10 s.
- focus: m.optics.focusing.tem.defocus (m, read and write). The reading is the lens setting, not the true defocus:
  the two differ by an unknown offset of several um that depends on the specimen height, so only changes of it carry meaning.
- stage: m.specimen.stage.position (.x .y .z in m, .a .b in rad); m.specimen.stage.absolute_move(StagePosition(x=, y=, z=, a=))
  with any subset of axes; m.specimen.stage.relative_move(StagePosition(...)) moves by an offset. Alpha tilt is limited to +-70 degrees.
- magnification: v = list(m.optics.magnification.available_values); m.optics.magnification.value = v[i]; v[i].nominal is the
  number; v[i].objective_lens_mode is "LM" in the low-magnification range. The field of view is about 3.0 um at 20 kx, 1.2 um at 50 kx, 0.6 um at 98 kx and 0.31 um at 190 kx.
- high tension: m.optics.acceleration_voltage.value (V).
- illumination, all read and write: m.optics.spot_size_index (1 = largest beam current); m.optics.intensity (C2 lens, 0 to 1; changes the size of the beam on the specimen);
  m.optics.deflectors.beam_shift = Point(x, y) (m, start offsets of order 1 um);
  m.optics.stigmators.condenser_stigmator = Point(x, y) (no unit, start errors of order 0.1 to 1);
  m.optics.aperture_mechanisms.C2.position = Point(x, y) (m, start errors of order 10 um; the reading at the start is not the error).
  Read a Point with .x and .y.
- objective stigmator: m.optics.stigmators.objective_stigmator (Point(x, y), read and write). About 6000 to 7000 nm of two-fold astigmatism
  per unit, with a response matrix that is not diagonal; steps of 0.01 are large.
- from about 125 kx, pictures are computed from the specimen's atoms: about 1 s for 512 px at 410 kx, 7 to 15 s from 660 kx.
- coordinates: specimen coordinates in nm are stage coordinates (1e9 * stage.position.x, .y). The image axes may be flipped or rotated
  against them, and the angle can change with magnification. In find_particles and raster_count
  x and y moves are exact. In the other tasks a move really travels only about 0.7 to 1.05 of the command, with backlash, and the
  reading does not show it: move as little as possible and measure real travel from the overlap of images. Nanoparticles are almost invisible in focus at 20 kx; they show at about 50 kx with about 1 um of defocus.

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

# Lessons from earlier runs
Measurements of your own override them.

# General lessons

Sources: S = Suman's C2 factory, T = Tugba's raster count work, JB = Justin's eucentric height work, J = our own factory runs. Measured on the twin. True positions were used
only in development.

## Time and pictures
- Run time is almost only the number of pictures. A lens or aperture change costs well under 0.1 s. Exposure time costs almost nothing. 128 and 256 px
  come back as 512 px in the same time, 1024 px and more is slower. (S, J)
- Every picture must bring new information. One skill went from 11 to 5 pictures and one from 12 to 2, with every start still passing. (S)
- Build in what is the same on every start (lens crossover, response of a control) as a default, check it cheaply, and keep the full
  measurement as a fallback. (S)

## Measuring
- Measure the response of a control, with its sign, at run time, or start from a logged default and recalibrate when progress is poor. (S, J)
- One setting cannot separate the misalignment of the start from the quantity you want. Use two settings. (S)
- The same order of settings every time turns drift and lens history into a constant error. Approach each lens setting from the same side. (S)
- If the error stops shrinking from version to version, suspect the measurement (order, drift, clipped beam) before the control loop. (S)
- Turn the tolerance into your own units. A last step without a check is fine if the expected error is below half the tolerance. (S)

## Pictures
- Do not assume a normal start: the view may be empty, and the beam may be off centre, stretched or smaller than the picture. (J)
- The edge of the beam is not specimen detail. Use only the evenly lit area to measure the specimen. (J)
- An empty view (hole, vacuum) holds only shot noise: std / mean is about 1 / sqrt(mean counts). Test this before you fit anything. (T, J)
- Finding the lit area: smooth a little, background from the darkest 1 %, threshold at 15 to 20 % of the plateau, keep the largest region, fill
  holes. Reject it when it touches the border or fills the view. (S)
- Near crossover only a disc is lit; everything in the black corners is noise. Spread the beam, compare the corners with the centre, and set the exposure
  from the measured brightness. (T)
- Thresholds must follow the noise of the image (robust noise, MAD): about 5 sigma for a peak, 2.5 sigma for its region. Fixed contrast floors found
  55 % of the particles where noise-based ones found 98 %. (T)
- Small particles are almost invisible in focus. About 1 to 2 um of defocus makes them clear at 20 to 50 kx, about 16 um at 8.3 kx. (T, J)

## State of the microscope
- Other skills run before and after yours. Put back every setting you changed, except the one the task asks you to correct. A lens left changed by one skill
  made the next one fail. (J)
- If you cannot verify the result, put the microscope back and return "verified": False. (J)
- The defocus reading is 0 at every start and says nothing about the true focus. Use it only for relative steps. (rules of 17 Dec 2026)
- x and y moves are exact in find_particles and raster_count. In the other tasks the view moves only part of the way and the reading does not show it. (rules of
  17 Dec 2026)

# Autofocus
- Works: fit the rings of the power spectrum (Thon rings) at two or three known defocus steps, then go straight to focus; about 6 pictures. A sweep over many focus
  values also works but needs far more.
- A fit to pure noise can look acceptable. Most failures came from views over a hole. Test for an empty view first and move to specimen.
- SrTiO3, Si3N4 and steel still fail (0/3 starts each). Measured: the start view is empty, and the first material met from one start was
  32, 10 and 15 um away. Being on the material is not enough: placed there, the skill focused in 1 of 5 runs, cause unknown.
- Searches for material that failed on SrTiO3: one took the edge of its own beam for material, one ran out of time on a slow first
  image, one moved the stage in the wrong direction.

# Your experiment e01
```python
import time
import numpy as np
from scipy.ndimage import gaussian_filter1d
from autoscript_tem_microscope_client.enumerations import CameraType

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Experiment: ring profiles against defocus steps", "parameters": {}}


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def profile(img, px_nm, nb):
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    p = np.abs(np.fft.fftshift(np.fft.fft2(a))) ** 2
    f = np.fft.fftshift(np.fft.fftfreq(n, px_nm))
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * nb).astype(int)
    ok = idx < nb
    s = np.bincount(idx[ok], weights=p[ok], minlength=nb)
    c = np.bincount(idx[ok], minlength=nb)
    return (np.arange(nb) + 0.5) / nb * kmax2, s / np.maximum(c, 1)


def fit(k2, p, lam):
    y = np.log(p + 1e-9)
    y = y - gaussian_filter1d(y, len(y) / 12.0)
    use = np.arange(len(y)) >= max(2, len(y) // 25)
    grid = np.arange(300.0, 9000.0, 20.0)
    sc = []
    for d in grid:
        t = -np.cos(2 * np.pi * lam * d * k2)
        t = t - gaussian_filter1d(t, len(y) / 12.0)
        a = y[use] - y[use].mean()
        b = t[use] - t[use].mean()
        sc.append(float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-12)))
    sc = np.array(sc)
    i = int(np.argmax(sc))
    far = np.abs(grid - grid[i]) > 300
    j = int(np.argmax(np.where(far, sc, -9)))
    return [float(grid[i]), round(float(sc[i]), 3), float(grid[j]), round(float(sc[j]), 3)]


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    d0 = foc.defocus
    volts = float(m.optics.acceleration_voltage.value)
    lam = wavelength_nm(volts)
    out = {"volts": volts, "d0": float(d0), "images": []}
    plan = [(0.0, 512, 1.0), (1.0, 512, 1.0), (3.0, 512, 1.0), (-1.0, 512, 1.0),
            (-3.0, 512, 1.0), (0.0, 512, 1.0), (0.0, 1024, 1.0), (3.0, 1024, 1.0)]
    try:
        for off, size, expo in plan:
            foc.defocus = d0 + off * 1e-6
            t = time.time()
            r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, expo)
            dt = time.time() - t
            a = np.asarray(r.data, dtype=float)
            px = float(r.metadata.binary_result.pixel_size.x) * 1e9
            k2, p = profile(a, px, 256)
            f = fit(k2, p, lam)
            nb = 64 if size == 512 else 96
            _, q = profile(a, px, nb)
            lg = np.log10(q + 1e-9)
            out["images"].append({
                "off_um": off, "size": size, "t": round(dt, 2), "px_nm": round(px, 4),
                "mean": round(float(a.mean()), 1), "std": round(float(a.std()), 1),
                "max": float(a.max()), "min": float(a.min()),
                "fit": f, "top": round(float(lg.max()), 2),
                "lp": " ".join(str(int(round(100 * (v - lg.min())))) for v in lg)})
    finally:
        foc.defocus = d0
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 6.4 s, score 0.000
seed 1: FAIL, 6.6 s, 8 images, check {"defocus_nm": 854.3975731522496}
seed 2: FAIL, 6.2 s, 8 images, check {"defocus_nm": -2541.5965242631864}

--- seed 1 (FAIL): start {'defocus_nm': 854.3927756432531}
returned: {"volts": 300000.0, "d0": 0.0, "images": [{"off_um": 0.0, "size": 512, "t": 0.62, "px_nm": 0.6087, "mean": 57889.0, "std": 2724.2, "max": 85649.0, "min": 32821.0, "fit": [880.0, 0.547, 1800.0, 0.499], "top": 11.84, "lp": "73 95 103 101 89 93 107 115 121 121 126 126 129 131 130 128 126 126 128 129 129 128 128 132 123 119 120 121 115 116 112 110 103 98 99 96 90 88 82 82 75 73 66 58 53 50 40 35 30 23 19 11 9 6 5 4 0 1 9 8 8 12 18 18"}, {"off_um": 1.0, "size": 512, "t": 0.47, "px_nm": 0.6087, "mean": 58897.0, "std": 3106.6, "max": 114013.0, "min": 26373.0, "fit": [1860.0, 0.809, 3700.0, 0.34], "top": 12.14, "lp": "166 179 178 170 151 144 154 161 170 167 172 169 169 169 163 156 149 139 131 122 109 92 74 51 22 2 4 29 47 70 82 91 98 104 110 114 113 115 114 116 112 109 104 95 89 80 66 56 40 22 8 0 4 12 22 36 51 57 62 70 74 79 82 84"}, {"off_um": 3.0, "size": 512, "t": 0.46, "px_nm": 0.6087, "mean": 61008.9, "std": 4533.5, "max": 258916.0, "min": 20811.0, "fit": [3880.0, 0.889, 7740.0, 0.294], "top": 12.9, "lp": "239 248 242 233 212 191 178 167 159 135 109 73 59 85 113 128 139 144 148 143 135 119 96 64 17 15 62 91 108 119 123 122 114 100 84 57 18 0 26 58 80 96 103 101 100 93 75 58 30 11 15 33 53 71 77 82 80 79 64 52 38 21 17 23"}, {"off_um": -1.0, "size": 512, "t": 0.49, "px_nm": 0.6087, "mean": 56894.7, "std": 1151.3, "max": 66457.0, "min": 48969.0, "fit": [420.0, 0.334, 780.0, 0.294], "top": 10.81, "lp": "37 19 17 6 1 0 7 6 11 8 12 15 14 19 20 23 28 18 22 28 26 26 28 32 30 28 33 37 32 36 37 36 33 39 38 39 39 41 41 42 44 46 45 43 44 46 43 47 47 46 48 47 46 47 47 48 48 49 45 47 45 48 48 46"}, {"off_um": -3.0, "size": 512, "t": 0.51, "px_nm": 0.6087, "mean": 55003.7, "std": 2942.7, "max": 99327.0, "min": 24042.0, "fit": [2160.0, 0.859, 4320.0, 0.248], "top": 12.07, "lp": "178 180 178 154 145 163 174 174 178 174 178 173 169 164 157 147 134 122 107 85 58 27 9 26 50 69 89 102 109 119 122 127 123 123 125 122 113 107 98 90 72 57 40 13 0 1 17 37 53 66 75 77 88 91 94 94 91 90 83 77 70 63 51 40"}, {"off_um": 0.0, "size": 512, "t": 0.47, "px_nm": 0.6087, "mean": 57892.3, "std": 2541.6, "max": 88326.0, "min": 34054.0, "fit": [880.0, 0.633, 1800.0, 0.431], "top": 11.81, "lp": "70 87 89 82 65 66 82 92 99 99 106 106 114 118 118 117 117 118 121 123 123 123 123 128 119 115 117 118 112 114 109 107 100 97 97 93 87 85 79 78 72 70 64 55 50 49 36 31 26 20 17 7 7 4 0 3 0 0 7 7 8 12 18 19"}, {"off_um": 0.0, "size": 1024, "t": 1.68, "px_nm": 0.3044, "mean": 14472.0, "std": 1260.7, "max": 25528.0, "min": 6703.0, "fit": [860.0, 0.886, 1720.0, 0.268], "top": 12.09, "lp": "124 129 143 161 169 176 176 182 187 182 184 181 173 169 161 152 137 118 92 59 20 21 57 91 115 129 144 152 158 161 165 162 160 156 148 142 128 114 94 70 37 5 12 43 71 88 105 115 119 123 130 128 128 128 120 113 102 90 74 55 34 14 0 13 30 46 62 73 80 86 90 90 95 90 88 80 77 70 58 47 34 26 13 14 15 21 30 40 50 55 61 64 67 68 65 63"}, {"off_um": 3.0, "size": 1024, "t": 1.46, "px_nm": 0.3044, "mean": 15229.4, "std": 1622.4, "max": 84921.0, "min": 4468.0, "fit": [3860.0, 0.908, 7720.0, 0.259], "top": 12.93, "lp": "261 256 218 182 109 154 181 178 134 69 147 173 156 95 90 155 168 142 59 112 158 158 116 46 130 155 146 85 71 136 153 126 48 94 138 142 100 34 109 138 127 70 51 116 131 105 33 69 110 112 77 15 82 110 97 49 29 85 97 76 15 46 83 85 53 5 55 81 72 28 14 61 75 53 7 25 63 65 35 3 36 59 51 19 8 41 53 37 5 17 44 47 28 0 22 44"}]}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 854.397, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57889.0, "contrast": 0.0471}
  {"defocus_nm": 1860.384, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.05, 1.8], "mean": 58897.0, "contrast": 0.0527}
  {"defocus_nm": 3860.386, "size": 512, "lens_nm": 3000, "stage_xy_um": [0.05, 1.8], "mean": 61008.9, "contrast": 0.0743}
  {"defocus_nm": -145.606, "size": 512, "lens_nm": -1000, "stage_xy_um": [0.05, 1.8], "mean": 56894.7, "contrast": 0.0202}
  {"defocus_nm": -2145.605, "size": 512, "lens_nm": -3000, "stage_xy_um": [0.05, 1.8], "mean": 55003.7, "contrast": 0.0535}
  {"defocus_nm": 860.385, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57892.3, "contrast": 0.0439}
  {"defocus_nm": 860.393, "size": 1024, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 14472.0, "contrast": 0.0871}
  {"defocus_nm": 3860.402, "size": 1024, "lens_nm": 3000, "stage_xy_um": [0.05, 1.8], "mean": 15229.4, "contrast": 0.1065}

--- seed 2 (FAIL): start {'defocus_nm': -2541.565747385725}
returned: {"volts": 300000.0, "d0": 0.0, "images": [{"off_um": 0.0, "size": 512, "t": 0.5, "px_nm": 0.6087, "mean": 54628.2, "std": 3479.4, "max": 108135.0, "min": 19024.0, "fit": [2540.0, 0.896, 5080.0, 0.354], "top": 12.32, "lp": "184 196 183 158 171 186 184 180 184 178 178 168 161 154 140 117 91 56 20 24 55 82 101 116 125 132 134 138 134 131 129 122 108 92 73 52 30 2 0 24 46 69 81 92 97 102 106 109 105 99 89 81 68 50 33 16 2 6 22 40 50 63 72 78"}, {"off_um": 1.0, "size": 512, "t": 0.57, "px_nm": 0.6087, "mean": 55561.3, "std": 3095.5, "max": 96971.0, "min": 25577.0, "fit": [1520.0, 0.781, 3080.0, 0.396], "top": 12.06, "lp": "148 157 146 121 129 148 153 153 162 161 167 165 167 169 169 164 164 160 154 151 145 137 130 121 109 97 84 72 50 27 10 0 7 19 37 53 72 78 86 95 98 103 106 107 105 106 108 109 107 103 95 92 91 82 76 75 61 56 45 38 30 22 20 19"}, {"off_um": 3.0, "size": 512, "t": 0.52, "px_nm": 0.6087, "mean": 57481.0, "std": 2432.1, "max": 75340.0, "min": 37147.0, "fit": [740.0, 0.406, 1440.0, 0.333], "top": 11.58, "lp": "0 21 22 8 0 12 23 24 35 35 42 44 46 49 52 52 55 59 62 63 63 65 67 69 71 70 69 71 70 70 71 74 69 67 68 67 71 70 67 69 68 67 65 66 62 61 61 64 60 57 56 54 52 51 48 53 49 50 45 43 42 39 41 38"}, {"off_um": -1.0, "size": 512, "t": 0.49, "px_nm": 0.6087, "mean": 53731.9, "std": 3782.0, "max": 110864.0, "min": 14684.0, "fit": [3540.0, 0.917, 7060.0, 0.246], "top": 12.55, "lp": "210 222 207 181 198 207 197 185 182 167 150 124 100 74 70 96 125 139 148 155 154 148 139 125 104 69 28 9 46 79 103 118 121 123 123 117 111 94 66 37 0 12 44 73 84 96 104 108 103 96 83 66 47 27 22 32 48 67 75 80 83 81 79 72"}, {"off_um": -3.0, "size": 512, "t": 0.53, "px_nm": 0.6087, "mean": 51993.2, "std": 4221.9, "max": 120972.0, "min": 5597.0, "fit": [5540.0, 0.934, 5220.0, 0.187], "top": 12.81, "lp": "235 244 217 200 213 200 166 129 102 108 140 154 162 161 149 122 77 27 75 116 134 140 136 120 88 32 22 75 105 118 124 118 96 57 3 24 74 96 104 108 95 76 37 0 33 66 87 96 92 78 52 14 4 33 62 81 81 75 60 33 13 17 41 57"}, {"off_um": 0.0, "size": 512, "t": 0.55, "px_nm": 0.6087, "mean": 54636.2, "std": 3471.1, "max": 109053.0, "min": 20007.0, "fit": [2540.0, 0.896, 5080.0, 0.352], "top": 12.31, "lp": "182 193 181 155 168 184 182 178 182 176 175 166 160 152 138 115 91 55 18 22 51 80 98 113 121 129 132 136 132 129 127 120 106 92 75 53 30 0 1 21 43 64 79 90 94 100 105 106 103 98 88 79 67 50 33 18 2 3 21 37 47 60 71 76"}, {"off_um": 0.0, "size": 1024, "t": 1.3, "px_nm": 0.3044, "mean": 13646.2, "std": 1457.8, "max": 28580.0, "min": 4007.0, "fit": [2520.0, 0.904, 5060.0, 0.283], "top": 12.48, "lp": "197 196 216 214 197 167 98 75 140 168 179 172 144 90 48 121 156 170 167 143 94 30 104 146 163 163 141 98 26 89 136 152 154 137 98 24 72 122 144 147 133 98 29 53 105 129 133 119 86 31 31 85 112 119 109 82 30 14 66 94 104 98 74 29 1 50 80 90 86 69 31 0 36 66 80 79 63 33 0 20 54 70 70 57 30 1 11 42 59 63 54 32 6 9 32 50"}, {"off_um": 3.0, "size": 1024, "t": 1.21, "px_nm": 0.3044, "mean": 14371.1, "std": 1358.4, "max": 23159.0, "min": 7187.0, "fit": [480.0, 0.798, 940.0, 0.407], "top": 12.08, "lp": "79 82 106 122 131 139 146 153 159 163 168 172 171 177 180 182 182 184 184 180 181 182 176 173 171 169 161 156 150 141 132 119 110 96 80 61 38 16 0 10 31 51 65 81 90 100 108 111 116 122 126 126 128 130 129 130 129 126 123 121 118 116 110 107 100 95 90 82 74 68 58 48 39 27 17 11 4 6 6 12 25 31 37 44 49 56 61 63 67 69 71 76 76 76 74 76"}]}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2541.561, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54628.2, "contrast": 0.0637}
  {"defocus_nm": -1535.559, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.81], "mean": 55561.3, "contrast": 0.0557}
  {"defocus_nm": 464.431, "size": 512, "lens_nm": 3000, "stage_xy_um": [-0.95, -0.81], "mean": 57481.0, "contrast": 0.0423}
  {"defocus_nm": -3541.568, "size": 512, "lens_nm": -1000, "stage_xy_um": [-0.95, -0.81], "mean": 53731.9, "contrast": 0.0704}
  {"defocus_nm": -5541.572, "size": 512, "lens_nm": -3000, "stage_xy_um": [-0.95, -0.81], "mean": 51993.2, "contrast": 0.0812}
  {"defocus_nm": -2535.583, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54636.2, "contrast": 0.0635}
  {"defocus_nm": -2535.597, "size": 1024, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 13646.2, "contrast": 0.1068}
  {"defocus_nm": 464.408, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-0.95, -0.81], "mean": 14371.1, "contrast": 0.0945}

# Your experiment e03
```python
import time
import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Experiment: low magnification overview, axes, beam coverage",
         "parameters": {}}

CHARS = "0123456789abcdefghijklmnopqrstuvwxyz"


def thumb(a, n=12):
    s = min(a.shape) // n
    b = a[:n * s, :n * s].reshape(n, s, n, s).mean(axis=(1, 3))
    top = max(float(b.max()), 1e-9)
    q = np.clip(b / top * 35, 0, 35).astype(int)
    return "/".join("".join(CHARS[v] for v in row) for row in q)


def shift_px(a, b):
    """Displacement (row, col) of the content of b relative to a."""
    n = min(a.shape)
    w = np.outer(np.hanning(n), np.hanning(n))

    def prep(u):
        u = gaussian_filter(u[:n, :n], 1.5)
        u = u / max(float(u.mean()), 1e-9)
        u = u - gaussian_filter(u, n / 10.0)
        return np.fft.fft2((u - u.mean()) * w)

    c = np.real(np.fft.ifft2(prep(b) * np.conj(prep(a))))
    i, j = np.unravel_index(int(np.argmax(c)), c.shape)
    peak = float((c.max() - c.mean()) / (c.std() + 1e-12))
    i = int(i) - n if i > n // 2 else int(i)
    j = int(j) - n if j > n // 2 else int(j)
    return [i, j, round(peak, 1)]


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    mag = m.optics.magnification
    foc = m.optics.focusing.tem
    mag0 = mag.value
    d0 = float(foc.defocus)
    int0 = float(m.optics.intensity)
    spot0 = int(m.optics.spot_size_index)
    p = m.specimen.stage.position
    x0, y0 = float(p.x), float(p.y)
    vals = list(mag.available_values)
    noms = np.array([float(v.nominal) for v in vals])
    modes = [str(v.objective_lens_mode) for v in vals]
    out = {"mags": " ".join("%g%s" % (n, "L" if "LM" in s.upper() else "")
                            for n, s in zip(noms, modes)),
           "int0": int0, "spot0": spot0, "images": []}
    ref = {"px": None}

    def raw(expo):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, expo)
        a = np.asarray(r.data, dtype=float)
        px = float(r.metadata.binary_result.pixel_size.x) * 1e9
        return a, px, time.time() - t

    def shoot(tag, expo, show=True):
        """Image with exposure and, if needed, spot size adapted to the camera."""
        for _ in range(4):
            a, px, dt = raw(expo)
            hi = float(np.percentile(a, 99))
            if hi > 400000:
                if expo <= 0.00101:
                    s = int(m.optics.spot_size_index)
                    if s >= 9:
                        break
                    m.optics.spot_size_index = min(9, s + 3)
                else:
                    expo = max(0.001, expo * 0.1)
            elif hi < 3000 and expo < 5:
                expo = min(5.0, expo * 30000.0 / max(hi, 10.0))
            else:
                break
        mean = float(a.mean())
        hp = a - gaussian_filter(a, 20)
        rec = {"tag": tag, "t": round(dt, 2), "px": round(px, 3),
               "ex": round(expo, 4), "spot": int(m.optics.spot_size_index),
               "mean": round(mean), "p1": round(float(np.percentile(a, 1))),
               "p99": round(hi),
               "nz": round(float(hp.std()) / np.sqrt(max(mean, 1.0)), 2),
               "lit": round(float((a > 0.2 * hi).mean()), 2),
               "dI": round(float(m.optics.intensity) - int0, 4),
               "df": round((float(foc.defocus) - d0) * 1e9)}
        if show:
            rec["im"] = thumb(a)
        out["images"].append(rec)
        return a, px, expo

    def guess(px):
        return float(np.clip((ref["px"] / px) ** 2, 0.001, 1.0))

    try:
        a, px, _ = shoot("start", 1.0, False)
        ref["px"] = px
        nom0 = 200000.0
        picks = []
        for target in (50000, 20000, 10000, 5000, 3000, 1500, 600):
            i = int(np.argmin(np.abs(np.log(noms / target))))
            if i not in picks:
                picks.append(i)
        done = {}
        for i in picks:
            if time.time() - t0 > 24:
                break
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            a, px, ex = shoot("m%g" % noms[i], guess(px * nom0 / noms[i])
                              if i == picks[0] else guess(px * last / noms[i]))
            last = float(noms[i])
            done[i] = (px, ex)

        # image axes against stage axes at two low magnifications
        out["moves"] = []
        for target in (5000, 1500):
            if time.time() - t0 > 38 or not done:
                break
            i = min(done, key=lambda k: abs(np.log(noms[k] / target)))
            px, ex = done[i]
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            step = 0.12 * 512 * px * 1e-9
            base, px, ex = shoot("base%g" % noms[i], ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step, y=y0))
            ax, _, ex = shoot("x+", ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step, y=y0 + step))
            ay, _, ex = shoot("y+", ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            out["moves"].append({"mag": float(noms[i]), "step_px": round(0.12 * 512, 1),
                                 "x_rc": shift_px(base, ax), "y_rc": shift_px(ax, ay)})

        # beam size against the C2 lens at a low magnification
        if done:
            i = min(done, key=lambda k: abs(np.log(noms[k] / 3000)))
            px, ex = done[i]
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            for di in (-0.05, 0.05, 0.15):
                if time.time() - t0 > 48:
                    break
                m.optics.intensity = float(np.clip(int0 + di, 0.0, 1.0))
                shoot("int", ex)
    except Exception as exc:
        out["error"] = repr(exc)[:300]
    finally:
        m.optics.intensity = int0
        m.optics.spot_size_index = spot0
        mag.value = mag0
        m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
        foc.defocus = d0
    try:
        shoot("end", 1.0, False)
    except Exception as exc:
        out["end_error"] = repr(exc)[:200]
    out["time_s"] = round(time.time() - t0, 1)
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 23.9 s, score 0.000
seed 1: FAIL, 23.5 s, 16 images, check {"defocus_nm": 860.4724540466676}
seed 2: FAIL, 24.2 s, 16 images, check {"defocus_nm": -2541.593926934039}

--- seed 1 (FAIL): start {'defocus_nm': 860.4021951925082}
returned: {"mags": "8300 11000 14000 17500 21500 28500 36000 46000 59000 74000 94000 120000 150000 190000 245000 320000 410000 530000 660000 830000 1.05e+06 1.35e+06 1.7e+06 2.1e+06 2.7e+06 2.95e+06 2.3e+06 1.8e+06 1.45e+06 1.15e+06 870000 690000 540000 420000 340000 275000 215000 160000 125000 98000 77000 62000 50000 20000 15000 7300", "int0": 0.457138, "spot0": 3, "images": [{"tag": "start", "t": 1.97, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 57893, "p1": 51798, "p99": 64257, "nz": 11.34, "lit": 1.0, "dI": 0.0, "df": 0}, {"tag": "m50000", "t": 1.1, "px": 2.307, "ex": 0.0625, "spot": 3, "mean": 36387, "p1": 0, "p99": 53194, "nz": 41.26, "lit": 0.71, "dI": 0.0, "df": 0, "im": "0002goqma000/00cxyyyyyo10/0dyyyyyyyyl0/4xyyyyyyyyy4/jyyyyyyyyyye/syyyyyyyyyyh/wyyyyyyyyyye/tyyyyyyyyyy5/kyyyyyyyyyo0/5xyyyyyyyv40/0axyyyyzt500/004ksupe1000"}, {"tag": "m20000", "t": 1.38, "px": 5.872, "ex": 0.0111, "spot": 3, "mean": 6482, "p1": 0, "p99": 60709, "nz": 69.87, "lit": 0.11, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000003500000/0000gyyn0000/0004yzyy5000/0008yyyy4000/0001tyyj0000/00001b700000/000000000000/000000000000/000000000000"}, {"tag": "m11000", "t": 1.1, "px": 10.819, "ex": 0.0033, "spot": 3, "mean": 1894, "p1": 0, "p99": 59574, "nz": 95.81, "lit": 0.03, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000001200000/00001vy40000/00004zy40000/000007500000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "m7300", "t": 1.27, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54014, "nz": 114.48, "lit": 0.02, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000mu00000/00000xz00000/000000000000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "base7300", "t": 0.97, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54002, "nz": 114.48, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 0.97, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 53978, "nz": 114.45, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.01, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54002, "nz": 114.49, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "base7300", "t": 1.18, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 814, "p1": 0, "p99": 53985, "nz": 114.45, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 1.23, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 53995, "nz": 114.5, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.03, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54027, "nz": 114.53, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "int", "t": 1.32, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 813, "p1": 0, "p99": 5117, "nz": 17.98, "lit": 0.17, "dI": -0.05, "df": 0, "im": "000000000000/000000000000/000000000000/00008npd0000/0007yyyye000/000myyyzs000/000oyyyyr000/000cyyyyd000/0000essd0000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.47, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 814, "p1": 0, "p99": 30110, "nz": 71.3, "lit": 0.03, "dI": 0.05, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000ts10000/00001wz30000/000003500000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.01, "px": 15.838, "ex": 0.0248, "spot": 3, "mean": 14415, "p1": 0, "p99": 27348, "nz": 31.04, "lit": 0.55, "dI": 0.15, "df": 0, "im": "000000000000/0008mtsl6000/00hyyyyyye00/0byyyyyyyy80/0ryyyyyyyyq0/1yyyyyyyyyy1/1yyyyyyyyyy2/0uyyyyyyyzw0/0gyyyyyyyyj0/00qyyyyyyt20/001jxyyym200/000017820000"}, {"tag": "end", "t": 0.97, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 57850, "p1": 52301, "p99": 63573, "nz": 10.18, "lit": 1.0, "dI": 0.0, "df": 0}], "moves": [{"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.2], "y_rc": [0, 0, 13.2]}, {"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.2], "y_rc": [0, 0, 13.2]}], "time_s": 24.5}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 860.404, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57893.0, "contrast": 0.0471}
  {"defocus_nm": 860.412, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 36387.4, "contrast": 0.6459}
  {"defocus_nm": 860.429, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 6482.4, "contrast": 2.8404}
  {"defocus_nm": 860.41, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 1894.4, "contrast": 5.4038}
  {"defocus_nm": 860.413, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 815.1, "contrast": 7.8973}
  {"defocus_nm": 860.416, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 814.8, "contrast": 7.898}
  {"defocus_nm": 860.426, "size": 512, "lens_nm": 0, "stage_xy_um": [1.02, 1.8], "mean": 814.5, "contrast": 7.8969}
  {"defocus_nm": 860.42, "size": 512, "lens_nm": 0, "stage_xy_um": [1.02, 2.77], "mean": 814.7, "contrast": 7.8972}
  {"defocus_nm": 860.427, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 814.4, "contrast": 7.8974}
  {"defocus_nm": 860.435, "size": 512, "lens_nm": 0, "stage_xy_um": [1.01, 1.8], "mean": 814.6, "contrast": 7.8973}
  {"defocus_nm": 860.432, "size": 512, "lens_nm": 0, "stage_xy_um": [1.02, 2.76], "mean": 815.0, "contrast": 7.897}
  {"defocus_nm": 860.444, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 813.3, "contrast": 2.208}
  {"defocus_nm": 860.437, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 814.1, "contrast": 5.8643}
  {"defocus_nm": 860.451, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 812.0, "contrast": 0.9091}
  {"defocus_nm": 860.465, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 14415.2, "contrast": 0.9087}
  {"defocus_nm": 860.471, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57850.1, "contrast": 0.0423}

--- seed 2 (FAIL): start {'defocus_nm': -2541.568773219967}
returned: {"mags": "8300 11000 14000 17500 21500 28500 36000 46000 59000 74000 94000 120000 150000 190000 245000 320000 410000 530000 660000 830000 1.05e+06 1.35e+06 1.7e+06 2.1e+06 2.7e+06 2.95e+06 2.3e+06 1.8e+06 1.45e+06 1.15e+06 870000 690000 540000 420000 340000 275000 215000 160000 125000 98000 77000 62000 50000 20000 15000 7300", "int0": 0.457138, "spot0": 3, "images": [{"tag": "start", "t": 0.79, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 54657, "p1": 46754, "p99": 63212, "nz": 16.43, "lit": 1.0, "dI": 0.0, "df": 0}, {"tag": "m50000", "t": 1.17, "px": 2.307, "ex": 0.0625, "spot": 3, "mean": 35952, "p1": 0, "p99": 50414, "nz": 37.38, "lit": 0.74, "dI": 0.0, "df": 0, "im": "0002djib1000/00bwyyyyva00/09yyyyyyyyc0/0uyyyyyyyyx4/8yyyyyyyyyyj/fyyyyyyyyyzu/fyyyyyyyyyyy/byyyyyyyyyyy/2xyyyyyyyyyt/0iyyyyyyyyyg/01ryyyyyyyt1/002nyyyyyr30"}, {"tag": "m20000", "t": 1.08, "px": 5.872, "ex": 0.0111, "spot": 3, "mean": 6482, "p1": 0, "p99": 57366, "nz": 66.89, "lit": 0.12, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000002200000/0000eyyi0000/0001xyyy8000/0001yzyye000/0000nyyy5000/00001gm90000/000000000000/000000000000/000000000000"}, {"tag": "m11000", "t": 1.13, "px": 10.819, "ex": 0.0033, "spot": 3, "mean": 1894, "p1": 0, "p99": 56258, "nz": 91.61, "lit": 0.04, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000001100000/00000uw40000/00001xza0000/000008e00000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "m7300", "t": 1.65, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51088, "nz": 109.31, "lit": 0.02, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000fl00000/00000nz00000/000000000000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "base7300", "t": 1.21, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51075, "nz": 109.31, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 1.86, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51100, "nz": 109.32, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.6, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51074, "nz": 109.32, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "base7300", "t": 1.35, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51077, "nz": 109.3, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 1.34, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51075, "nz": 109.32, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.19, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51047, "nz": 109.29, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "int", "t": 1.44, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 813, "p1": 0, "p99": 5033, "nz": 17.72, "lit": 0.17, "dI": -0.05, "df": 0, "im": "000000000000/000000000000/000000000000/00007mna0000/0006xyyyd000/000kyzyyt000/000lyyyyw000/0009yyyyl000/0000dvxm2000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.5, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 814, "p1": 0, "p99": 31437, "nz": 73.79, "lit": 0.03, "dI": 0.05, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000nt20000/00000xz40000/000004400000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.08, "px": 15.838, "ex": 0.0245, "spot": 3, "mean": 14279, "p1": 0, "p99": 27356, "nz": 31.11, "lit": 0.54, "dI": 0.15, "df": 0, "im": "000000000000/0005jrsl7000/00cxyyyyyh00/07yyyyyyyyb0/0oyyyyyyyys0/0xyyyyyyyzy2/1yyyyyyyyyy2/0uyyyyyyyyv0/0gyyyyyyyyh0/01qyyyyyyq10/001jxyywi100/000016600000"}, {"tag": "end", "t": 1.07, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 54629, "p1": 48324, "p99": 61321, "nz": 13.02, "lit": 1.0, "dI": 0.0, "df": 0}], "moves": [{"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.0], "y_rc": [0, 0, 13.0]}, {"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.0], "y_rc": [0, 0, 13.0]}], "time_s": 25.5}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2541.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54657.3, "contrast": 0.0703}
  {"defocus_nm": -2541.546, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 35951.8, "contrast": 0.5959}
  {"defocus_nm": -2541.537, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 6481.8, "contrast": 2.75}
  {"defocus_nm": -2541.552, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 1894.3, "contrast": 5.2471}
  {"defocus_nm": -2541.566, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 815.0, "contrast": 7.6751}
  {"defocus_nm": -2541.562, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 815.1, "contrast": 7.6747}
  {"defocus_nm": -2541.562, "size": 512, "lens_nm": 0, "stage_xy_um": [0.02, -0.81], "mean": 815.1, "contrast": 7.675}
  {"defocus_nm": -2541.552, "size": 512, "lens_nm": 0, "stage_xy_um": [0.02, 0.17], "mean": 815.0, "contrast": 7.6745}
  {"defocus_nm": -2541.551, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.79], "mean": 815.0, "contrast": 7.6747}
  {"defocus_nm": -2541.538, "size": 512, "lens_nm": 0, "stage_xy_um": [0.01, -0.81], "mean": 815.1, "contrast": 7.6747}
  {"defocus_nm": -2541.538, "size": 512, "lens_nm": 0, "stage_xy_um": [0.02, 0.16], "mean": 814.9, "contrast": 7.6747}
  {"defocus_nm": -2541.561, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 813.2, "contrast": 2.1852}
  {"defocus_nm": -2541.569, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 814.2, "contrast": 5.9953}
  {"defocus_nm": -2541.569, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 812.1, "contrast": 0.9187}
  {"defocus_nm": -2541.587, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 14278.6, "contrast": 0.9184}
  {"defocus_nm": -2541.593, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54629.4, "contrast": 0.0557}

# Your latest version (v08)
```python
import time
import numpy as np
from scipy.ndimage import (binary_erosion, binary_fill_holes, gaussian_filter,
                           gaussian_filter1d, label, uniform_filter)
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Signed defocus from joint Thon ring fits at known lens steps, with "
                        "a symmetric check and a ring phase (amplitude contrast) correction. "
                        "Empty views: one low magnification overview for near material, then "
                        "a line of small probes to the thin specimen edge, where pictures at "
                        "fresh sites are fitted with a window centred on the detail",
         "parameters": {}}

NB = 256                                  # bins, linear in k^2
FIRST = NB // 25                          # lowest bins are not used
STEP = 5.0
GRID = np.arange(0.0, 9000.0 + STEP, STEP)     # |defocus| in nm
DGRID = np.arange(-5500.0, 5501.0, 10.0)       # signed defocus in nm
TIME_BUDGET_S = 50.0
FAR_BUDGET_S = 56.0      # used only when the material is far away
SLOW_S = 3.0             # pictures slower than this get the short measurement
EMPTY_LIMIT = 2.8        # an empty view has 2.4 times pure shot noise (camera)
CLIP_512 = 8000.0 * 64
VACUUM_RATIO = 0.997     # vacuum brightness repeats to about 0.04 %
CHARS = "0123456789abcdefghijklmnopqrstuvwxyz"


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def detrend(y):
    y = y - gaussian_filter1d(y, NB / 12.0, axis=-1)
    y = y[..., FIRST:]
    return y - y.mean(axis=-1, keepdims=True)


def radial_power(u, px_nm):
    """Mean power of a windowed square picture in bins linear in k^2."""
    n = u.shape[0]
    p = np.abs(np.fft.fft2(u)) ** 2
    f = np.fft.fftfreq(n, px_nm)
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * NB).astype(int)
    ok = idx < NB
    s = np.bincount(idx[ok], weights=p[ok], minlength=NB)
    c = np.bincount(idx[ok], minlength=NB)
    return s / np.maximum(c, 1)


def ring_profile(img, px_nm):
    """Detrended log power against k^2."""
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    return detrend(np.log(radial_power(a, px_nm) + 1e-9))


def local_profile(img, vac, px_nm):
    """Ring profile of the part of the view that holds detail.

    The window is centred on the detail, not on the picture. An empty picture
    seen through the same window gives the noise, and each bin is weighted by
    its share of signal above that noise.
    Returns None without detail, else (profile, weights, centre, text)."""
    n = min(img.shape)
    a = np.asarray(img, dtype=float)[:n, :n]
    v = np.asarray(vac, dtype=float)[:n, :n]
    a = a / max(float(a.mean()), 1e-9)
    v = v / max(float(v.mean()), 1e-9)

    def energy(u):
        h = u - gaussian_filter(u, 6)
        return gaussian_filter(h * h, 12)

    level = float(np.median(energy(v)))
    ex = np.clip(energy(a) / max(level, 1e-15) - 1.3, 0.0, None)
    if float(ex.sum()) <= 0.0:
        return None
    yy, xx = np.indices(a.shape)
    cy = float((ex * yy).sum() / ex.sum())
    cx = float((ex * xx).sum() / ex.sum())
    sig = n * 0.18
    edge = np.minimum(np.arange(n), np.arange(n)[::-1]) + 0.5
    ramp = np.sin(0.5 * np.pi * np.clip(edge / (n / 32.0), 0, 1)) ** 2
    win = (np.exp(-((yy - cy) ** 2 + (xx - cx) ** 2) / (2 * sig ** 2))
           * np.outer(ramp, ramp))

    def spectrum(u):
        u = u - float((u * win).sum() / win.sum())
        return radial_power(u * win, px_nm) + 1e-15

    p, pn = spectrum(a), spectrum(v)
    share = 1.0 - gaussian_filter1d(pn, 6) / gaussian_filter1d(p, 6)
    w = np.where(share > 0.15, np.clip(share, 0, 1), 0.0)
    ratio = np.log10(p / gaussian_filter1d(pn, 6)).reshape(32, -1).mean(axis=1)
    text = "".join(CHARS[int(np.clip(10 + 10 * r, 0, 35))] for r in ratio)
    return detrend(np.log(p)), w[FIRST:], (cy, cx), text


class Fitter:
    def __init__(self, lam):
        self.lam = lam
        self.cache = {}

    def templates(self, px_nm):
        key = round(px_nm, 5)
        if key not in self.cache:
            k2 = (np.arange(NB) + 0.5) / NB * (0.5 / px_nm) ** 2
            t = detrend(-np.cos(2 * np.pi * self.lam * GRID[:, None] * k2[None, :]))
            norm = t / np.sqrt((t * t).sum(axis=1, keepdims=True) + 1e-12)
            self.cache[key] = (t, norm)
        return self.cache[key]

    def curve(self, y, px_nm):
        """Correlation of one profile with every |defocus|."""
        c = self.templates(px_nm)[1] @ (y / np.sqrt((y * y).sum() + 1e-12))
        return np.where(GRID >= 300.0, c, 0.0)

    def weighted_curve(self, y, w, px_nm):
        """The same, with a weight for every bin."""
        total = float(w.sum())
        if total <= 0:
            return np.zeros_like(GRID)
        t = self.templates(px_nm)[0]
        u = w / total
        yc = y - float((u * y).sum())
        tc = t - (t @ u)[:, None]
        num = tc @ (u * yc)
        den = np.sqrt(((tc * tc) @ u) * float((u * yc * yc).sum()) + 1e-15)
        return np.where(GRID >= 300.0, num / den, 0.0)

    def plain(self, shots, px_nm):
        """Sum of the single image correlations; shots = [(offset, profile)]."""
        total = np.zeros_like(DGRID)
        for off, y in shots:
            total += np.interp(np.abs(DGRID + off), GRID, self.curve(y, px_nm),
                               left=0.0, right=0.0)
        return best_of(total / len(shots))

    def static_free(self, shots, px_nm):
        """Joint fit after removing what is common to all images, which is
        the spectrum of the specimen itself and does not move with defocus."""
        t = self.templates(px_nm)[0]
        ys = np.array([y for _, y in shots])
        ys = ys - ys.mean(axis=0)
        stack = []
        for off, _ in shots:
            i = np.rint(np.abs(DGRID + off) / STEP).astype(int)
            stack.append(t[np.clip(i, 0, len(GRID) - 1)])
        ts = np.array(stack)
        ts = ts - ts.mean(axis=0)
        num = np.einsum("idk,ik->d", ts, ys)
        den = np.sqrt((ts * ts).sum(axis=(0, 2)) * (ys * ys).sum() + 1e-12)
        return best_of(num / den)

    def agreement(self, shots, px_nm, guess):
        """Independent |defocus| of every picture against a signed guess.

        Each picture uses its own best match over the whole range, so the
        pictures can disagree. Returns (refined defocus or None, details)."""
        values, details = [], []
        for off, y in shots:
            expected = guess + off
            if abs(expected) < 450.0:      # too few rings for one picture
                continue
            c = self.curve(y, px_nm)
            i = int(np.argmax(c))
            details.append([off, float(GRID[i]), round(float(c[i]), 2)])
            if c[i] < 0.6 or abs(GRID[i] - abs(expected)) > 60.0:
                return None, details
            values.append(float(np.sign(expected) * GRID[i] - off))
        if len(values) < 2 or max(values) - min(values) > 70.0:
            return None, details
        return float(np.mean(values)), details

    def phase_shift(self, shots, px_nm, d0):
        """Joint fit of defocus and a constant ring phase near d0.

        Amplitude contrast adds a phase that looks like a defocus shift of the
        same sign on both sides of focus, so a symmetric check cannot see it.
        Returns (shift of defocus, gain in correlation, phase)."""
        k2 = (np.arange(NB) + 0.5) / NB * (0.5 / px_nm) ** 2
        ys = np.array([y for _, y in shots])
        ys = ys - ys.mean(axis=0)
        yy = float((ys * ys).sum())
        offs = np.array([o for o, _ in shots])
        phases = np.linspace(-0.8, 0.8, 33)
        cp, sp = np.cos(phases), np.sin(phases)
        ds = d0 + np.arange(-200.0, 201.0, 10.0)
        score = np.zeros((len(ds), len(phases)))
        for i, d in enumerate(ds):
            arg = 2 * np.pi * self.lam * (d + offs)[:, None] * k2[None, :]
            c = detrend(-np.cos(arg))
            s = detrend(np.sin(arg))
            c = c - c.mean(axis=0)
            s = s - s.mean(axis=0)
            num = cp * (c * ys).sum() + sp * (s * ys).sum()
            den = (cp ** 2 * (c * c).sum() + sp ** 2 * (s * s).sum()
                   + 2 * cp * sp * (c * s).sum())
            score[i] = num / np.sqrt(np.maximum(den, 1e-12) * yy + 1e-12)
        mid = len(phases) // 2
        i0 = int(np.argmax(score[:, mid]))
        i, j = np.unravel_index(int(np.argmax(score)), score.shape)
        return (float(ds[i] - ds[i0]), float(score[i, j] - score[i0, mid]),
                float(phases[j]))


def best_of(score):
    i = int(np.argmax(score))
    far = np.abs(DGRID - DGRID[i]) > 400
    return float(DGRID[i]), float(score[i]), float(score[far].max())


def is_empty(img):
    """True when the view holds little more than camera noise."""
    a = np.asarray(img, dtype=float)
    mean = float(a.mean())
    if mean < 20:
        return True
    r = a - gaussian_filter(a, min(a.shape) / 25.0)
    return float(r.std()) / mean < EMPTY_LIMIT / np.sqrt(mean)


def lit_interior(a):
    """Evenly lit part of the picture, well inside the beam edge."""
    s = gaussian_filter(a, 3)
    lit = s > 0.5 * np.percentile(s, 97)
    lab, n = label(lit)
    if n == 0:
        return np.zeros(a.shape, bool)
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    lit = binary_fill_holes(lab == int(np.argmax(sizes)))
    # the picture border is no beam edge, so it does not erode the area
    inside = binary_erosion(lit, iterations=45, border_value=1)
    inside[:10, :] = False
    inside[-10:, :] = False
    inside[:, :10] = False
    inside[:, -10:] = False
    return inside


def texture(a):
    """Local variance of fine detail in units of the local mean."""
    hp = a - gaussian_filter(a, 4)
    return gaussian_filter(hp * hp, 8) / np.maximum(gaussian_filter(a, 8), 1.0)


def content_shift(a, b, inside, expected_px):
    """Shift (row, col) of the content of b against a, searched only at about
    the expected length, so that the fixed beam pattern is ignored."""
    w = gaussian_filter(inside.astype(float), 8)

    def prep(u):
        h = gaussian_filter(u, 2) / np.maximum(gaussian_filter(u, 20), 1.0) - 1.0
        h = np.clip(h, -0.3, 0.3)
        h = (h - h[inside].mean()) * w
        return np.fft.fft2(h)

    c = np.real(np.fft.ifft2(prep(b) * np.conj(prep(a))))
    fr = np.fft.fftfreq(c.shape[0]) * c.shape[0]
    fc = np.fft.fftfreq(c.shape[1]) * c.shape[1]
    r = np.hypot(fr[:, None], fc[None, :])
    ring = (r > 0.6 * expected_px) & (r < 1.25 * expected_px)
    i, j = np.unravel_index(int(np.argmax(np.where(ring, c, -np.inf))), c.shape)
    vals = c[ring]
    med = float(np.median(vals))
    mad = 1.4826 * float(np.median(np.abs(vals - med))) + 1e-12
    return np.array([fr[i], fc[j]]), (float(c[i, j]) - med) / mad


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    t0 = time.time()
    start_lens = float(foc.defocus)
    p0 = m.specimen.stage.position
    x0, y0 = float(p0.x), float(p0.y)
    fitter = Fitter(wavelength_nm(float(m.optics.acceleration_voltage.value)))
    log, survey_log, edge_log = [], [], []
    state = {"images": 0, "expo": 1.0, "moved": False, "empty": 0, "vacuum": None,
             "vac_img": None, "cost": 0.7, "far": False, "budget": TIME_BUDGET_S}

    def left():
        return state["budget"] - (time.time() - t0)

    def grab(size, expo):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, expo)
        state["images"] += 1
        state["cost"] = time.time() - t
        a = np.asarray(r.data, dtype=float)
        return a, float(r.metadata.binary_result.pixel_size.x) * 1e9

    def go(dx_um, dy_um):
        m.specimen.stage.absolute_move(
            StagePosition(x=x0 + dx_um * 1e-6, y=y0 + dy_um * 1e-6))
        state["moved"] = True

    def focus_here(size, expo, first=None):
        """Return the verified lens value at this place, or None."""
        shots = []
        px_box = [None]

        def add(off):
            foc.defocus = start_lens + off * 1e-9
            a, px = grab(size, expo)
            px_box[0] = px
            shots.append((off, ring_profile(a, px)))

        def finish(off, d_joint):
            """Correct for ring phase only when it clearly fits better."""
            shift, gain, phase = fitter.phase_shift(shots, px_box[0], d_joint)
            use = gain >= 0.02 and abs(phase) < 0.78 and abs(shift) <= 180
            log.append(["phase", round(shift, 1), round(gain, 3),
                        round(phase, 2), bool(use)])
            if use:
                off = off - shift
            return start_lens + off * 1e-9

        def agreed(d_signed):
            """Accept without a new picture if all pictures agree one by one."""
            value, details = fitter.agreement(shots, px_box[0], d_signed)
            log.append(["agree", d_signed, value, details])
            if value is None:
                return None
            return start_lens - value * 1e-9

        if first is not None:
            px_box[0] = first[1]
            shots.append((0.0, ring_profile(first[0], first[1])))
        else:
            add(0.0)

        offsets = [2000.0, -2000.0]
        if state["cost"] > SLOW_S:
            # perhaps only one more picture: keep it away from focus
            c = fitter.curve(shots[0][1], px_box[0])
            if 1400.0 < GRID[int(np.argmax(c))] < 2600.0:
                offsets[0] = 3500.0
        for off in offsets:
            if left() < state["cost"] + 1.0:
                break
            add(off)
        if len(shots) < 2:
            log.append(["no time", round(state["cost"], 1), round(left(), 1)])
            return None

        px = px_box[0]
        d, s, s2 = fitter.plain(shots, px)
        e, q, q2 = fitter.static_free(shots, px)
        log.append([size, len(shots), d, round(s, 2), round(s2, 2),
                    e, round(q, 2), round(q2, 2)])
        if s >= 0.27 and s - s2 >= 0.05:
            guess = d
            if q >= 0.4 and q - q2 >= 0.08 and s < 0.6:
                guess = e
        elif q >= 0.35 and q - q2 >= 0.06:
            guess = e
        else:
            return None

        if len(shots) < 3:
            return agreed(guess)
        if state["cost"] > SLOW_S:
            res = agreed(guess)
            if res is not None:
                return res

        focus_off = -guess
        for _ in range(3):
            if left() < max(4.0, 2.5 * state["cost"]):
                return agreed(-focus_off)
            begin = len(shots)
            mags, scores = [], []
            for sign in (1.0, -1.0):
                add(focus_off + sign * 1500.0)
                c = fitter.curve(shots[-1][1], px)
                cc = np.where(np.abs(GRID - 1500.0) <= 700, c, -9.0)
                i = int(np.argmax(cc))
                mags.append(float(GRID[i]))
                scores.append(float(cc[i]))
            err = 0.5 * (mags[0] - mags[1])
            even = abs(0.5 * (mags[0] + mags[1]) - 1500.0) < 100
            da, qa, qa2 = fitter.static_free(shots, px)
            log.append(["chk", mags, [round(v, 2) for v in scores], da, round(qa, 2)])
            if even and min(scores) > 0.5 and abs(err) >= 150:
                focus_off -= err
                continue
            sym = focus_off - err
            if even and min(scores) > 0.7 and abs(-da - sym) <= 40:
                return finish(sym, da)

            # weak rings: one more pair, then independent subsets must agree
            if left() < max(3.0, 2.5 * state["cost"]):
                return agreed(da)
            add(focus_off + 2500.0)
            add(focus_off - 2500.0)
            da, qa, qa2 = fitter.static_free(shots, px)
            db, qb, _ = fitter.static_free(shots[begin:], px)
            dc, qc, _ = fitter.static_free(shots[:begin], px)
            log.append(["weak", da, round(qa, 2), round(qa2, 2), db, dc])
            good = (qa >= 0.4 and qa - qa2 >= 0.08
                    and abs(db - da) <= 30 and abs(dc - da) <= 60)
            return finish(-da, da) if good else None
        return None

    def try_place():
        """Image the present place and focus on it if it holds material."""
        foc.defocus = start_lens
        first = grab(512, state["expo"])
        mean = float(first[0].mean())
        if mean < 5000 and state["expo"] < 8:
            state["expo"] = float(min(8.0, state["expo"] * 40000.0 / max(mean, 1.0)))
            first = grab(512, state["expo"])
        elif first[0].max() >= 0.98 * CLIP_512:
            state["expo"] *= 0.1
            first = grab(512, state["expo"])
        rate = float(first[0].mean()) / state["expo"]
        smooth = is_empty(first[0])
        if smooth:
            # a smooth crystal is featureless too, but darker than vacuum
            if state["vacuum"] is None or rate > VACUUM_RATIO * state["vacuum"]:
                if state["vacuum"] is None:
                    state["vacuum"] = rate
                state["vac_img"] = first[0]
                state["empty"] += 1
                return None
            # weak rings: use most of the camera range. Counts and clip level
            # both fall four times at 1024 px, so the same exposure fits there
            gain = float(np.clip(0.35 * CLIP_512 / max(float(first[0].max()), 1.0),
                                 1.0, 6.0))
            expo = min(10.0, state["expo"] * gain)
            expo_big = expo
            res = focus_here(512, expo)
        else:
            expo_big = min(10.0, 4.0 * state["expo"])
            res = focus_here(512, state["expo"], first)
        if res is None and left() > max(20.0, 8.0 * state["cost"]):
            res = focus_here(1024, expo_big)
        return res

    def survey():
        """One overview at low magnification with a wide beam.
        Returns (x offset in um, direction to go deeper) or None. Sets
        state["far"] when nothing lies within about 4 um. The stage is not
        driven towards far material here: wide pictures that contain a
        crystal can take longer than the whole time limit."""
        mag = m.optics.magnification
        mag0 = mag.value
        int0 = float(m.optics.intensity)
        try:
            vals = [v for v in mag.available_values
                    if "LM" not in str(v.objective_lens_mode).upper()]
            noms = np.array([float(v.nominal) for v in vals])
            mag.value = vals[int(np.argmin(np.abs(np.log(noms / 7300.0))))]
            m.optics.intensity = float(min(1.0, int0 + 0.23))
            foc.defocus = start_lens + 15e-6      # phase contrast at coarse pixels
            go(0.0, 0.0)
            expo = 0.4
            ref, px = grab(512, expo)
            cost = state["cost"]
            for _ in range(3):
                if ref.max() < 0.9 * CLIP_512:
                    break
                expo *= 0.3
                ref, px = grab(512, expo)
            inside = lit_interior(ref)
            n0, n1 = ref.shape
            yy, xx = np.indices(ref.shape)
            centre = ((yy - n0 / 2.0) ** 2 + (xx - n1 / 2.0) ** 2 < 15 ** 2) & inside
            survey_log.append(["ref", round(float(ref.max())), int(inside.sum()),
                               round(cost, 1)])
            if centre.sum() < 300:
                state["far"] = True
                return None
            level = float(np.median(gaussian_filter(ref, 3)[centre]))
            noise = float(np.median(texture(ref)[centre]))

            def material(a):
                rel = gaussian_filter(a, 3) / max(level, 1.0)
                mat = ((np.abs(rel - 1.0) > 0.03)
                       | (texture(a) > 1.3 * noise)) & inside
                return mat, float(mat.sum()) / float(inside.sum())

            mat, frac = material(ref)
            survey_log.append([0.0, round(frac, 3)])
            if frac <= 0.02:
                state["far"] = True
                return None
            cover = uniform_filter(mat.astype(float), 21)
            if cover[n0 // 2, n1 // 2] > 0.8:
                return 0.0, -1.0
            if cost > 6 or left() < cost + 9:
                return None

            # one known move gives the stage x direction in the picture
            delta = 1.2
            go(delta, 0.0)
            b, _ = grab(512, expo)
            sh, sig = content_shift(ref, b, inside, delta * 1000.0 / px)
            dist = delta
            mat, frac = material(b)
            cover = uniform_filter(mat.astype(float), 21)
            survey_log.append(["cal", [float(v) for v in sh], round(sig, 1),
                               round(frac, 3)])
            if cover[n0 // 2, n1 // 2] > 0.8:
                return dist, 1.0
            if sig < 4.5:
                return None
            per_um = sh / delta
            for step in np.arange(0.1, 4.6, 0.1):
                for sign in (1.0, -1.0):
                    r = int(round(n0 / 2.0 - sign * step * per_um[0]))
                    c = int(round(n1 / 2.0 - sign * step * per_um[1]))
                    if not (0 <= r < n0 and 0 <= c < n1) or not inside[r, c]:
                        continue
                    if cover[r, c] > 0.7:
                        target = dist + sign * (step + 0.1)
                        survey_log.append(["target", round(float(target), 2)])
                        return float(target), sign
            return None
        finally:
            m.optics.intensity = int0
            mag.value = mag0
            foc.defocus = start_lens

    def edge_focus(ux, uy, d, first):
        """Focus on the thin edge of a crystal found at distance d.

        Contrast there faded within about two pictures of one site, so every
        lens step uses a fresh site along the edge. Large steps are used
        because they put more rings at the low frequencies that rise above
        the noise. Returns the verified lens value or None."""
        vac = state["vac_img"]
        if vac is None:
            return None
        shots = []                       # (offset, |defocus| curve)

        def add(off, img, px):
            got = local_profile(img, vac, px)
            if got is None:
                edge_log.append([off, "none", round(state["cost"], 1)])
                return False
            y, w, (cy, cx), text = got
            c = fitter.weighted_curve(y, w, px)
            i = int(np.argmax(c))
            edge_log.append([off, float(GRID[i]), round(float(c[i]), 2),
                             int(w.sum()), int(cy), int(cx),
                             round(state["cost"], 1), text])
            if w.sum() < 25:             # too few bins above the noise
                return False
            shots.append((off, c))
            return True

        def decide():
            """Signed defocus on which the separate pictures agree, or None."""
            if len(shots) < 2:
                return None
            total = np.zeros_like(DGRID)
            for off, c in shots:
                total += np.interp(np.abs(DGRID + off), GRID, c, left=0.0, right=0.0)
            g, s, s2 = best_of(total / len(shots))
            values, strong, against = [], 0, 0
            for off, c in shots:
                expected = g + off
                if abs(expected) < 800.0:
                    continue
                i = int(np.argmax(c))
                if c[i] < 0.6:
                    continue
                if abs(GRID[i] - abs(expected)) <= 80.0:
                    values.append(float(np.sign(expected) * GRID[i] - off))
                    strong += int(c[i] >= 0.75)
                else:
                    against += 1
            edge_log.append(["fit", g, round(s, 2), round(s2, 2),
                             len(values), against])
            if against or len(values) < 2 or s < 0.5 or s - s2 < 0.1:
                return None
            if max(values) - min(values) > 80.0:
                return None
            if len(values) < 3 and strong < 2:
                return None
            value = float(np.mean(values))
            return value if abs(value - g) <= 50.0 else None

        add(0.0, first[0], first[1])
        slow = max(1.0, state["cost"])
        depth = d + 0.1                  # bring the edge nearer to the centre
        along = 0.0
        for off in (4000.0, -4000.0, 5000.0, -3000.0, 3000.0, -5000.0):
            if left() < 1.3 * slow + 0.5:
                break
            along += 0.35                # the view is 0.31 um wide
            go(ux * depth - uy * along, uy * depth + ux * along)
            foc.defocus = start_lens + off * 1e-9
            a, px = grab(512, state["expo"])
            slow = max(slow, state["cost"])
            if not add(off, a, px):
                # quick pictures are vacuum, slow ones are inside the crystal
                depth += 0.15 if state["cost"] < 1.5 else -0.1
                continue
            value = decide()
            if value is not None:
                return start_lens - value * 1e-9
        return None

    def far_search():
        """Find far material and focus at its thin edge.

        Pictures of vacuum are quick, pictures with crystal are slow, and a
        perfect crystal shows no rings at this pixel size. So: coarse probes
        until material is met, then short steps from the last empty place, so
        that the first picture with detail is the edge itself.
        Returns the verified lens value or None."""
        vacuum = state["vacuum"]
        if vacuum is None:
            return None
        state["budget"] = FAR_BUDGET_S

        def probe(ux, uy, dist):
            foc.defocus = start_lens
            go(ux * dist, uy * dist)
            first = grab(512, state["expo"])
            rel = float(first[0].mean()) / state["expo"] / vacuum
            if not is_empty(first[0]):
                kind = "detail"
            elif rel < VACUUM_RATIO:
                kind = "smooth"
            else:
                kind = "empty"
                state["empty"] += 1
            survey_log.append([round(ux * dist, 2), round(uy * dist, 2),
                               round(rel, 4), kind, round(state["cost"], 1)])
            return kind, first

        def walk(ux, uy, lo, hi):
            """Short steps from vacuum at lo towards material at hi."""
            d = lo
            while d + 0.25 < hi + 0.01 and left() > 10:
                d += 0.25                     # the view is 0.31 um wide
                kind, first = probe(ux, uy, d)
                if kind == "empty":
                    continue
                if kind == "smooth":
                    # the edge is already behind this view
                    if left() < 10:
                        return None
                    d -= 0.12
                    kind, first = probe(ux, uy, d)
                if kind == "detail":
                    return edge_focus(ux, uy, d, first)
                return None
            return None

        for ux, uy in ((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0)):
            lo = 0.0
            for dist in np.arange(4.0, 38.0, 3.0):
                if left() < 14:
                    return None
                dist = float(dist)
                kind, first = probe(ux, uy, dist)
                if kind == "empty":
                    lo = dist
                    continue
                if kind == "detail":
                    res = edge_focus(ux, uy, dist, first)
                else:
                    res = walk(ux, uy, lo, dist)
                if res is not None:
                    return res
                break                         # try the next direction
        return None

    def ring(radius, count):
        return [(radius * np.cos(2 * np.pi * j / count),
                 radius * np.sin(2 * np.pi * j / count)) for j in range(count)]

    def visit(places, reserve):
        for dx, dy in places:
            if left() < max(reserve, 4.0 * state["cost"]):
                return None
            if dx != 0.0 or dy != 0.0 or state["moved"]:
                go(dx, dy)
            res = try_place()
            if res is not None:
                return res
        return None

    result = None
    error = None
    try:
        result = visit([(0.0, 0.0)] + ring(0.4, 4) + [(0.9, 0.0), (-0.9, 0.0)], 8)
        if result is None and left() > 16:
            hit = survey()
            if hit is not None:
                d, s = hit
                result = visit([(d, 0.0), (d + 0.3 * s, 0.0), (d + 0.7 * s, 0.0),
                                (d, 0.5), (d, -0.5), (d - 0.3 * s, 0.0),
                                (d + 1.5 * s, 0.0)], 7)
        if result is None and state["far"]:
            result = far_search()
        elif result is None:
            result = visit(ring(1.6, 8) + ring(2.6, 8), 7)
    except Exception as exc:
        error = repr(exc)[:300]
        result = None

    if result is not None:
        foc.defocus = result
    else:
        foc.defocus = start_lens
        if state["moved"]:
            try:
                m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            except Exception as exc:
                error = (error or "") + " restore: " + repr(exc)[:200]

    out = {"verified": result is not None}
    if error:
        out["error"] = error
    if edge_log:
        out["edge"] = edge_log
    out.update({"lens_change_nm": round((float(foc.defocus) - start_lens) * 1e9, 1),
                "images": state["images"], "empty_views": state["empty"],
                "stage_moved": state["moved"], "time_s": round(time.time() - t0, 2),
                "log": log, "survey": survey_log})
    return out

```

# Evidence
All official seeds pass (score 0.991). ## Stress cases: starts harder than the official seeds (each case names what was changed)
pass rate 0.67, mean time 21.6 s, score 0.622
seed 1 on hole: pass, 8.8 s, 14 images, check {"defocus_nm": -3.4060411595799147}
seed 2 on hole: pass, 8.9 s, 14 images, check {"defocus_nm": 19.9020823837531}
seed 3 on hole: pass, 11.4 s, 17 images, check {"defocus_nm": 9.518242142894444}
seed 1 on MgO_cubes_on_lacey: pass, 4.5 s, 8 images, check {"defocus_nm": 10.410812693409664}
seed 2 on MgO_cubes_on_lacey: pass, 8.4 s, 8 images, check {"defocus_nm": 36.92520014914261}
seed 3 on MgO_cubes_on_lacey: pass, 9.6 s, 14 images, check {"defocus_nm": -40.81616178048694}
seed 1 on SrTiO3_ion_milled: FAIL, 51.6 s, 20 images, check {"defocus_nm": 860.3900770311311}
seed 2 on SrTiO3_ion_milled: FAIL, 46.6 s, 27 images, check {"defocus_nm": -2535.561259531953}
seed 3 on SrTiO3_ion_milled: FAIL, 44.7 s, 29 images, check {"defocus_nm": 2503.195258836975}

--- seed 1 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 854.3983102608528}
returned: {"verified": false, "edge": [[0.0, 1610.0, 0.66, 118, 90, 267, 4.9, "pssssssssomkihfdccbaaaaaaaaa9a99"], [4000.0, 4220.0, 0.52, 140, 257, 253, 5.3, "zzzzrlsrpnjghiiiigfdcba999999999"], ["fit", 1570.0, 0.43, 0.26, 1, 0], [-4000.0, 7450.0, 0.68, 20, 483, 7, 5.7, "a9aaaaaceaabaaaaaaaaaa9aaaaaaaaa"], [5000.0, "none", 6.1], [-3000.0, "none", 5.8]], "lens_change_nm": 0.0, "images": 20, "empty_views": 13, "stage_moved": true, "time_s": 53.2, "log": [], "survey": [["ref", 163513, 238296, 0.8], [0.0, 0.0], [4.0, 0.0, 0.9999, "empty", 0.4], [7.0, 0.0, 0.9999, "empty", 0.4], [10.0, 0.0, 1.0, "empty", 0.4], [13.0, 0.0, 1.0, "empty", 0.4], [16.0, 0.0, 0.9887, "smooth", 6.7], [13.25, 0.0, 0.9996, "empty",
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 854.396, "size": 512, "lens_nm": -488, "stage_xy_um": [0.03, 1.8], "mean": 57968.0, "contrast": 0.0099}
  {"defocus_nm": 854.393, "size": 512, "lens_nm": -488, "stage_xy_um": [0.43, 1.8], "mean": 57962.9, "contrast": 0.0099}
  {"defocus_nm": 854.396, "size": 512, "lens_nm": -488, "stage_xy_um": [0.04, 2.2], "mean": 57962.9, "contrast": 0.0099}
  {"defocus_nm": 854.397, "size": 512, "lens_nm": -488, "stage_xy_um": [-0.37, 1.81], "mean": 57968.1, "contrast": 0.0099}
  {"defocus_nm": 854.405, "size": 512, "lens_nm": -488, "stage_xy_um": [0.02, 1.4], "mean": 57967.3, "contrast": 0.0099}
  {"defocus_nm": 854.414, "size": 512, "lens_nm": -488, "stage_xy_um": [0.93, 1.79], "mean": 57971.3, "contrast": 0.0099}
  {"defocus_nm": 854.406, "size": 512, "lens_nm": -488, "stage_xy_um": [-0.86, 1.8], "mean": 57973.9, "contrast": 0.0099}
  {"defocus_nm": 15860.401, "size": 512, "lens_nm": 14512, "stage_xy_um": [0.02, 1.8], "mean": 158540.9, "contrast": 0.0505}
  {"defocus_nm": 854.384, "size": 512, "lens_nm": -488, "stage_xy_um": [4.03, 1.8], "mean": 57962.0, "contrast": 0.0099}
  {"defocus_nm": 854.384, "size": 512, "lens_nm": -488, "stage_xy_um": [7.03, 1.8], "mean": 57961.6, "contrast": 0.0099}
  {"defocus_nm": 854.374, "size": 512, "lens_nm": -488, "stage_xy_um": [10.03, 1.8], "mean": 57966.6, "contrast": 0.0099}
  {"defocus_nm": 854.367, "size": 512, "lens_nm": -488, "stage_xy_um": [13.03, 1.8], "mean": 57965.4, "contrast": 0.0099}
  {"defocus_nm": 854.36, "size": 512, "lens_nm": -488, "stage_xy_um": [16.03, 1.8], "mean": 57313.6, "contrast": 0.01}
  {"defocus_nm": 854.35, "size": 512, "lens_nm": -488, "stage_xy_um": [13.29, 1.8], "mean": 57945.5, "contrast": 0.01}
  {"defocus_nm": 854.337, "size": 512, "lens_nm": -488, "stage_xy_um": [13.52, 1.8], "mean": 57893.7, "contrast": 0.01}
  {"defocus_nm": 854.34, "size": 512, "lens_nm": -488, "stage_xy_um": [13.78, 1.8], "mean": 57813.2, "contrast": 0.0241}
  {"defocus_nm": 4860.342, "size": 512, "lens_nm": 3512, "stage_xy_um": [13.88, 2.15], "mean": 61953.3, "contrast": 0.0809}
  {"defocus_nm": -3145.609, "size": 512, "lens_nm": -4488, "stage_xy_um": [13.88, 2.5], "mean": 53989.8, "contrast": 0.0104}
  {"defocus_nm": 5860.382, "size": 512, "lens_nm": 4512, "stage_xy_um": [13.79, 2.85], "mean": 63105.2, "contrast": 0.0096}
  {"defocus_nm": -2145.611, "size": 512, "lens_nm": -3488, "stage_xy_um": [13.68, 3.2], "mean": 54911.5, "contrast": 0.0102}

--- seed 2 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': -2541.567478303645}
returned: {"verified": false, "edge": [[0.0, 2940.0, 0.7, 108, 407, 239, 3.5, "suutsqnighhhgfedcbbaa9aa99999999"], [4000.0, 1910.0, 0.32, 99, 415, 356, 3.9, "nqqqppomkjihfecbbaa9999999999999"], ["fit", 2890.0, 0.31, 0.25, 1, 0], [-4000.0, 7545.0, 0.84, 12, 159, 257, 4.4, "fecaabaaaaaaaaaaaaaaaaaaaaaaaaaa"], [5000.0, 2975.0, 0.67, 75, 439, 294, 3.5, "moonmkheddddcbbaaa99999999999999"], ["fit", -2310.0, 0.35, 0.24, 0, 2], [-3000.0, 5640.0, 0.73, 87, 428, 201, 3.6, "vwtmdklhegfdbabbbaabaaaa9aa99aaa"], ["fit", -2380.0, 0.43, 0.32, 0, 3], [3000.0, 2400.0, 0.41, 34, 460, 272, 3.3, "cdddddccbaaaaa9999999aa999999999"], ["fit", -2370.0, 0.27, 0.24, 0, 3], [-5000.0, 7350.0, 0.74, 91, 451, 352, 3.2, "yxphokciidc
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2541.565, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.95, -0.81], "mean": 54729.9, "contrast": 0.0102}
  {"defocus_nm": -2541.562, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.55, -0.81], "mean": 54730.0, "contrast": 0.0102}
  {"defocus_nm": -2541.558, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.95, -0.41], "mean": 54735.8, "contrast": 0.0102}
  {"defocus_nm": -2541.565, "size": 512, "lens_nm": -1986, "stage_xy_um": [-1.35, -0.79], "mean": 54732.9, "contrast": 0.0102}
  {"defocus_nm": -2541.569, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.96, -1.21], "mean": 54734.5, "contrast": 0.0102}
  {"defocus_nm": -2541.57, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.05, -0.82], "mean": 54734.6, "contrast": 0.0102}
  {"defocus_nm": -2541.575, "size": 512, "lens_nm": -1986, "stage_xy_um": [-1.84, -0.81], "mean": 54732.0, "contrast": 0.0102}
  {"defocus_nm": 12464.434, "size": 512, "lens_nm": 13014, "stage_xy_um": [-0.97, -0.81], "mean": 159513.7, "contrast": 0.052}
  {"defocus_nm": -2541.578, "size": 512, "lens_nm": -1986, "stage_xy_um": [3.05, -0.81], "mean": 54730.2, "contrast": 0.0102}
  {"defocus_nm": -2541.581, "size": 512, "lens_nm": -1986, "stage_xy_um": [6.05, -0.81], "mean": 54726.0, "contrast": 0.0102}
  {"defocus_nm": -2541.579, "size": 512, "lens_nm": -1986, "stage_xy_um": [9.05, -0.81], "mean": 54725.5, "contrast": 0.0102}
  {"defocus_nm": -2541.594, "size": 512, "lens_nm": -1986, "stage_xy_um": [12.05, -0.81], "mean": 54724.1, "contrast": 0.0102}
  {"defocus_nm": -2541.57, "size": 512, "lens_nm": -1986, "stage_xy_um": [15.05, -0.81], "mean": 54506.0, "contrast": 0.0102}
  {"defocus_nm": -2541.568, "size": 512, "lens_nm": -1986, "stage_xy_um": [12.31, -0.81], "mean": 54731.0, "contrast": 0.0102}
  {"defocus_nm": -2541.564, "size": 512, "lens_nm": -1986, "stage_xy_um": [12.54, -0.81], "mean": 54730.4, "contrast": 0.0102}
  {"defocus_nm": -2541.562, "size": 512, "lens_nm": -1986, "stage_xy_um": [12.8, -0.81], "mean": 54729.7, "contrast": 0.0102}
  {"defocus_nm": -2541.569, "size": 512, "lens_nm": -1986, "stage_xy_um": [13.05, -0.81], "mean": 54729.8, "contrast": 0.0102}
  {"defocus_nm": -2541.57, "size": 512, "lens_nm": -1986, "stage_xy_um": [13.3, -0.81], "mean": 54726.1, "contrast": 0.0102}
  {"defocus_nm": -2541.568, "size": 512, "lens_nm": -1986, "stage_xy_um": [13.55, -0.81], "mean": 54725.9, "contrast": 0.0102}
  {"defocus_nm": -2541.559, "size": 512, "lens_nm": -1986, "stage_xy_um": [13.8, -0.81], "mean": 54726.9, "contrast": 0.0102}
  {"defocus_nm": -2541.552, "size": 512, "lens_nm": -1986, "stage_xy_um": [14.05, -0.81], "mean": 54705.0, "contrast": 0.0232}
  {"defocus_nm": 1464.454, "size": 512, "lens_nm": 2014, "stage_xy_um": [14.15, -0.46], "mean": 58566.5, "contrast": 0.0146}
  {"defocus_nm": -6541.55, "size": 512, "lens_nm": -5986, "stage_xy_um": [14.15, -0.11], "mean": 51238.0, "contrast": 0.0108}
  {"defocus_nm": 2464.43, "size": 512, "lens_nm": 3014, "stage_xy_um": [14.06, 0.24], "mean": 59621.6, "contrast": 0.0119}
  {"defocus_nm": -5541.548, "size": 512, "lens_nm": -4986, "stage_xy_um": [14.05, 0.59], "mean": 52073.5, "contrast": 0.0168}
  {"defocus_nm": 464.465, "size": 512, "lens_nm": 1014, "stage_xy_um": [14.05, 0.94], "mean": 57579.1, "contrast": 0.0101}
  {"defocus_nm": -7541.562, "size": 512, "lens_nm": -6986, "stage_xy_um": [14.05, 1.29], "mean": 50416.8, "contrast": 0.0174}

--- seed 3 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 2503.1922189387064}
returned: {"verified": false, "edge": [[0.0, 2905.0, 0.66, 122, 475, 251, 3.6, "wyyxvuqlhklljigfecbaaaaa9aaa9aa9"], [4000.0, 6595.0, 0.53, 113, 403, 339, 4.3, "zzxjpsnfihjigdbcdccbaaa999a999a9"], ["fit", 2850.0, 0.58, 0.43, 1, 0], [-4000.0, 9000.0, 0.26, 14, 137, 247, 4.4, "bbbbbbbaaaaa9aaaaa9aaaaaa9aaa9aa"], [5000.0, 7295.0, 0.94, 10, 294, 275, 3.7, "ffbaba99a99999999999999999999999"], [-3000.0, 5460.0, 0.32, 18, 492, 260, 2.2, "abbbbbbbbaaaaaaaaaaaaaaaaaaaaaaa"], [3000.0, 0.0, 0.0, 0, 508, 5, 1.0, "aa9999a9999999999a99999a999a999a"], [-5000.0, 6965.0, 0.56, 25, 466, 252, 1.8, "eeeddcbaaaaaaaaaaaaaaaaaaaaaaaaa"], ["fit", -2790.0, 0.28, 0.21, 0, 1]], "lens_change_nm": 0.0, "images": 29, "empty_views":
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 2503.187, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.66, -1.05], "mean": 59656.7, "contrast": 0.0098}
  {"defocus_nm": 2503.193, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.26, -1.05], "mean": 59660.4, "contrast": 0.0098}
  {"defocus_nm": 2503.189, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.65, -0.65], "mean": 59657.6, "contrast": 0.0098}
  {"defocus_nm": 2503.204, "size": 512, "lens_nm": 1553, "stage_xy_um": [-2.06, -1.04], "mean": 59659.5, "contrast": 0.0098}
  {"defocus_nm": 2503.198, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.67, -1.45], "mean": 59655.0, "contrast": 0.0098}
  {"defocus_nm": 2503.199, "size": 512, "lens_nm": 1553, "stage_xy_um": [-0.76, -1.07], "mean": 59648.8, "contrast": 0.0098}
  {"defocus_nm": 2503.187, "size": 512, "lens_nm": 1553, "stage_xy_um": [-2.54, -1.05], "mean": 59651.0, "contrast": 0.0098}
  {"defocus_nm": 17503.192, "size": 512, "lens_nm": 16553, "stage_xy_um": [-1.67, -1.05], "mean": 158155.7, "contrast": 0.0495}
  {"defocus_nm": 2497.195, "size": 512, "lens_nm": 1553, "stage_xy_um": [2.34, -1.05], "mean": 59645.4, "contrast": 0.0098}
  {"defocus_nm": 2497.194, "size": 512, "lens_nm": 1553, "stage_xy_um": [5.34, -1.05], "mean": 59638.4, "contrast": 0.0098}
  {"defocus_nm": 2497.188, "size": 512, "lens_nm": 1553, "stage_xy_um": [8.34, -1.05], "mean": 59635.7, "contrast": 0.0098}
  {"defocus_nm": 2497.187, "size": 512, "lens_nm": 1553, "stage_xy_um": [11.34, -1.05], "mean": 59635.4, "contrast": 0.0098}
  {"defocus_nm": 2497.186, "size": 512, "lens_nm": 1553, "stage_xy_um": [14.34, -1.05], "mean": 59475.3, "contrast": 0.0098}
  {"defocus_nm": 2497.193, "size": 512, "lens_nm": 1553, "stage_xy_um": [11.6, -1.05], "mean": 59658.8, "contrast": 0.0098}
  {"defocus_nm": 2497.199, "size": 512, "lens_nm": 1553, "stage_xy_um": [11.83, -1.05], "mean": 59653.7, "contrast": 0.0098}
  {"defocus_nm": 2497.195, "size": 512, "lens_nm": 1553, "stage_xy_um": [12.09, -1.05], "mean": 59657.9, "contrast": 0.0098}
  {"defocus_nm": 2497.202, "size": 512, "lens_nm": 1553, "stage_xy_um": [12.34, -1.05], "mean": 59654.2, "contrast": 0.0098}
  {"defocus_nm": 2497.209, "size": 512, "lens_nm": 1553, "stage_xy_um": [12.59, -1.05], "mean": 59648.6, "contrast": 0.0098}
  {"defocus_nm": 2497.211, "size": 512, "lens_nm": 1553, "stage_xy_um": [12.84, -1.05], "mean": 59645.7, "contrast": 0.0098}
  {"defocus_nm": 2497.218, "size": 512, "lens_nm": 1553, "stage_xy_um": [13.09, -1.05], "mean": 59654.4, "contrast": 0.0098}
  {"defocus_nm": 2497.211, "size": 512, "lens_nm": 1553, "stage_xy_um": [13.34, -1.05], "mean": 59651.4, "contrast": 0.0098}
  {"defocus_nm": 2497.227, "size": 512, "lens_nm": 1553, "stage_xy_um": [13.59, -1.05], "mean": 59653.4, "contrast": 0.0103}
  {"defocus_nm": 2497.211, "size": 512, "lens_nm": 1553, "stage_xy_um": [13.84, -1.05], "mean": 59614.7, "contrast": 0.0284}
  {"defocus_nm": 6503.221, "size": 512, "lens_nm": 5553, "stage_xy_um": [13.94, -0.7], "mean": 63985.0, "contrast": 0.0297}
  {"defocus_nm": -1502.776, "size": 512, "lens_nm": -2447, "stage_xy_um": [13.94, -0.35], "mean": 55648.2, "contrast": 0.0102}
  {"defocus_nm": 7503.226, "size": 512, "lens_nm": 6553, "stage_xy_um": [13.85, -0.0], "mean": 65195.4, "contrast": 0.0097}
  {"defocus_nm": -502.797, "size": 512, "lens_nm": -1447, "stage_xy_um": [13.74, 0.35], "mean": 56622.5, "contrast": 0.0101}
  {"defocus_nm": 5503.204, "size": 512, "lens_nm": 4553, "stage_xy_um": [13.64, 0.7], "mean": 62903.9, "contrast": 0.0095}
  {"defocus_nm": -2502.795, "size": 512, "lens_nm": -3447, "stage_xy_um": [13.78, 1.05], "mean": 54751.9, "contrast": 0.0105}

--- seed 1 on hole (pass): start {'defocus_nm': 1038.0472168117321}
returned: {"verified": true, "lens_change_nm": -1047.5, "images": 14, "empty_views": 7, "stage_moved": true, "time_s": 9.88, "log": [[512, 3, 1050.0, 0.75, 0.25, 1050.0, 0.85, 0.43], ["chk", [1490.0, 1495.0], [0.73, 0.75], 1050.0, 0.85], ["phase", 0.0, 0.0, 0.0, false]], "survey": [["ref", 167885, 238296, 0.8], [0.0, 0.143], ["cal", [-9.0, 66.0], 3.1, 0.113]]}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 1038.053, "size": 512, "lens_nm": -304, "stage_xy_um": [4.03, -2.61], "mean": 58151.4, "contrast": 0.0099}
  {"defocus_nm": 1038.048, "size": 512, "lens_nm": -304, "stage_xy_um": [4.43, -2.61], "mean": 58151.4, "contrast": 0.0099}
  {"defocus_nm": 1038.052, "size": 512, "lens_nm": -304, "stage_xy_um": [4.04, -2.22], "mean": 58146.8, "contrast": 0.0099}
  {"defocus_nm": 1038.049, "size": 512, "lens_nm": -304, "stage_xy_um": [3.63, -2.6], "mean": 58148.7, "contrast": 0.0099}
  {"defocus_nm": 1038.06, "size": 512, "lens_nm": -304, "stage_xy_um": [4.02, -3.01], "mean": 58146.7, "contrast": 0.0099}
  {"defocus_nm": 1038.069, "size": 512, "lens_nm": -304, "stage_xy_um": [4.93, -2.62], "mean": 58150.7, "contrast": 0.0099}
  {"defocus_nm": 1038.069, "size": 512, "lens_nm": -304, "stage_xy_um": [3.14, -2.61], "mean": 58148.6, "contrast": 0.0099}
  {"defocus_nm": 16044.085, "size": 512, "lens_nm": 14696, "stage_xy_um": [4.01, -2.61], "mean": 158327.0, "contrast": 0.0504}
  {"defocus_nm": 16044.088, "size": 512, "lens_nm": 14696, "stage_xy_um": [5.23, -2.61], "mean": 158207.7, "contrast": 0.0504}
  {"defocus_nm": 1038.09, "size": 512, "lens_nm": -304, "stage_xy_um": [5.63, -2.61], "mean": 58073.8, "contrast": 0.0648}
  {"defocus_nm": 3044.091, "size": 512, "lens_nm": 1696, "stage_xy_um": [5.63, -2.61], "mean": 60211.3, "contrast": 0.1059}
  {"defocus_nm": -961.903, "size": 512, "lens_nm": -2304, "stage_xy_um": [5.63, -2.61], "mean": 56102.0, "contrast": 0.0631}
  {"defocus_nm": 1494.093, "size": 512, "lens_nm": 146, "stage_xy_um": [5.63, -2.61], "mean": 58534.9, "contrast": 0.075}
  {"defocus_nm": -1511.908, "size": 512, "lens_nm": -2854, "stage_xy_um": [5.63, -2.61], "mean": 55606.5, "contrast": 0.0748}

# Best version so far (v06), better than the latest
```python
import time
import numpy as np
from scipy.ndimage import (binary_erosion, binary_fill_holes, gaussian_filter,
                           gaussian_filter1d, label, uniform_filter)
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Signed defocus from joint Thon ring fits at known lens steps, with "
                        "a symmetric check and a ring phase (amplitude contrast) correction. "
                        "Empty views: one low magnification overview for near material, then "
                        "a line of small probes and a bisection to the thin specimen edge",
         "parameters": {}}

NB = 256                                  # bins, linear in k^2
FIRST = NB // 25                          # lowest bins are not used
STEP = 5.0
GRID = np.arange(0.0, 9000.0 + STEP, STEP)     # |defocus| in nm
DGRID = np.arange(-5500.0, 5501.0, 10.0)       # signed defocus in nm
TIME_BUDGET_S = 50.0
EMPTY_LIMIT = 2.8        # an empty view has 2.4 times pure shot noise (camera)
CLIP_512 = 8000.0 * 64
VACUUM_RATIO = 0.99      # vacuum brightness repeats to about 0.1 %


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def detrend(y):
    y = y - gaussian_filter1d(y, NB / 12.0, axis=-1)
    y = y[..., FIRST:]
    return y - y.mean(axis=-1, keepdims=True)


def ring_profile(img, px_nm):
    """Detrended log power against k^2."""
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    p = np.abs(np.fft.fft2(a)) ** 2
    f = np.fft.fftfreq(n, px_nm)
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * NB).astype(int)
    ok = idx < NB
    s = np.bincount(idx[ok], weights=p[ok], minlength=NB)
    c = np.bincount(idx[ok], minlength=NB)
    return detrend(np.log(s / np.maximum(c, 1) + 1e-9))


class Fitter:
    def __init__(self, lam):
        self.lam = lam
        self.cache = {}

    def templates(self, px_nm):
        key = round(px_nm, 5)
        if key not in self.cache:
            k2 = (np.arange(NB) + 0.5) / NB * (0.5 / px_nm) ** 2
            t = detrend(-np.cos(2 * np.pi * self.lam * GRID[:, None] * k2[None, :]))
            norm = t / np.sqrt((t * t).sum(axis=1, keepdims=True) + 1e-12)
            self.cache[key] = (t, norm)
        return self.cache[key]

    def curve(self, y, px_nm):
        """Correlation of one profile with every |defocus|."""
        c = self.templates(px_nm)[1] @ (y / np.sqrt((y * y).sum() + 1e-12))
        return np.where(GRID >= 300.0, c, 0.0)

    def plain(self, shots, px_nm):
        """Sum of the single image correlations; shots = [(offset, profile)]."""
        total = np.zeros_like(DGRID)
        for off, y in shots:
            total += np.interp(np.abs(DGRID + off), GRID, self.curve(y, px_nm),
                               left=0.0, right=0.0)
        return best_of(total / len(shots))

    def static_free(self, shots, px_nm):
        """Joint fit after removing what is common to all images, which is
        the spectrum of the specimen itself and does not move with defocus."""
        t = self.templates(px_nm)[0]
        ys = np.array([y for _, y in shots])
        ys = ys - ys.mean(axis=0)
        stack = []
        for off, _ in shots:
            i = np.rint(np.abs(DGRID + off) / STEP).astype(int)
            stack.append(t[np.clip(i, 0, len(GRID) - 1)])
        ts = np.array(stack)
        ts = ts - ts.mean(axis=0)
        num = np.einsum("idk,ik->d", ts, ys)
        den = np.sqrt((ts * ts).sum(axis=(0, 2)) * (ys * ys).sum() + 1e-12)
        return best_of(num / den)

    def phase_shift(self, shots, px_nm, d0):
        """Joint fit of defocus and a constant ring phase near d0.

        Amplitude contrast adds a phase that looks like a defocus shift of the
        same sign on both sides of focus, so a symmetric check cannot see it.
        Returns (shift of defocus, gain in correlation, phase)."""
        k2 = (np.arange(NB) + 0.5) / NB * (0.5 / px_nm) ** 2
        ys = np.array([y for _, y in shots])
        ys = ys - ys.mean(axis=0)
        yy = float((ys * ys).sum())
        offs = np.array([o for o, _ in shots])
        phases = np.linspace(-0.8, 0.8, 33)
        cp, sp = np.cos(phases), np.sin(phases)
        ds = d0 + np.arange(-200.0, 201.0, 10.0)
        score = np.zeros((len(ds), len(phases)))
        for i, d in enumerate(ds):
            arg = 2 * np.pi * self.lam * (d + offs)[:, None] * k2[None, :]
            c = detrend(-np.cos(arg))
            s = detrend(np.sin(arg))
            c = c - c.mean(axis=0)
            s = s - s.mean(axis=0)
            num = cp * (c * ys).sum() + sp * (s * ys).sum()
            den = (cp ** 2 * (c * c).sum() + sp ** 2 * (s * s).sum()
                   + 2 * cp * sp * (c * s).sum())
            score[i] = num / np.sqrt(np.maximum(den, 1e-12) * yy + 1e-12)
        mid = len(phases) // 2
        i0 = int(np.argmax(score[:, mid]))
        i, j = np.unravel_index(int(np.argmax(score)), score.shape)
        return (float(ds[i] - ds[i0]), float(score[i, j] - score[i0, mid]),
                float(phases[j]))


def best_of(score):
    i = int(np.argmax(score))
    far = np.abs(DGRID - DGRID[i]) > 400
    return float(DGRID[i]), float(score[i]), float(score[far].max())


def is_empty(img):
    """True when the view holds little more than camera noise."""
    a = np.asarray(img, dtype=float)
    mean = float(a.mean())
    if mean < 20:
        return True
    r = a - gaussian_filter(a, min(a.shape) / 25.0)
    return float(r.std()) / mean < EMPTY_LIMIT / np.sqrt(mean)


def lit_interior(a):
    """Evenly lit part of the picture, well inside the beam edge."""
    s = gaussian_filter(a, 3)
    lit = s > 0.5 * np.percentile(s, 97)
    lab, n = label(lit)
    if n == 0:
        return np.zeros(a.shape, bool)
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    lit = binary_fill_holes(lab == int(np.argmax(sizes)))
    # the picture border is no beam edge, so it does not erode the area
    inside = binary_erosion(lit, iterations=45, border_value=1)
    inside[:10, :] = False
    inside[-10:, :] = False
    inside[:, :10] = False
    inside[:, -10:] = False
    return inside


def texture(a):
    """Local variance of fine detail in units of the local mean."""
    hp = a - gaussian_filter(a, 4)
    return gaussian_filter(hp * hp, 8) / np.maximum(gaussian_filter(a, 8), 1.0)


def content_shift(a, b, inside, expected_px):
    """Shift (row, col) of the content of b against a, searched only at about
    the expected length, so that the fixed beam pattern is ignored."""
    w = gaussian_filter(inside.astype(float), 8)

    def prep(u):
        h = gaussian_filter(u, 2) / np.maximum(gaussian_filter(u, 20), 1.0) - 1.0
        h = np.clip(h, -0.3, 0.3)
        h = (h - h[inside].mean()) * w
        return np.fft.fft2(h)

    c = np.real(np.fft.ifft2(prep(b) * np.conj(prep(a))))
    fr = np.fft.fftfreq(c.shape[0]) * c.shape[0]
    fc = np.fft.fftfreq(c.shape[1]) * c.shape[1]
    r = np.hypot(fr[:, None], fc[None, :])
    ring = (r > 0.6 * expected_px) & (r < 1.25 * expected_px)
    i, j = np.unravel_index(int(np.argmax(np.where(ring, c, -np.inf))), c.shape)
    vals = c[ring]
    med = float(np.median(vals))
    mad = 1.4826 * float(np.median(np.abs(vals - med))) + 1e-12
    return np.array([fr[i], fc[j]]), (float(c[i, j]) - med) / mad


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    t0 = time.time()
    start_lens = float(foc.defocus)
    p0 = m.specimen.stage.position
    x0, y0 = float(p0.x), float(p0.y)
    fitter = Fitter(wavelength_nm(float(m.optics.acceleration_voltage.value)))
    log, survey_log = [], []
    state = {"images": 0, "expo": 1.0, "moved": False, "empty": 0, "vacuum": None,
             "cost": 0.7, "far": False}

    def left():
        return TIME_BUDGET_S - (time.time() - t0)

    def grab(size, expo):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, expo)
        state["images"] += 1
        state["cost"] = time.time() - t
        a = np.asarray(r.data, dtype=float)
        return a, float(r.metadata.binary_result.pixel_size.x) * 1e9

    def go(dx_um, dy_um):
        m.specimen.stage.absolute_move(
            StagePosition(x=x0 + dx_um * 1e-6, y=y0 + dy_um * 1e-6))
        state["moved"] = True

    def focus_here(size, expo, first=None):
        """Return the verified lens value at this place, or None."""
        shots = []
        px_box = [None]

        def add(off):
            foc.defocus = start_lens + off * 1e-9
            a, px = grab(size, expo)
            px_box[0] = px
            shots.append((off, ring_profile(a, px)))

        def finish(off, d_joint):
            """Correct for ring phase only when it clearly fits better."""
            shift, gain, phase = fitter.phase_shift(shots, px_box[0], d_joint)
            use = gain >= 0.02 and abs(phase) < 0.78 and abs(shift) <= 180
            log.append(["phase", round(shift, 1), round(gain, 3),
                        round(phase, 2), bool(use)])
            if use:
                off = off - shift
            return start_lens + off * 1e-9

        if first is not None:
            px_box[0] = first[1]
            shots.append((0.0, ring_profile(first[0], first[1])))
        else:
            add(0.0)
        for off in (2000.0, -2000.0):
            if left() < 2.0 * state["cost"] + 2:
                return None
            add(off)
        px = px_box[0]
        d, s, s2 = fitter.plain(shots, px)
        e, q, q2 = fitter.static_free(shots, px)
        log.append([size, d, round(s, 2), round(s2, 2), e, round(q, 2), round(q2, 2)])
        if s >= 0.27 and s - s2 >= 0.05:
            guess = d
            if q >= 0.4 and q - q2 >= 0.08 and s < 0.6:
                guess = e
        elif q >= 0.35 and q - q2 >= 0.06:
            guess = e
        else:
            return None

        focus_off = -guess
        for _ in range(3):
            if left() < max(4.0, 2.5 * state["cost"]):
                return None
            begin = len(shots)
            mags, scores = [], []
            for sign in (1.0, -1.0):
                add(focus_off + sign * 1500.0)
                c = fitter.curve(shots[-1][1], px)
                cc = np.where(np.abs(GRID - 1500.0) <= 700, c, -9.0)
                i = int(np.argmax(cc))
                mags.append(float(GRID[i]))
                scores.append(float(cc[i]))
            err = 0.5 * (mags[0] - mags[1])
            even = abs(0.5 * (mags[0] + mags[1]) - 1500.0) < 100
            da, qa, qa2 = fitter.static_free(shots, px)
            log.append(["chk", mags, [round(v, 2) for v in scores], da, round(qa, 2)])
            if even and min(scores) > 0.5 and abs(err) >= 150:
                focus_off -= err
                continue
            sym = focus_off - err
            if even and min(scores) > 0.7 and abs(-da - sym) <= 40:
                return finish(sym, da)

            # weak rings: one more pair, then independent subsets must agree
            if left() < max(3.0, 2.5 * state["cost"]):
                return None
            add(focus_off + 2500.0)
            add(focus_off - 2500.0)
            da, qa, qa2 = fitter.static_free(shots, px)
            db, qb, _ = fitter.static_free(shots[begin:], px)
            dc, qc, _ = fitter.static_free(shots[:begin], px)
            log.append(["weak", da, round(qa, 2), round(qa2, 2), db, dc])
            good = (qa >= 0.4 and qa - qa2 >= 0.08
                    and abs(db - da) <= 30 and abs(dc - da) <= 60)
            return finish(-da, da) if good else None
        return None

    def try_place():
        """Image the present place and focus on it if it holds material."""
        foc.defocus = start_lens
        first = grab(512, state["expo"])
        mean = float(first[0].mean())
        if mean < 5000 and state["expo"] < 8:
            state["expo"] = float(min(8.0, state["expo"] * 40000.0 / max(mean, 1.0)))
            first = grab(512, state["expo"])
        elif first[0].max() >= 0.98 * CLIP_512:
            state["expo"] *= 0.1
            first = grab(512, state["expo"])
        rate = float(first[0].mean()) / state["expo"]
        smooth = is_empty(first[0])
        if smooth:
            # a smooth crystal is featureless too, but darker than vacuum
            if state["vacuum"] is None or rate > VACUUM_RATIO * state["vacuum"]:
                if state["vacuum"] is None:
                    state["vacuum"] = rate
                state["empty"] += 1
                return None
        if smooth or state["far"]:
            # weak rings: use most of the camera range. Counts and clip level
            # both fall four times at 1024 px, so the same exposure fits there
            gain = float(np.clip(0.35 * CLIP_512 / max(float(first[0].max()), 1.0),
                                 1.0, 6.0))
            expo = min(10.0, state["expo"] * gain)
            expo_big = expo
            res = focus_here(512, expo)
        else:
            expo_big = min(10.0, 4.0 * state["expo"])
            res = focus_here(512, state["expo"], first)
        if res is None and left() > max(20.0, 8.0 * state["cost"]):
            res = focus_here(1024, expo_big)
        return res

    def survey():
        """One overview at low magnification with a wide beam.
        Returns (x offset in um, direction to go deeper) or None. Sets
        state["far"] when nothing lies within about 4 um. The stage is not
        driven towards far material here: wide pictures that contain a
        crystal can take longer than the whole time limit."""
        mag = m.optics.magnification
        mag0 = mag.value
        int0 = float(m.optics.intensity)
        try:
            vals = [v for v in mag.available_values
                    if "LM" not in str(v.objective_lens_mode).upper()]
            noms = np.array([float(v.nominal) for v in vals])
            mag.value = vals[int(np.argmin(np.abs(np.log(noms / 7300.0))))]
            m.optics.intensity = float(min(1.0, int0 + 0.23))
            foc.defocus = start_lens + 15e-6      # phase contrast at coarse pixels
            go(0.0, 0.0)
            expo = 0.4
            ref, px = grab(512, expo)
            cost = state["cost"]
            for _ in range(3):
                if ref.max() < 0.9 * CLIP_512:
                    break
                expo *= 0.3
                ref, px = grab(512, expo)
            inside = lit_interior(ref)
            n0, n1 = ref.shape
            yy, xx = np.indices(ref.shape)
            centre = ((yy - n0 / 2.0) ** 2 + (xx - n1 / 2.0) ** 2 < 15 ** 2) & inside
            survey_log.append(["ref", round(float(ref.max())), int(inside.sum()),
                               round(cost, 1)])
            if centre.sum() < 300:
                state["far"] = True
                return None
            level = float(np.median(gaussian_filter(ref, 3)[centre]))
            noise = float(np.median(texture(ref)[centre]))

            def material(a):
                rel = gaussian_filter(a, 3) / max(level, 1.0)
                mat = ((np.abs(rel - 1.0) > 0.03)
                       | (texture(a) > 1.3 * noise)) & inside
                return mat, float(mat.sum()) / float(inside.sum())

            mat, frac = material(ref)
            survey_log.append([0.0, round(frac, 3)])
            if frac <= 0.02:
                state["far"] = True
                return None
            cover = uniform_filter(mat.astype(float), 21)
            if cover[n0 // 2, n1 // 2] > 0.8:
                return 0.0, -1.0
            if cost > 6 or left() < cost + 9:
                return None

            # one known move gives the stage x direction in the picture
            delta = 1.2
            go(delta, 0.0)
            b, _ = grab(512, expo)
            sh, sig = content_shift(ref, b, inside, delta * 1000.0 / px)
            dist = delta
            mat, frac = material(b)
            cover = uniform_filter(mat.astype(float), 21)
            survey_log.append(["cal", [float(v) for v in sh], round(sig, 1),
                               round(frac, 3)])
            if cover[n0 // 2, n1 // 2] > 0.8:
                return dist, 1.0
            if sig < 4.5:
                return None
            per_um = sh / delta
            for step in np.arange(0.1, 4.6, 0.1):
                for sign in (1.0, -1.0):
                    r = int(round(n0 / 2.0 - sign * step * per_um[0]))
                    c = int(round(n1 / 2.0 - sign * step * per_um[1]))
                    if not (0 <= r < n0 and 0 <= c < n1) or not inside[r, c]:
                        continue
                    if cover[r, c] > 0.7:
                        target = dist + sign * (step + 0.1)
                        survey_log.append(["target", round(float(target), 2)])
                        return float(target), sign
            return None
        finally:
            m.optics.intensity = int0
            mag.value = mag0
            foc.defocus = start_lens

    def far_search():
        """Probe along lines at the working magnification, where pictures of
        vacuum are quick, then bisect back to the thin edge of the material.
        Returns (unit vector, last empty distance, first material distance)."""
        vacuum = state["vacuum"]
        if vacuum is None:
            return None
        foc.defocus = start_lens

        def probe(ux, uy, dist):
            go(ux * dist, uy * dist)
            a, _ = grab(512, state["expo"])
            rel = float(a.mean()) / state["expo"] / vacuum
            hit = rel < VACUUM_RATIO or not is_empty(a)
            if not hit:
                state["empty"] += 1
            survey_log.append(["probe", round(ux * dist, 2), round(uy * dist, 2),
                               round(rel, 3), bool(hit), round(state["cost"], 1)])
            return hit

        for ux, uy in ((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0)):
            lo = 0.0
            for dist in np.arange(4.0, 38.0, 3.0):
                if left() < 14:
                    return None
                dist = float(dist)
                if not probe(ux, uy, dist):
                    lo = dist
                    continue
                hi = dist
                while hi - lo > 0.4 and left() > 12 + 2.0 * state["cost"]:
                    mid = 0.5 * (lo + hi)
                    if probe(ux, uy, mid):
                        hi = mid
                    else:
                        lo = mid
                return (ux, uy), lo, hi
        return None

    def ring(radius, count):
        return [(radius * np.cos(2 * np.pi * j / count),
                 radius * np.sin(2 * np.pi * j / count)) for j in range(count)]

    def visit(places, reserve):
        for dx, dy in places:
            if left() < max(reserve, 4.0 * state["cost"]):
                return None
            if dx != 0.0 or dy != 0.0 or state["moved"]:
                go(dx, dy)
            res = try_place()
            if res is not None:
                return res
        return None

    result = None
    error = None
    try:
        result = visit([(0.0, 0.0)] + ring(0.4, 4) + [(0.9, 0.0), (-0.9, 0.0)], 8)
        if result is None and left() > 16:
            hit = survey()
            if hit is not None:
                d, s = hit
                result = visit([(d, 0.0), (d + 0.3 * s, 0.0), (d + 0.7 * s, 0.0),
                                (d, 0.5), (d, -0.5), (d - 0.3 * s, 0.0),
                                (d + 1.5 * s, 0.0)], 7)
        if result is None and state["far"]:
            found = far_search()
            if found is not None:
                (ux, uy), lo, hi = found
                # just inside the edge first, then deeper, then the edge itself
                places = [(ux * q, uy * q) for q in
                          (hi, hi + 0.3, hi + 0.8, 0.5 * (lo + hi), hi + 1.5)]
                places += [(ux * hi - uy * 0.6, uy * hi + ux * 0.6),
                           (ux * hi + uy * 0.6, uy * hi - ux * 0.6)]
                result = visit(places, 7)
        elif result is None:
            result = visit(ring(1.6, 8) + ring(2.6, 8), 7)
    except Exception as exc:
        error = repr(exc)[:300]
        result = None

    if result is not None:
        foc.defocus = result
    else:
        foc.defocus = start_lens
        if state["moved"]:
            try:
                m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            except Exception as exc:
                error = (error or "") + " restore: " + repr(exc)[:200]

    out = {"verified": result is not None,
           "lens_change_nm": round((float(foc.defocus) - start_lens) * 1e9, 1),
           "images": state["images"], "empty_views": state["empty"],
           "stage_moved": state["moved"], "time_s": round(time.time() - t0, 2)}
    if error:
        out["error"] = error
    out["survey"] = survey_log
    out["log"] = log
    return out

```
All official seeds pass (score 0.990). ## Stress cases: starts harder than the official seeds (each case names what was changed)
pass rate 0.67, mean time 16.2 s, score 0.633
seed 1 on hole: pass, 10.1 s, 14 images, check {"defocus_nm": -3.4358430252422196}
seed 2 on hole: pass, 10.2 s, 14 images, check {"defocus_nm": 7.391478695573574}
seed 3 on hole: pass, 12.4 s, 15 images, check {"defocus_nm": 21.944205637045037}
seed 1 on MgO_cubes_on_lacey: pass, 5.3 s, 8 images, check {"defocus_nm": 20.433790083727153}
seed 2 on MgO_cubes_on_lacey: pass, 10.0 s, 8 images, check {"defocus_nm": 36.94088677747642}
seed 3 on MgO_cubes_on_lacey: pass, 10.5 s, 14 images, check {"defocus_nm": -40.81602126708214}
seed 1 on SrTiO3_ion_milled: FAIL, 28.7 s, 15 images, check {"defocus_nm": 854.3438900555601}
seed 2 on SrTiO3_ion_milled: FAIL, 24.9 s, 14 images, check {"defocus_nm": -2541.5641794723433}
seed 3 on SrTiO3_ion_milled: FAIL, 33.6 s, 15 images, check {"defocus_nm": 2497.173787928295}

--- seed 1 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 854.3983106112164}
returned: {"verified": false, "lens_change_nm": 0.0, "images": 15, "empty_views": 13, "stage_moved": true, "time_s": 30.12, "survey": [["ref", 163395, 238296, 0.9], [0.0, 0.0], ["probe", 4.0, 0.0, 1.0, false, 0.5], ["probe", 7.0, 0.0, 1.0, false, 0.5], ["probe", 10.0, 0.0, 1.0, false, 0.5], ["probe", 13.0, 0.0, 1.0, false, 0.5], ["probe", 16.0, 0.0, 0.989, true, 7.1], ["probe", 14.5, 0.0, 0.995, false, 7.1], ["probe", 15.25, 0.0, 0.992, false, 6.8]], "log": []}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 854.397, "size": 512, "lens_nm": -488, "stage_xy_um": [0.03, 1.8], "mean": 57971.4, "contrast": 0.0099}
  {"defocus_nm": 854.394, "size": 512, "lens_nm": -488, "stage_xy_um": [0.43, 1.8], "mean": 57964.0, "contrast": 0.0099}
  {"defocus_nm": 854.398, "size": 512, "lens_nm": -488, "stage_xy_um": [0.04, 2.2], "mean": 57962.8, "contrast": 0.0099}
  {"defocus_nm": 854.399, "size": 512, "lens_nm": -488, "stage_xy_um": [-0.37, 1.81], "mean": 57969.1, "contrast": 0.0099}
  {"defocus_nm": 854.408, "size": 512, "lens_nm": -488, "stage_xy_um": [0.02, 1.4], "mean": 57969.6, "contrast": 0.0099}
  {"defocus_nm": 854.416, "size": 512, "lens_nm": -488, "stage_xy_um": [0.93, 1.79], "mean": 57972.4, "contrast": 0.0099}
  {"defocus_nm": 854.409, "size": 512, "lens_nm": -488, "stage_xy_um": [-0.86, 1.8], "mean": 57973.5, "contrast": 0.0099}
  {"defocus_nm": 15860.4, "size": 512, "lens_nm": 14512, "stage_xy_um": [0.02, 1.8], "mean": 158543.0, "contrast": 0.0505}
  {"defocus_nm": 854.394, "size": 512, "lens_nm": -488, "stage_xy_um": [4.03, 1.8], "mean": 57965.4, "contrast": 0.0099}
  {"defocus_nm": 854.392, "size": 512, "lens_nm": -488, "stage_xy_um": [7.03, 1.8], "mean": 57961.4, "contrast": 0.0099}
  {"defocus_nm": 854.384, "size": 512, "lens_nm": -488, "stage_xy_um": [10.03, 1.8], "mean": 57966.6, "contrast": 0.0099}
  {"defocus_nm": 854.382, "size": 512, "lens_nm": -48

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 2. Experiments you may still run: 0. Reply with the complete skill in a ```python block.