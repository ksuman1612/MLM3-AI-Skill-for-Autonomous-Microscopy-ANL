# Primer proposals from repeated failures (2026-12-17 13:29)

Not in the primer. The operator decides which lines to add. Made by `factory.lessons` from 55 failure records (development seeds and reviewer findings only), primer `prompts/tem_primer_v5.md`, at least 3 records per cause.

## Passed the code checks and the gate (2)

- A commanded change of beam size or intensity may be ignored, capped or too small, leaving the field dim, partly lit, or two beam states nearly identical. After each illumination, magnification or frame-size change, measure counts per pixel, lit fraction and beam-disc size from an image and confirm the intended change occurred.
  - cause: Illumination set blindly; dose, coverage or beam-state difference never measured
  - support: 11 records, tasks: center_c2_aperture, eucentric_height, find_particles, versions: v0, v1 (r002 r003 r028 r029 r030 r031 r032 r038 r039 r040 r041)
  - gate: General, measurable check that commanded illumination changes actually happened; primer lacks this verification.

- Image content that does not move with the specimen, such as a beam edge or a fixed camera pattern, can pin a cross-correlation peak at zero shift. Before trusting measured shifts, make a known stage move and confirm the correlation peak appears at the predicted shift; mask unlit regions and distrust peaks at exactly zero.
  - cause: Stationary beam edge or camera pattern pinned registration at zero shift
  - support: 4 records, tasks: eucentric_height, find_particles, versions: v0, v1 (r002 r003 r004 r044)
  - gate: Fixed patterns pinning correlation at zero is general, testable with known move; not in primer.

## Rejected (1)

- The height at which an image-focus criterion reaches its extremum may differ from eucentric height, because the defocus reference and the criterion itself can both be offset. After setting height by a focus sweep, tilt the stage to opposite angles and confirm the image does not shift; use any residual shift to correct the height.
  - rejected: gate: Primer already covers focus extremum offset from true focus and tilt-based eucentric height correction.
  - support: 18 records, tasks: eucentric_height, versions: v1

## Cost

- generalise: claude-opus-5-5, 4 turns, 114597 tokens in (60283 cached), 7889 tokens out, 0.4414006 USD, 84.0 s
- gate: claude-sonnet-5-5, 4 turns, 47606 tokens in (30214 cached), 752 tokens out, 0.0540184 USD, 8.2 s
