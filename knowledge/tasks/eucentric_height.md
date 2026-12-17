# Eucentric height
- Works: tilt the stage by the same small angle to both sides, measure how far the picture moves between them, and change Z until it stays. Repeat with larger tilts.
  Check the sign of Z at run time.
- The start view may be almost black, because the beam is off the field. Spread the beam first and put the lens back at the end.
- Changing the height also changes the focus. Refocus, or correct the lens by the same amount, before comparing pictures.
- Tilting by a moves the picture sideways by (height error) x sin(a), along the same line as a stage Y move. Height is the only hidden quantity
  that couples tilt to picture shift. With the tilts read back: dz = |shift| x pixel size / (sin a2 - sin a1). (JB)
- The size of the shift gives no sign. For the sign, take one more picture after a small +Y step at the same tilt: the sign of the dot product of
  the two shift vectors is the sign of dz. Use only the direction of the step, never its size. (JB)
- The tilt has backlash: a reversing move loses a few hundredths of a degree. Read the tilt back after every move and compute with that. (JB)
- Tilt backlash is lost only when the tilt reverses direction. Two tilts approached from the same side lose nothing between them. (JB)
- Near the eucentric height the specimen is also near focus, and an in-focus image has almost no contrast, so image shifts are hard to measure
  there. Changing the objective defocus does not move the picture under stage tilt. (JB)
- A Z move also walks the view sideways, about 64 nm per um. (JB, unconfirmed under the rules of 17 Dec 2026)
- A shift larger than half the picture wraps around and reads as a small shift with a sharp peak. Work out the largest shift you can trust from
  the pixel size and the tilt; if the error may be larger, measure at a lower magnification, never a higher one. (JB)
- Judge the correlation peak before trusting a reading; on a weak or empty view move elsewhere. One clean reading confirmed by a second one is
  the only evidence of success. (JB)
