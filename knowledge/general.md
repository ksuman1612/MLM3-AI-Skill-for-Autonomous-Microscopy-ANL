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
