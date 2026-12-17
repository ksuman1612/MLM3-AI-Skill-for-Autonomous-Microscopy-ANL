# Raster count
- At 20 kx one picture is 3 um wide and holds the whole 2 x 2 um region: no tiles, nothing counted twice. (J)
- Edges of holes look like long chains of particles and can double the count. Find them and leave them out. (J, T)
- Count each separate blob once. Turning a large blob into several particles by its area added hundreds of false counts. (T)
- With a spread beam and 1 to 2 um of defocus the count is within 1 to 3 % of the truth. (T, J)
- Move to the centre of the region and check the position from the overlap of two pictures. (J)
- Do not depend on one particle size, density or material. (T)
- Return also 'positions_nm': [[x, y], ...], the counted particles in stage nm. The check reads only 'count'; the factory compares the positions
  with the true particles and shows you the misses. (T)
