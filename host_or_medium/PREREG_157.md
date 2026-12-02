# PREREG 157: is the 'weaker in crowds' effect the MEDIUM dimming or a HOST stripping its satellites?
Committed before data.
Two observations so far (154 rotation curves, 156 lensing): galaxies in crowds show less extra pull (~2.5 sigma each).
Explanations:
 (D) dimming: the effect depends on how strongly the surroundings pull (external field), whoever does the pulling.
 (S) stripping/tides: the effect depends on being a SATELLITE of a much bigger host.
Note written now: in rotation curves (154) the radii are inside the disk (<~30 kpc), where hot-gas halos hold little
mass, so gas stripping cannot easily explain 154; tidal disturbance of satellites could.
Test: classify SPARC galaxies with a group catalogue (Kourkchi & Tully 2017, Cosmicflows-3 groups, if obtainable):
  alone (group of 1) / dominant (brightest member, no member >= 3x brighter) / satellite (a member >= 3x brighter).
Use per-galaxy offsets from iteration 154 (RESULT_154_per_galaxy.csv) and Chae logeN where available.
Statistics: mean offset per class (bootstrap errors); regression offset ~ b1*logeN + b2*[satellite] on the overlap.
Reading: (D) predicts b1 < 0 with b2 ~ 0, and dominant members in busy groups also low; (S) predicts b2 < 0 with b1 ~ 0
once the satellite flag is in.
Free choices (count 3): 3x luminosity threshold; group catalogue; minimum offset quality (Q <= 2 as in 154).
Expectation (written now): too few galaxies per class -> inconclusive; satellites lowest on average.
