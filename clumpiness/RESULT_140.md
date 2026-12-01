# RESULT 140: how clumpy should today's universe be, for each thinning power?
Prereg: PREREG_140.md. Code: iter140_clumpiness.py (one bug fixed before results were recorded: the tension's
w(a) must be set before CAMB solves H0 from the CMB angle; the first run gave identical H0 for all models).
Planck early-universe values fixed; H0 solved from the CMB acoustic angle; f*sigma8 predicted with NO free amplitude.
| model | tension w today (z=1) | H0 | Om | sigma8 | S8 | SDSS growth chi2 (4 pts) |
|---|---|---|---|---|---|---|
| LambdaCDM (n = -1) | -1 | 67.3 | 0.315 | 0.811 | 0.831 | 4.3 |
| thinning n = -0.75 | -0.93 (-0.89) | 64.7 | 0.342 | 0.784 | 0.837 | 6.3 |
| thinning n = -0.5 | -0.85 (-0.79) | 61.9 | 0.373 | 0.755 | 0.842 | 9.5 |
Weak-lensing S8 ~0.77 +/- 0.02 (from memory): all three ~3.1-3.6 sigma high.
Expectations: sigma8 lower for thinner media -- HIT (but 3-7%, more than the 1-3% expected); growth fit worse for
thinner media -- HIT; closer to lensing S8 -- MISS (Om rises, S8 slightly WORSE); |delta chi2| < 2 -- HIT for -0.75
(+1.9), MISS for -0.5 (+5.2).
Extra finding: once the CMB angle is imposed, thinner media need a LOWER expansion rate (H0 65, 62) and MORE matter
(Om 0.34, 0.37) than the supernova + BAO shapes preferred (Om ~0.29) -- a cross-data tension that grows with
thinning, and it moves AWAY from the local H0 ~73.
LESSON 140: tying the medium to the early-universe glow, the stronger the thinning, the worse it gets: growth data,
the expansion rate and the matter amount all pull against it. The data allow at most mild thinning (power near -1,
i.e. close to a constant tension); the galaxy-preferred -0.5 is disfavoured cosmologically. A single medium with the
galaxies' power is now in more trouble than iteration 137 suggested.
