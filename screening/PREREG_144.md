# PREREG 144: does the lensing acceleration relation bend toward 'no extra pull' at the weakest pulls?
Committed before code. Follow-up to iteration 143 (screening flag). Uses the published baryon model (Brouwer+2021).
Data: KiDS-1000 lensing RAR, isolated galaxies (Fig 4-5-C1), hot-gas variant (Fig 4), isolated dwarfs (Fig 10);
x = g_bar (m/s^2), ESD with covariance; g_obs = 4 G ESD (the release's conversion; bias corrected).
Test: power-law slope s of g_obs vs g_bar over the deep range g_bar < 1e-13 m/s^2 (GLS with full covariance;
amplitude free). Screening would steepen s toward 1 at the lowest g_bar; no screening keeps s ~ 0.5.
Also split the deep range (1e-15..1e-14 vs 1e-14..1e-13): screening predicts the lower half steeper.
Compare with the SPARC deep slope 0.515 +/- 0.067 (iteration 137).
Claim screening only if the lowest-half slope exceeds 0.5 by > 3 sigma in BOTH the standard and hot-gas versions.
Expectation (written now): s ~ 0.4-0.6 in both, no significant steepening in the lowest half; if anything the
lowest points sit HIGH (neighbours' lensing), i.e. shallower -> the iteration 143 flag does not survive.
