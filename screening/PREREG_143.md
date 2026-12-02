# PREREG 143: is the extra pull 'screened' beyond some distance, like a force in a plasma?
Committed before code. Medium analogy (Coalesce): a medium can cut a force off beyond a screening length L.
Data: Brouwer et al. 2021 (KiDS-1000) lensing rotation curves, Fig. 3, isolated galaxies, 4 stellar-mass bins
(log M* edges 8.5 / 10.3 / 10.6 / 10.8 / 11.0), radius ~0.035-2.6 Mpc, full covariance (tar attached by Coalesce,
sha256 73adc2d4...). v_circ from ESD with the release's Eq. 23 and bias correction.
Model per bin: v^2(R) = G M_b / R + A * exp(-R / L)   (visible matter as a point mass beyond the galaxy; extra
pull = flat-rotation term of amplitude A, screened beyond L). A free per bin; L COMMON to all bins.
M_b: stellar mass at the bin's mid-point (log M* = 9.4, 10.45, 10.7, 10.9 -- free choice, approximate) times 1.4
for cold gas (free choice). Fit in ESD space? -> simpler: fit v^2 with errors propagated from the ESD covariance.
Output: best L and the 95% lower limit (delta chi2 = 2.71 one-sided) vs L -> infinity (no screening).
Expectations (written now): no cutoff detected; L > ~1 Mpc at 95%; the extra pull stays roughly flat to the edge of
the data. Caveat stated now: beyond ~1 Mpc neighbouring galaxies can add lensing signal even for 'isolated' lenses,
which would mimic NO screening -- so a detected lower limit is an upper bound on how quickly screening could set in,
and contamination is the main systematic.
