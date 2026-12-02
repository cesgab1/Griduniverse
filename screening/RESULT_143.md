# RESULT 143: is the extra pull screened beyond some distance?
Prereg: PREREG_143.md. Code: iter143_screening.py (+ iter143_robustness.py, added AFTER the main run, labelled).
Data: Brouwer+2021 KiDS-1000 lensing rotation curves (isolated galaxies, 4 mass bins, 0.035-2.6 Mpc, full covariance).
Pre-registered fit (all radii): no screening fits as well as any screening (best L at the grid edge, 100 Mpc;
delta chi2 +0.4); 95% lower limit L > 22 Mpc (17-34 Mpc for baryon masses x0.5-x2). Short screening is strongly
excluded: L = 0.5 Mpc +536, 1 Mpc +298, 2 Mpc +130, 5 Mpc +33 in chi2. Flat extra speeds 131-211 km/s.
BUT the model fits poorly overall (chi2 161 for 60 points): a point mass + flat term is too crude near the galaxies.
Post-hoc robustness (not pre-registered): dropping inner radii improves the fit (chi2/dof ~2) and then a FINITE
L is mildly preferred: R >= 0.1 Mpc: L ~13 Mpc (2.1 sigma), 95% L > 6.9 Mpc; R >= 0.2 Mpc: L ~6 Mpc (3.7 sigma),
95% L > 4.4 Mpc. The preference depends on the cut (two cuts tried -> look-elsewhere) and on the crude model and the
isothermal velocity conversion, so it is a FLAG, not a finding.
Expectations: no short screening, L > ~1 Mpc: HIT in every variant (L > 4-34 Mpc). 'Flat to the edge': HIT in the
pre-registered fit; the post-hoc cuts hint at a slight outer decline.
LESSON 143: if the extra pull is a medium effect, its range is at least ~4-20 Mpc -- far beyond any galaxy (tens of
kpc), so nothing like a plasma's short screening. The faint hint of a slow outer decline at several Mpc deserves a
proper test with a better galaxy model and the published deprojected profiles (Mistele+2024), where neighbouring
galaxies' signal (which ADDS pull at large radii) is the main systematic.
