# PREREG 135: does the galaxy extra pull depend on SHEAR, beyond acceleration? (shear-induced migration idea)
Committed before code. Coalesce's shear-thickening universe + lab fact: particles drift from high-shear to low-shear
zones, so quiet zones thicken. Prediction (migration): at the SAME baryonic acceleration, low-shear radii show MORE
extra pull than high-shear radii.
Data: SPARC mass models (Lelli+2016, MassModels_Lelli2016c.mrt, official table via a public GitHub mirror;
sha256 9108994b...244c). Mass-to-light 0.5 disk / 0.7 bulge (as before). Points with velocity error < 10% V.
Quality variant: inclination >= 30 deg (sparc_inclinations.csv from viewing_angle/).
Steps: (1) fit the standard curve g_obs = g_bar/(1 - exp(-sqrt(g_bar/a))) (a free) to all points; residual
D = log g_obs - log curve. (2) Shear measures at each radius:
  s_obs = 1 - dlnV/dlnr from the OBSERVED curve (smoothed over neighbours; 0 = rigid rotation, 1 = flat, 1.5 = Kepler)
  s_bar = 1 - dlnVbar/dlnr from the VISIBLE-matter curve (independent of g_obs, avoids circularity)
(3) within narrow g_bar bins, Spearman correlation of D with shear; combine bins; significance by resampling
WHOLE GALAXIES (points in a galaxy are not independent).
Claim a shear effect only if: same-sign correlation with BOTH s_obs and s_bar, each > 3 sigma (galaxy bootstrap), the
low-vs-high-shear difference in D > 0.05 dex, and it survives the inclination cut. Migration predicts NEGATIVE
correlation (low shear -> more boost).
Expectation (written now): no significant shear dependence (|rho| < 0.1); the curve's known residuals are small and
featureless. A noise-driven correlation with s_obs (both use V_obs) is possible; s_bar is the guard.
Free choices: smoothing width (3 points), bin width (0.2 dex), quality cut (2 variants).
