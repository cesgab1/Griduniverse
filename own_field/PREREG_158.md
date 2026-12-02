# PREREG 158: our OWN estimate of each galaxy's outside pull (independent of Chae), and the dimming test redone
Committed before data.
External Newtonian pull on each SPARC galaxy (the 77 matched to Kourkchi & Tully 2017):
  g_ext = | sum_i G M_i r_hat_i / r_i^2 | over all catalogue galaxies within R_max of it (vector sum), and
  also the scalar sum (upper bound) and the single strongest neighbour.
  M_i = Upsilon_K x L_K (Upsilon_K = 0.6 Msun/Lsun; logK from the catalogue), stars only.
  Separation: same group -> projected separation at the galaxy's distance x 1.22 (statistical deprojection);
  different groups -> 3D using group-mean distances (individual distances have ~20% errors, too big for 3D).
  R_max = 5 Mpc (primary), 10 Mpc (check). e_N = g_ext / 1.2e-10 (Chae's convention).
Computation runs in the browser on the full 15,004-galaxy table (code saved as compute_field.js).
Tests:
 (1) Sanity: our log e_N vs Chae's logeN_max, Spearman rho (where both exist).
 (2) Primary: Spearman offset (iteration 154) vs our log e_N on all 77; then regression with the satellite flag (157).
Free choices (count 5): Upsilon_K, R_max, deprojection factor, vector vs scalar sum, group-mean distances.
Expectation (written now): (1) rho > 0.5; (2) negative correlation, weaker than with Chae's estimates
(rho ~ -0.2, ~1.5-2 sigma), because ours is cruder (no gas, no large-scale structure beyond R_max).
Rule: rho < 0 at > 2 sigma on 77 galaxies -> trend confirmed with an independent environment measure.
