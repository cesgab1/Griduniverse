# PREREG 154: is the medium patchy (strong / weak / dead regions)?
Committed before data. User idea: the medium behaves like magnetic domains -- strong in some regions, weak or dead
in others. Literal magnetism is excluded by argument (doesn't act on neutral stars, doesn't bend light, energy ~1e9 x
too small); logged in ledger. This tests the SHAPE of the idea.
Test: if the strength of the extra pull varies from place to place, galaxies with the same visible matter would show
different extra pull. Measure the galaxy-to-galaxy spread of the per-galaxy mean offset delta_g from the
radial-acceleration relation (same function and fit as iteration 135), and subtract the spread expected from
measurement nuisances:
  - distance error e_D/D (SPARC table): shifts log g_obs by -0.434 e_D/D, g_bar unchanged
  - inclination error: shifts log g_obs by 2 cot(i) e_i/ln10
  - mass-to-light scatter 0.11 dex (free choice; SPARC standard), propagated numerically per galaxy
  - velocity errors (per point)
Maximum-likelihood intrinsic spread sigma_patch, with 2-sigma upper limit.
Environment: Spearman correlation of delta_g with Chae+2021 external-field strength logeN (busy_neighbours data).
Free choices (count 4): M/L scatter 0.11 dex; quality cut Q <= 2; >= 5 points per galaxy; RAR function.
Expectation (written now): sigma_patch < ~0.05 dex (pull strength uniform to ~12% between galaxies), consistent with
zero; no environment correlation (|rho| < 0.2). If sigma_patch > 0.1 dex at > 3 sigma -> 'patchy medium supported'.
