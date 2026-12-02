# RESULT 154: is the medium patchy (strong / weak / dead regions)?
Prereg PREREG_154.md.
Code:
- iter154_patchy.py (pre-registered)
- iter154_controls_exploratory.py (post-hoc)
Numbers: RESULT_154_numbers.txt, RESULT_154_controls_numbers.txt, RESULT_154_per_galaxy.csv.
Data: SPARC mass models; SPARC table 1 distances (data/sparc_distances.csv, read via browser from Zenodo
10.5281/zenodo.16284118, checksums verified); Chae+2021 external-field estimates (busy_neighbours/data).

1) Spread of extra pull between galaxies (136 galaxies, quality <= 2):
- Per-galaxy offsets spread 0.121 dex. Expected from distance, inclination, mass-to-light and velocity errors: about
  the same on average.
- Maximum likelihood finds an intrinsic spread sigma_patch = 0.086 dex (2-sigma range 0.067-0.107), i.e. ~22% in pull
  strength. Zero spread is rejected at 9 sigma.
- Diagnostic: the well-measured galaxies (nuisance < 0.09 dex) spread just as much (0.121) as poorly measured ones.
  Their errors (0.069) can't explain it.
- If all nuisance errors were 1.5x underestimated, sigma_patch drops to 0.064.
- Prereg threshold for 'patchy supported' (> 0.1 dex at > 3 sigma): NOT met.
- Expectation (< 0.05, consistent with zero): MISS. There is real extra spread, but it cannot be told apart from
  galaxy-specific effects we don't model, such as non-circular motions or varying mass-to-light.

2) Does the spread follow the environment? (82 galaxies with Chae external-field estimates)
- Offset vs neighbours' pull: Spearman rho = -0.31, p = 0.005 (~2.8 sigma). Bootstrap 95% [-0.51, -0.10]. The second
  field estimate gives rho -0.28; the two are strongly related, so look-elsewhere is ~1.3 tests -> ~2.6 sigma.
- Post-hoc controls: it holds after removing distance, mean acceleration, Vmax and gas fraction (partial rho = -0.32,
  p = 0.004). The offset itself does not correlate with any of those properties.
- Slope: -0.15 dex of extra pull per dex of external field. Galaxies with stronger neighbours show LESS extra pull.
- Expectation (|rho| < 0.2): MISS.

Interpretation:
- This is the 'external field effect' already claimed by Chae+2020 (arXiv:2009.11525; > 4 sigma blind test) using the
  same data and the same external-field estimates. So this is a reproduction, NOT independent confirmation.
- In the user's language: the medium is 'dimmed' where a galaxy sits in a strong outside pull, and strongest in
  isolation. That is environment-dependent strength, not random domains.
- Iteration 142 had found the per-galaxy fitted parameter too noisy. The direct offset test is more sensitive.
- The red/blue difference (146) went the same direction in spirit (red galaxies are more crowded).

Literal magnetism (discussion, logged): excluded. It doesn't act on neutral stars, doesn't bend light, and its energy
density (~1e-13 J/m^3) is ~1e9 x below what's needed.

LESSON 154: the extra pull is not perfectly uniform. Galaxies differ by ~20% beyond known errors, and part of that
difference tracks how hard their neighbours pull on them (weaker extra pull in busier places). It needs an independent
environment estimate (not Chae's) before it counts.
