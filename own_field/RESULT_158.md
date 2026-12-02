# RESULT 158: the 'weaker in crowds' trend with OUR OWN external-field estimate
Prereg PREREG_158.md; code compute_field.js (browser, final version), iter158_ownfield.py; numbers RESULT_158_numbers.txt;
data/own_field.csv (checksum verified).

Deviation from prereg (decided before any correlation was computed): the catalogue's distance column is empty for
11,993 of 15,004 galaxies, so group distances fall back to group velocity / 75 (6,879 groups). Without this, 80% of
neighbours were silently dropped.

(1) Sanity check FAILED: our field vs Chae's: rho = +0.16 (p = 0.28, N = 50). Expectation (> 0.5): MISS.
- Ours (local galaxies within 5-10 Mpc) is typically ~100x weaker than Chae's 'max' estimate.
- Rough check: the large-scale flows of the Local Universe (~300 km/s) imply outside pulls ~1e-12 m/s^2, i.e. log e_N
  ~ -2. That is Chae's level. So Chae's estimate is dominated by LARGE-SCALE structure beyond 10 Mpc, which ours
  omits. The two measure different things.

(2) Offset vs our (local) field, 77 galaxies:
- rho = -0.11 (p = 0.36, bootstrap 95% [-0.33, +0.12]). Other versions -0.10 to -0.13.
- Regression slope -0.003 +/- 0.015 per dex (-0.2 sigma); satellite term -1.2 sigma.
- The 27 galaxies NOT in Chae's sample: rho = 0.00.
- Rule (rho < 0 at > 2 sigma): NOT MET. Expectation (weaker, ~1.5-2 sigma): MISS (weaker still: ~0.9 sigma).

Reading:
- With an independent, purely LOCAL measure of the surroundings, the 'weaker in crowds' trend is not seen.
- So either (a) the trend in 154 is driven by large-scale structure (what Chae's estimate captures), or (b) it comes
  from how Chae's estimates were built, not from the surroundings.
- The lensing hint (156: -2.3 sigma, isolation within 3 Mpc = local) does not fit (a) neatly, and stripping can
  explain it.
- Status of 'the medium dims near neighbours': DOWNGRADED from 'two ~2.5-sigma hints' to 'not confirmed by an
  independent environment measure'.
- The surviving fact from 154 is the ~20% galaxy-to-galaxy spread beyond quoted errors. Its cause is open.

LESSON 158: the independent check didn't reproduce the effect. That is exactly why we ran it. Any future claim needs a
large-scale field (from peculiar-velocity maps, e.g. Cosmicflows-4 reconstructions) computed independently.
