# RESULT 157: medium dimming or host stripping?
Prereg PREREG_157.md; code iter157_host.py; numbers RESULT_157_numbers.txt; classified list RESULT_157_classified.csv.
Data:
- Kourkchi & Tully 2017 groups (J/ApJ/843/16, read via VizieR CfA mirror in browser; data/sparc_groups_KT17.csv).
- 77 of 136 SPARC galaxies matched (the rest lie beyond 3500 km/s or use other names).

Mean extra-pull offset by role (dex):
- alone (N 25): +0.002 +/- 0.026
- dominant (N 34): -0.017 +/- 0.016
- satellite (N 18): -0.053 +/- 0.026
- satellite - alone: -0.056 +/- 0.036 (-1.5 sigma)
- dominant in groups of >= 5: -0.029 +/- 0.032 vs alone

Regression on 50 galaxies with both measures:
offset = -0.32 (+/- 0.12) x log(external field) - 0.033 (+/- 0.030) x [satellite]
- External-field term: -2.7 sigma. Satellite term: -1.1 sigma.
- The two predictors are unrelated in this sample (corr +0.01). The external-field trend is NOT produced by
  satellites.

Verdicts:
- Expectation (inconclusive; satellites lowest): HIT on both.
- Leaning: the effect follows how hard the surroundings pull (dimming, D) better than being a satellite (stripping,
  S). Rotation curves probe the inner disk, where little hot gas sits, so gas stripping is a weak explanation for 154.
- NOT decisive: 50 galaxies, 13 satellites, and the external-field estimates are Chae's (same as 154).

LESSON 157: the 'weaker in busier places' trend survives with satellites accounted for. Being a satellite adds at most
a small extra drop. The medium-dimming reading is favoured but not established. A larger sample (e.g. lensing split
into satellites and isolated pairs) would be needed to settle it.
