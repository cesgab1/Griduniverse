# RESULT 159: falsification test of 'the threshold tracks the expansion rate' (zero free parameters)
Prereg PREREG_159.md; code iter159_falsify.py; numbers RESULT_159_numbers.txt; sources SOURCES_159.md.
Model C: a(z) = 1.13e-10 x H(z)/H0. Alternative K: constant threshold.

Evidence, rule by rule:
R1 (any robust > 3 sigma disagreement falsifies):
- Jeanneau+2026 (95 galaxies, z~1): baryonic Tully-Fisher zero point 0.00 +/- 0.06. C predicts -0.25 -> C off by
  4.2 sigma. The same data agree with K (0.0 sigma), so the 'internally inconsistent' escape does not apply.
- => FALSIFIED under the strict, pre-registered reading.
- The only rescue: their gas masses (HI from a model, median 22%; H2 from scaling relations) are wrong by ~0.2 dex in
  a COMMON direction. Their stated per-galaxy uncertainty is 0.2 dex, and with that as a common offset the tension
  drops to 1.2 sigma. Under extreme prejudice this rescue is not granted. It is recorded as the one way back.
- Direct threshold bins (MUSE-DARK RAR, 4 bins): with the anchor's systematic included, C fits (chi2 6.5/4).
  Anchor-free SHAPE: the rise from z = 0.5 to 1.3 is 1.36 +/- 0.09. C predicts 1.58 (-2.5 sigma, too slow a rise
  observed); K predicts 1.00 (+4.0 sigma).
- So even the data that favour a rising threshold rise more slowly than H(z).
R2 (C beats K by Delta chi2 > 9): MET (+28 stat only; +45 with gas sys). The data clearly do NOT like a constant
threshold either.
R3 (two independent teams support C over K): MARGINAL.
- MUSE-DARK RAR: yes.
- ALPINE z~5, 5 galaxies: C preferred (1.7 sigma off vs 2.8 sigma for K), but the authors call it tentative.
R4: Ubler+2017 omits HI -> counts as neither. RC100: unusable.

VERDICT: as a precise law (threshold proportional to H(z), no free parameters), FALSIFIED. A z~1 Tully-Fisher
measurement disagrees at 4.2 sigma, and the one survey showing a rise has the wrong shape at 2.5 sigma.
What survives (weaker, unrelated to the H(z) coincidence): the threshold is NOT obviously constant either. Something
rises with lookback time in the direct RAR fits, but the same team's Tully-Fisher work says no.
Expectation (falsified / not supported): HIT.

Numerology check: the 'a ~ c H0 / 2pi' coincidence made a sharp prediction, and it failed a sharp test. It is retired
as a law. The open empirical question (does the threshold evolve at all?) hinges on gas masses at z ~ 1, which need
direct HI measurements (SKA/MeerKAT stacking).
