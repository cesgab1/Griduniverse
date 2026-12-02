# RESULT 152: does the summed glow of all bounces exceed the measured sky backgrounds?
Prereg PREREG_152.md; code iter152_glow.py; numbers RESULT_152_numbers.txt.
Sources:
- FIRAS CIB fit (Fixsen+1998, via Hauser & Dwek 2001, astro-ph/0105550).
- Fermi-LAT EGB (Ackermann+2015, arXiv:1410.3696).

Backgrounds measured:
- Far-infrared/sub-mm sky glow (100-1000 um): 15.5 nW m^-2 sr^-1 (integrated from the FIRAS fit).
- Total UV-to-mm glow: 60-120.
- Gamma-ray sky glow above 100 MeV: 0.0069 nW m^-2 sr^-1. Converted from the photon count, it is ~2000x fainter in
  energy than the sub-mm glow.

Limits on the mass that has bounced (fraction of critical density, released fraction f = 1, bounce at z = 0-3).
Each credits bounces with the WHOLE background:
- sub-mm channel: <= 0.8-3.4e-6 (FIRAS band); <= 0.7-2.6e-5 with the loosest all-band cap
- gamma channel (if matter is thrown out): <= 0.4-1.5e-9
For comparison, all ordinary matter is 0.049.
Expectations: sub-mm ~1e-6 HIT; gamma 1e-8-1e-9 HIT (low end).

Caveats:
- Limits scale as 1/f.
- Bounces before ~z = 1000 would have their light thermalised; these limits don't cover that era.
- Galaxies are known to make most of both backgrounds, so true limits are tighter.

LESSON 152: if space bounces black holes back out, it has recycled at most a few parts per million (light only) or
about a part per billion (if it throws out matter) of the universe's mass since galaxies formed. The bounce idea can
still exist, but it is not a significant player in today's cosmic budget.
