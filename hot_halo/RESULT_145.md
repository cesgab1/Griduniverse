# RESULT 145: how much hot gas really surrounds galaxies, vs the lensing hot-gas assumption?
Prereg: PREREG_145.md. Code: iter145_compare.py. Numbers: RESULT_145_numbers.txt.
Brouwer+2021 assumed hot gas = stellar mass, isothermal, cut off at ~100 kpc ('only an order of magnitude estimate',
based on Chandra early-type galaxies; they note it is ~10x above some other compilations).
Measured hot halo gas for galaxies of similar stellar mass (total within ~250-340 kpc), in units of stellar mass:
Milky Way X-ray 0.7; Planck SZ (12 spirals) 1.5; ACT+Planck SZ 4.2; eROSITA X-ray ~2.2 (from its baryon fraction,
halo mass assumed 1.5e12); fast radio bursts ~1.5 (halo gas 35% of the cosmic share). Median 1.5x the assumption.
Inside 100 kpc the same measurements give only 0.2-0.7x -> B21's assumption is TOO HIGH close in, but TOO LOW at the
large radii (~1-3 Mpc) where the weakest-pull lensing points sit.
Verdict by the pre-registered rule (relevant radii): explanation (b), uncounted ordinary hot gas, is VIABLE.
Expectation ('inconclusive, only part is hot gas'): MISS -- at the radii that matter, measured hot gas equals or
exceeds what was needed.
Caveats: several conversions assume profile slopes and halo/stellar masses (flagged in the code); X-ray (lower) and
SZ (higher) still disagree by ~x3-6.
LESSON 145: the mild steepening of the extra pull at the weakest pulls (iterations 143-144) is accounted for by
ordinary hot gas that the standard baryon model leaves out -- no screening or fade needed. The extra pull's reach is
again effectively unbounded within the data (> several Mpc). Wider lesson: at large radii, 'missing pull' estimates
depend strongly on the hot gas count, which X-ray and SZ still disagree on.
