# RESULT 150: light, old black holes vs the bounce delay
Prereg PREREG_150.md; code iter150_light_old.py; numbers RESULT_150_numbers.txt.
Inputs:
- NGC 3201 globular-cluster black hole, minimum mass 4.53 +/- 0.21 Msun (Giesers+2019, arXiv:1909.04050).
- Cluster age 11.85 +/- 0.74 Gyr (arXiv:2406.12206).

Bound: with the cluster's age at its 2-sigma low end (10.37 Gyr), the delay must grow at least as M^1.574.
- Up from 1.541 (Gaia BH3).
- Matches the expectation (~1.57-1.58): HIT.
- Even the 'cautious' version (mass and age both 2-sigma low) gives 1.576.

Why it barely moves: the bound is logarithmic. A 7x lighter hole shifts p by only ~0.03. To push survival alone to
p >= 2, we would need a ~6e22 kg (Moon-mass) hole known to be 13.8 Gyr old, i.e. a primordial black hole.

User's p = 2 survives (k >= 4e-17 is enough).

LESSON 150: stellar black holes have done all they can. The remaining test of the spring-back is primordial holes
(bursts today at ~Moon mass for p = 2), which are not established.
