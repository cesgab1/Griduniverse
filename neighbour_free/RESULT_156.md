# RESULT 156: lensing dimming near neighbours, neighbour mass removed by geometry
Prereg PREREG_156.md; code iter156_inner.py; numbers RESULT_156_numbers.txt. Data: Brouwer+2021 KiDS mass bins.

INNER rings (g_bar 1.3e-13 to 1.3e-12; neighbours mostly outside the ring):
- all/isolated = 0.72 +/- 0.09, 0.88 +/- 0.09, 0.99 +/- 0.09, 0.98 +/- 0.07 (light -> heavy).
- Combined 0.906 +/- 0.040 (-2.3 sigma). Galaxies in crowds bend light ~9% LESS.
OUTER rings (control): 1.24 +/- 0.04 (+5.6 sigma higher), as expected once neighbours' mass is inside the ring.
Outer minus inner = +0.33 (5.7 sigma): the geometric split works.

Verdicts:
- Rule (inner < 1 by > 2 sigma -> dimming seen in light): MET, at 2.3 sigma.
- Expectation (inner consistent with 1): MISS.
- The pattern matches what dimming predicts: the weakest galaxies dim most (0.72), heavy ones not at all.
- This is independent of Chae's environment estimates (different data, different isolation criterion) and points the
  same way as 154 (-2.8 sigma). Two independent ~2.5-sigma hints in the same direction.

Ordinary explanation NOT excluded (post-hoc estimate):
- Galaxies in crowds are often satellites inside a bigger galaxy's surroundings. Satellites lose their own hot gas halo
  (stripping).
- Iteration 145 found hot gas ~1.5x stellar mass around isolated galaxies. That gas sits inside the inner rings, and
  the standard baryon count leaves it out.
- Losing even part of it lowers a satellite's pull by ~10-20% (deep regime ~ sqrt(mass)), the size seen. It would also
  hit low-mass galaxies hardest (they are more often satellites).
- So dimming of the medium and ordinary gas stripping make the SAME prediction here.

Discriminator for the future: dimming tracks the strength of the outside pull; stripping tracks whether the galaxy
sits INSIDE a bigger galaxy's halo. Isolated pairs of equal galaxies (strong mutual pull, no stripping host) would
separate them. That needs a pair/group catalogue.

LESSON 156: light confirms galaxies in crowds have ~10% less extra pull in their inner regions, independently of 154.
Whether that is the medium dimming or ordinary hot gas being stripped cannot yet be told apart.
