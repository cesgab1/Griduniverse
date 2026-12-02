"""PREREG 150. Inputs: Giesers+2019 (arXiv:1909.04050) NGC 3201 BH M sin i = 4.53 +/- 0.21 Msun;
cluster age 11.85 +/- 0.74 Gyr (arXiv:2406.12206). Gaia BH3 33 Msun ~12 Gyr (iteration 148)."""
import numpy as np
mP, tP, Msun, yr = 2.176e-8, 5.391e-44, 1.989e30, 3.156e7
out=[]; P=lambda s="": (print(s), out.append(s))
pmin = lambda M, t: np.log10(t*yr/tP)/np.log10(M*Msun/mP)
P(f"Gaia BH3 (148):             M 33 Msun, age 12 Gyr        -> p >= {pmin(33,12e9):.3f}")
for lab, M, t in (("NGC 3201 BH, central", 4.53, 11.85e9),
                  ("NGC 3201 BH, cautious", 4.53-2*0.21, 11.85e9-2*0.74e9)):
    P(f"{lab:27s}: M {M:.2f} Msun, age {t/1e9:.2f} Gyr -> p >= {pmin(M,t):.3f}")
pc = pmin(4.53, 11.85e9-1.48e9)
P(f"adopted (true mass >= 4.53, age >= 10.37 Gyr at 2 sigma): p >= {pc:.3f}")
P(f"for p = 2 (Planck star), k only needs >= {11.85e9*yr/((4.53*Msun/mP)**2*tP):.0e}")
P(f"to reach p >= 2 by survival alone you'd need a hole of {mP*(13.8e9*yr/tP)**0.5:.1e} kg seen 13.8 Gyr old")
open("RESULT_150_numbers.txt","w").write("\n".join(out)+"\n")
