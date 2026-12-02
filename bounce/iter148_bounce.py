import numpy as np
mP, tP, Msun, yr = 2.176e-8, 5.391e-44, 1.989e30, 3.156e7
out=[]; P=lambda s="": (print(s), out.append(s))
def tau(M_sun, p, k=1.0): return k*(M_sun*Msun/mP)**p*tP/yr
for lab, M in (("lightest known (~3 Msun)", 3), ("Gaia BH3 (33 Msun)", 33), ("Sgr A* (4.3e6 Msun)", 4.3e6), ("M87* (6.5e9 Msun)", 6.5e9)):
    P(f"{lab:26s}: delay p=1 {tau(M,1):.1e} yr | p=2 {tau(M,2):.1e} yr | p=3 {tau(M,3):.1e} yr")
t_obs = 12e9*yr; x = np.log10(33*Msun/mP)
pmin = np.log10(t_obs/tP)/x
P(f"\nGaia BH3 survived >= 12 Gyr -> with k = 1, p >= {pmin:.2f}; for p = 1 k would need >= {12e9/tau(33,1):.0e}")
P(f"for p = 2, survival only needs k >= {12e9/tau(33,2):.0e}")
P(f"at the slowest allowed scaling (p = {pmin:.2f}), a 3 Msun hole would bounce after {12e9*(3/33)**pmin/1e9:.2f} Gyr")
M_now = mP*((13.8e9*yr)/tP)**0.5
P(f"p = 2: mass bouncing about now = {M_now:.1e} kg (Moon 7.3e22 kg) -> only primordial holes, not stellar ones")
open("RESULT_148_numbers.txt","w").write("\n".join(out)+"\n")
