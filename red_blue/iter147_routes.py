"""PREREG 147: do measured ordinary-matter routes close the red/blue gap?"""
import numpy as np
out=[]; P=lambda s="": (print(s), out.append(s))
h_blue = 1.5
for lab, ratio in (("all radii (iteration 146)", 1.77), ("inner radii only, < 0.3 Mpc (B21: colour offset 0.19 dex)", 10**0.19)):
    req = ratio**2*(1 + h_blue)
    P(f"{lab}: K_red/K_blue {ratio:.2f} -> red need {req:.1f} x catalogue M* of ordinary mass (blue hot gas {h_blue})")
# measured routes
f_imf = (1.3, 1.5)                          # galaxy-wide stellar mass factor vs Chabrier (vD+2017 light-averaged; Cappellari+2013 at sigma 150-250)
Lx_ratio = (1.4, 2.7)                       # eRASS quiescent/star-forming CGM luminosity at log M* 10.8-11.1 (Zhang+2024)
m_ratio = tuple(np.sqrt(x) for x in Lx_ratio)  # gas mass ~ sqrt(L) for same profile/temperature (assumption)
h_red = tuple(h_blue*m for m in m_ratio)
avail = (f_imf[0] + h_red[0], f_imf[1] + h_red[1])
P(f"\nmeasured: heavier stars {f_imf[0]}-{f_imf[1]} x; quiescent/star-forming hot-gas luminosity {Lx_ratio[0]}-{Lx_ratio[1]} "
  f"-> gas mass ratio {m_ratio[0]:.2f}-{m_ratio[1]:.2f} (sqrt L, assumed) -> red hot gas {h_red[0]:.1f}-{h_red[1]:.1f} x M*")
P(f"available ordinary mass for red galaxies: {avail[0]:.1f}-{avail[1]:.1f} x catalogue M*")
for lab, ratio in (("all radii", 1.77), ("inner radii", 10**0.19)):
    req = ratio**2*(1+h_blue); hi = avail[1]
    v = "CLOSED" if hi >= req else "NOT closed" if hi < req/2 else "INCONCLUSIVE"
    P(f"   {lab}: required {req:.1f}, available up to {hi:.1f} -> {v}")
P("\nindependent reanalysis (Mistele, McGaugh, Lelli, Schombert & Li, arXiv 2310.15248): stricter isolation (4 vs 3 Mpc),"
  " early-type stellar masses x1.4, hot gas for early types (~x1.7 baryons) -> 'does not indicate a difference' down to ~1e-14 m/s^2")
open("RESULT_147_numbers.txt","w").write("\n".join(out)+"\n")
