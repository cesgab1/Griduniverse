"""PREREG 153. Sources: Alvey+2020 BBN (arXiv:1910.10730) G_BBN/G0 = 0.99 +0.06/-0.05 (95.4%, with Planck Omega_b h^2);
Ooba+2017 (arXiv:1702.00742) |G_rec/G0 - 1| < 0.19% (95.45%, scalar-tensor model, Planck+BAO)."""
import numpy as np
hbarc, eV = 1.97327e-7, 1.602e-19                     # eV m
rhoP_c2 = 5.155e96*(2.998e8)**2                        # J/m^3
out=[]; P=lambda s="": (print(s), out.append(s))
P("FLAT version, G_eff = G(1 - eps):")
P(f"  BBN (t ~ 1-200 s):   G/G0 = 0.99 +0.06/-0.05 (2 sigma) -> eps in [{1-1.05:+.2f}, {1-0.94:+.2f}]  -> |eps| <~ 0.06")
P(f"  recombination:       |G/G0 - 1| < 0.0019 (2 sigma, model-dependent) -> |eps| < 0.0019")
P("  compare Sun (149): eps <~ 1e-3 (helioseismology)")
P("SCALED version, eps = rho/rho_Planck:")
for lab, T, gs in (("BBN, T = 1 MeV", 1e6, 10.75), ("recombination, T = 0.26 eV", 0.26, 3.36)):
    u = gs*np.pi**2/30*T**4/hbarc**3*eV               # J/m^3 (radiation; dominant at BBN, comparable at rec.)
    P(f"  {lab:28s}: energy density {u:.1e} J/m^3 -> eps = {u/rhoP_c2:.0e}")
Tneed = (1e-3*rhoP_c2/(106.75*np.pi**2/30*eV/hbarc**3))**0.25
P(f"  eps reaches 1e-3 only at T ~ {Tneed:.0e} eV (Planck energy 1.2e28 eV) -- far before anything we observe")
P("VERDICT: flat version bounded (BBN |eps|<~6%, CMB <0.2%); scaled version invisible in all observable epochs.")
open("RESULT_153_numbers.txt","w").write("\n".join(out)+"\n")
