"""PREREG 149: space's packing resistance in (A) mass-gap objects and (B) the Sun. Inputs: SOURCES_149.md."""
import numpy as np
out=[]; P=lambda s="": (print(s), out.append(s))
P("A) MASS GAP 2.5-5 Msun -- rule: bump OR non-zero tides OR echoes => 'third class supported'")
P("  population bump? GWTC-4: gap depth consistent with zero, peaks at ~1.5 and ~9 Msun, no pile-up inside -> NO")
P("  tides? GW190814 uninformative; GW230529 primary peaks at zero (BH-like) -> NO")
P("  echoes? GWTC-3: 15 events p=0.18-0.88; no search on gap events specifically -> NO (weak: not targeted)")
P("  VERDICT A: no evidence for a third class (gap sparsely populated, consistent with ordinary NS/BH)")
P("\nB) THE SUN -- extra outward support eps cools core by ~eps; B-8 flux ~T^24 -> flux ratio ~ 1 - 24 eps")
meas, emeas = 5.16, 0.025*5.16
for name, pred in (("GS98 (high-Z)",5.46),("AGSS09 (low-Z)",4.50)):
    r = meas/pred; er = r*np.hypot(0.12, 0.025)
    eps = (1-r)/24; e = er/24
    P(f"  {name:15s}: meas/pred = {r:.3f} +/- {er:.3f} -> eps = {eps:+.4f} +/- {e:.4f}; 2-sigma upper eps < {eps+2*e:.4f}")
P("  neutrino bound (worst composition): eps < 1.2e-2  (theory 12% error dominates)")
P("  helioseismology: sound speed rms ~0.1% (c^2 ~ T/mu -> eps ~ 2e-3);"
  " published fifth-force bound |Y| <~ 1e-3 (Saltas & Christensen-Dalsgaard 2022)")
P("  VERDICT B: a constant fractional support from space larger than ~1e-3 of gravity is excluded inside the Sun")
P("\nSCALING CAVEAT (post-hoc, look-elsewhere): if resistance grows with packing, rho/rho_Planck sets its size")
rhoP = 5.155e96
for nm, rho in (("Sun core",1.5e5),("white dwarf",1e9),("neutron star core",1e18)):
    P(f"  {nm:18s}: rho/rho_Planck = {rho/rhoP:.0e}")
P("  -> a packing-scaled resistance is ~1e-79 to 1e-92 of gravity in stars: invisible; stars test only the flat version")
open("RESULT_149_numbers.txt","w").write("\n".join(out)+"\n")
