"""PREREG 151. Sources: Barrau, Rovelli, Vidotto 2014 (arXiv:1409.4031); CHIME/FRB Catalog 2 energetics (arXiv:2602.19335)."""
import numpy as np
mP, tP, G, c = 2.176e-8, 5.391e-44, 6.674e-11, 2.998e8
tU = 13.8e9*3.156e7
out=[]; P=lambda s="": (print(s), out.append(s))
P(f"{'k':>7} {'M_now kg':>9} {'R=2GM/c^2':>10} {'nu_emit':>10} {'E=Mc^2 erg':>11}")
for k in (1, 0.05/0.25, 1e-2, 1e-4, 1e-6, 1e-8):    # 0.2 = Barrau's 4k with k=0.05 in our convention
    M = mP*np.sqrt(tU/(k*tP)); R = 2*G*M/c**2; nu = c/R; E = M*c**2*1e7
    P(f"{k:7.0e} {M:9.1e} {R*100:8.3f}cm {nu/1e9:8.0f}GHz {E:11.1e}")
P("FRB band 0.4-8 GHz -> wavelength 4-75 cm; energies 1e37-2e42 erg (CHIME Cat 2)")
lam_frb = 0.20                                         # m, 1.4 GHz
M_need = lam_frb*c**2/(2*G); k_need = tU/tP/(M_need/mP)**2
P(f"to emit at 1.4 GHz needs M = {M_need:.1e} kg -> k = {k_need:.0e}; then Mc^2 = {M_need*c**2*1e7:.0e} erg ->"
  f" radio fraction f ~ {1e40/(M_need*c**2*1e7):.0e} to match a typical FRB")
P("repetition: a bounce happens once; many FRB sources repeat (some thousands of times) and a Galactic FRB came from"
  " magnetar SGR 1935+2154 -> bounces cannot be FRBs in general")
P("VERDICT: FRBs are NOT bounce signals (wavelength off ~1000x at the model's k; fixing it needs k ~ 2e-7"
  " and f ~ 1e-10, plus repetition contradicts). The natural bounce signal is far-infrared/sub-mm (~1 THz),"
  " one-off, ~1e47 erg x f: no survey of such transients exists -> untested, not excluded.")
open("RESULT_151_numbers.txt","w").write("\n".join(out)+"\n")
