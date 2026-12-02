"""PREREG 152. Sources: Fixsen+1998 FIRAS CIB fit (via Hauser & Dwek 2001, astro-ph/0105550): I_nu = a (nu/nu0)^k B_nu(T),
a=1.3e-5, k=0.64, T=18.5 K, lambda0=100 um; total extragalactic background UV-mm 60-120 nW/m2/sr (same review);
Fermi-LAT EGB (Ackermann+2015, arXiv:1410.3696): >100 MeV 1.13e-5 ph/cm2/s/sr, index 2.31, cutoff 362 GeV."""
import numpy as np
from scipy.integrate import quad
h, kB, c = 6.626e-34, 1.381e-23, 2.998e8
out=[]; P=lambda s="": (print(s), out.append(s))
# --- sub-mm: integrate Fixsen fit 100-1000 um ---
a, k, T, nu0 = 1.3e-5, 0.64, 18.5, c/100e-6
B = lambda nu: 2*h*nu**3/c**2/(np.exp(h*nu/(kB*T))-1)
I_fir = quad(lambda nu: a*(nu/nu0)**k*B(nu), c/1000e-6, c/100e-6)[0]*1e9    # nW m^-2 sr^-1
P(f"CIB (FIRAS fit) integrated 100-1000 um: {I_fir:.1f} nW m^-2 sr^-1; conservative cap: total UV-mm 120")
# --- gamma: energy intensity from photon intensity ---
G_, Ec, E0 = 2.31, 362.0, 0.1                                     # GeV
shape = lambda E: E**-G_*np.exp(-E/Ec)
A = 1.13e-5/quad(shape, E0, 1e4, limit=200)[0]
I_g = A*quad(lambda E: E*shape(E), E0, 1e4, limit=200)[0]        # GeV cm^-2 s^-1 sr^-1
I_g_nW = I_g*1.602e-10*1e4*1e9                                    # -> nW m^-2 sr^-1
P(f"Fermi EGB >100 MeV energy intensity: {I_g:.2e} GeV cm^-2 s^-1 sr^-1 = {I_g_nW:.2e} nW m^-2 sr^-1")
# --- limits ---
H0 = 67.4e3/3.0857e22; rho_c = 3*H0**2/(8*np.pi*6.674e-11); u_c = rho_c*c**2
P(f"critical energy density rho_c c^2 = {u_c:.2e} J/m^3;  Omega_b = 0.049")
for lab, I in (("sub-mm (FIRAS 100-1000um)", I_fir), ("sub-mm (cap 120, all bands)", 120.0), ("gamma (Fermi EGB)", I_g_nW)):
    u = 4*np.pi*I*1e-9/c
    for z in (0, 1, 3):
        P(f"  {lab:28s} bounce at z={z}: Omega_bounced <= {u*(1+z)/u_c:.1e}  (/f)")
P("VERDICT: even crediting bounces with the WHOLE measured background, the mass that has bounced since then is"
  " <= ~1e-5 (sub-mm) or ~1e-9 (gamma) of critical density -- a negligible part of cosmic mass (baryons 0.049).")
open("RESULT_152_numbers.txt","w").write("\n".join(out)+"\n")
