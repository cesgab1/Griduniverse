"""PREREG 139: R2 viscous damping of lumps if the sticky fluid clumps; R1 growth-shape test if it is smooth."""
import numpy as np
from scipy.integrate import solve_ivp
G=6.674e-11; c=2.998e8; Mpc=3.0857e22; H0=67.7e3/Mpc; h=0.677
out=[]; P=lambda s="": (print(s), out.append(s))
def bg(xi, n, zmax=1500):
    x = np.linspace(0, -np.log(1+zmax), 6000)
    s = solve_ivp(lambda t, y: [-3*y[0] + 3*xi*y[0]**((n+1)/2)], (0, x[-1]), [1.0], t_eval=x, rtol=1e-10, atol=1e-12)
    a = np.exp(s.t); E = np.sqrt(s.y[0]); return a[::-1], E[::-1]          # increasing a
def interpE(a_arr, E_arr):
    la = np.log(a_arr); lE = np.log(E_arr)
    E = lambda a: np.exp(np.interp(np.log(a), la, lE))
    dlnE = lambda a: np.interp(np.log(a), la, np.gradient(lE, la))
    return E, dlnE
xi, n = 0.657, -0.75
a_b, E_b = bg(xi, n); E, dlnE = interpE(a_b, E_b)
zeta0 = xi*H0*c**2/(8*np.pi*G); rho_c = 3*H0**2/(8*np.pi*G); nu0 = zeta0/(rho_c*c**2)*c**2  # m^2/s (pressure/c^2 bookkeeping)
nu0 = zeta0/rho_c
P(f"R2: kinematic viscosity today nu0 = {nu0:.1e} m^2/s ({nu0/(c*c/H0):.2f} x c x Hubble length)")
def gamma_over_H(kc_hMpc, a):
    k = kc_hMpc*h/Mpc
    return nu0*E(a)**(n-2)*k**2/a**2/(H0*E(a))
for kc, lab in ((0.01, "1 Gpc-scale"), (0.1, "cluster-scale (~60 Mpc)"), (1.0, "galaxy-group (~6 Mpc)"), (10.0, "galaxy (~0.6 Mpc)")):
    P(f"   k = {kc:5.2f} h/Mpc ({lab}): damping/expansion today {gamma_over_H(kc,1):.1e}, at z=3 {gamma_over_H(kc,0.25):.1e}, at z=10 {gamma_over_H(kc,1/11):.1e}")
def grow(kc, damp=True, z0=10):
    def rhs(lna, y):
        a = np.exp(lna); g = gamma_over_H(kc, a) if damp else 0.0
        return [y[1], -(2 + dlnE(a) + g)*y[1] + 1.5*y[0]]          # single clumping fluid, Omega = 1 (flat)
    s = solve_ivp(rhs, (np.log(1/(1+z0)), 0), [1/(1+z0), 1/(1+z0)], method="LSODA", rtol=1e-8, atol=1e-14)
    return s.y[0, -1]
P("   growth of a lump from z = 10 to now, damped / undamped:")
for kc, lab in ((0.01, "1 Gpc"), (0.1, "~60 Mpc"), (1.0, "~6 Mpc"), (10.0, "~0.6 Mpc")):
    P(f"     {lab:8s}: {grow(kc)/grow(kc, False):.2e}")
# ---------- R1 smooth tension: growth shape vs SDSS DR16 ----------
vl = np.array([float(l.split()[1]) for l in open("data/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8.dat") if l.strip()])
vq = np.array([float(l.split()[1]) for l in open("data/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8.dat") if l.strip()])
cl = np.loadtxt("data/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8_covtot.txt"); cq = np.loadtxt("data/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8_covtot.txt")
iL = [2, 5, 8]; zd = np.array([0.38, 0.51, 0.698, 1.48]); fd = np.r_[vl[iL], vq[2]]
Cm = np.zeros((4, 4)); Cm[:3, :3] = cl[np.ix_(iL, iL)]; Cm[3, 3] = cq[2, 2]; Ci = np.linalg.inv(Cm)
P(f"\nR1: SDSS DR16 f*sigma8 at z = {zd.tolist()}: {np.round(fd,3).tolist()}")
def fs8_shape(a_arr, E_arr):
    Ef, dl = interpE(a_arr, E_arr)
    zz = 1/a_arr - 1; Om_eff = np.median((E_arr**2/(1+zz)**3)[zz > 800])
    rhs = lambda lna, y: [y[1], -(2 + dl(np.exp(lna)))*y[1] + 1.5*Om_eff*np.exp(-3*lna)/Ef(np.exp(lna))**2*y[0]]
    lna = np.linspace(np.log(1/1001), 0, 4000)
    s = solve_ivp(rhs, (lna[0], 0), [lna[0] and 1/1001, 1/1001], t_eval=lna, rtol=1e-9, atol=1e-14)
    D = s.y[0]; f = s.y[1]/s.y[0]; a = np.exp(s.t)
    shape = np.interp(np.log(1/(1+zd)), np.log(a), f*D/D[-1])
    A = (shape@Ci@fd)/(shape@Ci@shape); r = fd - A*shape
    return r@Ci@r, A, Om_eff
for lab, (xx, nn) in (("LambdaCDM (n = -1)", (0.697, -1.0)), ("viscous n = -0.75", (0.657, -0.75)), ("viscous n = -0.5", (0.613, -0.5))):
    ab, Eb = bg(xx, nn); c2, A, Om = fs8_shape(ab, Eb)
    P(f"   {lab:20s}: clumping-matter fraction {Om:.3f}, best sigma8 today {A:.3f}, chi2 = {c2:.2f} (4 points)")
open("RESULT_139_numbers.txt","w").write("\n".join(out)+"\n")
