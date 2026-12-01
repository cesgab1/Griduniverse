"""PREREG 136: viscous matter-only universe, zeta ~ H^n; SN + BAO shape fit."""
import numpy as np, pandas as pd
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.optimize import minimize
P0 = "/home/claude/data_pplus/"
d = pd.read_csv(P0+"pplus.dat", sep=r"\s+"); n = len(d)
C = np.loadtxt(P0+"pplus_cov.cov", skiprows=1).reshape(n, n)
use = (d.IS_CALIBRATOR.values == 0) & (d.zHD.values > 0.0233); idx = np.where(use)[0]
Ci = np.linalg.inv(C[np.ix_(idx, idx)]); one = np.ones(len(idx))
zs = d.zHD.values[idx]; zh = d.zHEL.values[idx]; m = d.m_b_corr.values[idx]
bao = pd.read_csv("data/desi_gaussian_bao_ALL_GCcomb_mean.txt", sep=r"\s+", comment="#", header=None, names=["z","v","q"])
Bi = np.linalg.inv(np.loadtxt("data/desi_gaussian_bao_ALL_GCcomb_cov.txt"))
zg = np.linspace(0, 2.6, 2601)
def E_visc(xi, nn):
    f = lambda x, y: [-3*y[0] + 3*xi*max(y[0], 1e-12)**((nn+1)/2)]
    x = -np.log(1+zg)
    s = solve_ivp(f, (0, x[-1]), [1.0], t_eval=x, rtol=1e-8, atol=1e-10)
    if not s.success or np.any(s.y[0] <= 0): return None
    return np.sqrt(s.y[0])
def E_lcdm(Om): return np.sqrt(Om*(1+zg)**3 + 1 - Om)
def chi2(E):
    if E is None or np.any(~np.isfinite(E)): return 1e9, 1e9
    chi = cumulative_trapezoid(1/E, zg, initial=0)
    dL = np.interp(zs, zg, chi)*(1+zh)
    r = m - 5*np.log10(dL); M = (one@Ci@r)/(one@Ci@one); r = r - M; c_sn = r@Ci@r
    f = []
    for z, q in zip(bao.z, bao.q):
        ch = np.interp(z, zg, chi); Ez = np.interp(z, zg, E)
        f.append(ch if q == "DM_over_rs" else 1/Ez if q == "DH_over_rs" else (z*ch*ch/Ez)**(1/3))
    f = np.array(f); v = bao.v.values; S = (f@Bi@v)/(f@Bi@f); rb = v - S*f
    return c_sn, rb@Bi@rb
out = []; P = lambda s="": (print(s), out.append(s))
N = len(idx) + len(bao); lnN = np.log(N)
best_l = min((sum(chi2(E_lcdm(Om))), Om) for Om in np.linspace(0.15, 0.5, 141))
cs, cb = chi2(E_lcdm(best_l[1]))
P(f"LambdaCDM: Om = {best_l[1]:.3f}, chi2 = {best_l[0]:.1f} (SN {cs:.1f}, BAO {cb:.1f})")
cs, cb = chi2(E_lcdm(1.0)); mo = cs+cb
P(f"matter only: chi2 = {mo:.1f} (SN {cs:.1f}, BAO {cb:.1f}) -> delta {mo-best_l[0]:+.1f}")
P("\nviscous: best stickiness xi for each rate power n (delta chi2 vs LambdaCDM)")
rows = []
for nn in [-1.0, -0.5, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]:
    best = (1e9, None)
    for xi in np.linspace(0.0, 3.0, 121):
        t = sum(chi2(E_visc(xi, nn)))
        if t < best[0]: best = (t, xi)
    xi0 = best[1]
    r = minimize(lambda p: sum(chi2(E_visc(p[0], nn))), [xi0], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3))
    cs, cb = chi2(E_visc(r.x[0], nn)); Ev = E_visc(r.x[0], nn)
    q0 = None
    if Ev is not None:
        dE = np.gradient(Ev, zg); q0 = (1+zg[0])*dE[0]/Ev[0] - 1     # deceleration parameter today
    rows.append((nn, r.x[0], cs+cb))
    P(f"   n = {nn:+.2f} ({'thickening' if nn>0 else 'constant' if nn==0 else 'thinning'}): xi = {r.x[0]:.3f}, chi2 = {cs+cb:.1f} "
      f"(SN {cs:.1f}, BAO {cb:.1f}), delta {cs+cb-best_l[0]:+.1f}, q0 = {q0:+.2f}" if q0 is not None else f"   n={nn}: invalid")
r = minimize(lambda p: sum(chi2(E_visc(p[0], p[1]))), [rows[2][1], 0.0], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3))
cs, cb = chi2(E_visc(*r.x))
P(f"\nfree n: xi = {r.x[0]:.3f}, n = {r.x[1]:+.3f}, chi2 = {cs+cb:.1f}, delta vs LambdaCDM {cs+cb-best_l[0]:+.2f}")
# rough 1-sigma on n by profile (delta chi2 = 1)
prof = []
for nn in np.linspace(r.x[1]-1.0, r.x[1]+1.0, 41):
    rr = minimize(lambda p: sum(chi2(E_visc(p[0], nn))), [r.x[0]], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3))
    prof.append((nn, rr.fun))
prof = np.array(prof); ok = prof[:,1] <= (cs+cb)+1
P(f"   n allowed (delta chi2 < 1): {prof[ok,0].min():+.2f} to {prof[ok,0].max():+.2f}; (delta chi2 < 4): "
  f"{prof[prof[:,1] <= (cs+cb)+4,0].min():+.2f} to {prof[prof[:,1] <= (cs+cb)+4,0].max():+.2f}")
P(f"BIC: LambdaCDM {best_l[0]+2*lnN:.1f} | viscous n=0 {rows[2][2]+2*lnN:.1f} | viscous free n {cs+cb+3*lnN:.1f} | matter only {mo+lnN:.1f}"
  "   (each fit also has the free BAO scale and SN zero point)")
open("RESULT_136_numbers.txt","w").write("\n".join(out)+"\n")
