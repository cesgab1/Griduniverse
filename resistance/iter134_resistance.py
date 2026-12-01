"""PREREG 134: release into existing flat space + drag k(r) = k0/(1+(r/rs)^2); observer at origin; c = T = 1."""
import sys, numpy as np, pandas as pd
from scipy.integrate import cumulative_trapezoid
D = sys.argv[1] if len(sys.argv) > 1 else "/home/claude/data_pplus/"
d = pd.read_csv(D+"pplus.dat", sep=r"\s+"); n = len(d)
C = np.loadtxt(D+"pplus_cov.cov", skiprows=1).reshape(n, n)
use = (d.IS_CALIBRATOR.values == 0) & (d.zHD.values > 0.0233); idx = np.where(use)[0]
Ci = np.linalg.inv(C[np.ix_(idx, idx)]); one = np.ones(len(idx))
z = d.zHD.values[idx]; zhel = d.zHEL.values[idx]; m = d.m_b_corr.values[idx]; N = len(idx)
def chi2_from_dL(dL):                       # zero point marginalised analytically (best fit)
    r = m - 5*np.log10(dL); M = (one@Ci@r)/(one@Ci@one); r = r - M
    return r@Ci@r
def dL_lcdm(Om):
    zg = np.linspace(0, 2.5, 5001); E = np.sqrt(Om*(1+zg)**3 + 1 - Om)
    chi = cumulative_trapezoid(1/E, zg, initial=0); return np.interp(z, zg, chi)*(1+zhel)
def simulate(k0, rs, nshell=500, nt=4000):
    eta = np.linspace(0.002, 6.0, nshell); p = np.sinh(eta); r = np.zeros(nshell)
    dt = 1.0/nt; R = np.empty((nt+1, nshell)); P = np.empty((nt+1, nshell)); R[0] = r; P[0] = p
    k = lambda rr: k0/(1+(rr/rs)**2) if k0 > 0 else 0*rr
    def f(rr, pp): return pp/np.sqrt(1+pp*pp), -k(rr)*pp
    for i in range(nt):                      # RK4, all shells at once
        a1, b1 = f(r, p); a2, b2 = f(r+dt/2*a1, p+dt/2*b1); a3, b3 = f(r+dt/2*a2, p+dt/2*b2); a4, b4 = f(r+dt*a3, p+dt*b3)
        r = r + dt/6*(a1+2*a2+2*a3+a4); p = p + dt/6*(b1+2*b2+2*b3+b4); R[i+1] = r; P[i+1] = p
    t = np.linspace(0, 1, nt+1)
    g = R - (1 - t)[:, None]                  # crossing of the past light cone of (r=0, t=1)
    j = np.argmax(g >= 0, axis=0); j = np.clip(j, 1, nt)
    w = -g[j-1, np.arange(nshell)]/(g[j, np.arange(nshell)] - g[j-1, np.arange(nshell)])
    re = R[j-1, np.arange(nshell)] + w*(R[j, np.arange(nshell)] - R[j-1, np.arange(nshell)])
    pe = P[j-1, np.arange(nshell)] + w*(P[j, np.arange(nshell)] - P[j-1, np.arange(nshell)])
    beta = pe/np.sqrt(1+pe*pe); zz = np.sqrt((1+beta)/(1-beta)) - 1
    return zz, re, R[-1], P[-1], np.sinh(eta)
def dL_model(k0, rs):
    zz, re, _, _, _ = simulate(k0, rs)
    if np.any(np.diff(zz) <= 0) or zz.max() < z.max(): return None
    return np.interp(z, zz, re*(1+zz)**2)*(1+zhel)/(1+z)
out = []; P_ = lambda s="": (print(s), out.append(s))
# Milne check
zz, re, *_ = simulate(0, 1)
an = zz*(1+zz/2)/(1+zz)**2*2 / 2   # analytic Milne d_A/(cT) = z(1+z/2)/(1+z)^2
P_(f"check Milne: max |d_A sim - analytic| = {np.max(np.abs(re - zz*(1+zz/2)/(1+zz)**2)):.1e} (cT units)")
lc = min((chi2_from_dL(dL_lcdm(Om)), Om) for Om in np.linspace(0.05, 0.6, 111))
mil = chi2_from_dL(dL_model(0, 1))
P_(f"N = {N} supernovae.  LambdaCDM best: chi2 = {lc[0]:.1f} at Om = {lc[1]:.3f}")
P_(f"Milne (release, no resistance): chi2 = {mil:.1f}  -> delta vs LambdaCDM = {mil-lc[0]:+.1f}")
best = (1e9, None, None); grid = []
for k0 in [0.3, 1, 2, 3, 5, 8, 12, 20, 35, 60]:
    for rs in [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0]:
        dl = dL_model(k0, rs)
        c2 = chi2_from_dL(dl) if dl is not None else np.nan
        grid.append((k0, rs, c2))
        if np.isfinite(c2) and c2 < best[0]: best = (c2, k0, rs)
P_(f"Resistance best on grid: chi2 = {best[0]:.1f} at k0*T = {best[1]}, rs = {best[2]} cT -> delta vs LambdaCDM = {best[0]-lc[0]:+.1f}")
lnN = np.log(N)
P_(f"BIC-style (add ln N = {lnN:.1f} per shape parameter): LambdaCDM {lc[0]+lnN:.1f}, Milne {mil:.1f}, resistance {best[0]+2*lnN:.1f}")
P_("\ngrid (chi2 - LambdaCDM); rows k0*T, columns rs/cT:")
rss = sorted(set(g[1] for g in grid)); P_("        " + " ".join(f"{x:7.2f}" for x in rss))
for k0 in sorted(set(g[0] for g in grid)):
    P_(f"{k0:6.1f}  " + " ".join(f"{(g[2]-lc[0]):7.1f}" if np.isfinite(g[2]) else "    nan" for g in grid if g[0] == k0))
# Q3/Q4 for the best model
zz, re, Rnow, Pnow, p0 = simulate(best[1], best[2])
vnow = Pnow/np.sqrt(1+Pnow**2); E0 = np.sqrt(1+p0**2) - 1; Enow = np.sqrt(1+Pnow**2) - 1
P_("\nbest model today: speed/(distance/T) vs Milne (=1), and motion energy kept:")
for rr in (0.05, 0.1, 0.2, 0.4, 0.6, 0.8):
    i = np.argmin(abs(Rnow - rr))
    P_(f"   r = {Rnow[i]:.2f} cT: v = {vnow[i]:.3f} c, v/(r/T) = {vnow[i]/Rnow[i]:.2f}, energy kept {Enow[i]/E0[i]*100:5.1f}%")
open("RESULT_134_numbers.txt","w").write("\n".join(out)+"\n")
