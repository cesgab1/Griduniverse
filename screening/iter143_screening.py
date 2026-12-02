"""PREREG 143: common screening length L for the extra pull, KiDS-1000 lensing rotation curves (Brouwer+2021 Fig.3)."""
import numpy as np
G_pc = 4.52e-30; pc_km = 3.086e13; Gv = 4.30091e-3          # pc^3/(Msun s^2); km per pc; pc (km/s)^2 / Msun
bins = []
for b in range(1, 5):
    d = np.loadtxt(f"data/Fig-3_Lensing-rotation-curves_Massbin-{b}.txt")
    R, esd, err, bias = d[:, 0], d[:, 1]/d[:, 4], d[:, 3]/d[:, 4], d[:, 4]
    bins.append((R, esd, err))
cov_raw = np.loadtxt("data/Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt", comments="#")
mins = np.unique(cov_raw[:, 0]); nR = len(bins[0][0]); N = 4*nR
C = np.zeros((N, N))
for row in cov_raw:
    m = np.where(mins == row[0])[0][0]; n = np.where(mins == row[1])[0][0]
    i = np.argmin(abs(bins[0][0] - row[2])); j = np.argmin(abs(bins[0][0] - row[3]))
    C[m*nR+i, n*nR+j] = row[4]/row[6]
print("covariance diag vs listed errors (ratio, first bin):", np.round(np.sqrt(np.diag(C))[:4]/bins[0][2][:4], 3))
Ci = np.linalg.inv(C)
Rall = np.concatenate([b[0] for b in bins]); y = np.concatenate([b[1] for b in bins])
logMs = [9.4, 10.45, 10.7, 10.9]; Mb = [1.4*10**x for x in logMs]
def esd_from_v2(v2, R): return v2/(4*G_pc*R*1e6*pc_km**2)
def design(L):
    X = np.zeros((N, 4)); base = np.zeros(N)
    for b in range(4):
        R = bins[b][0]; s = slice(b*nR, (b+1)*nR)
        base[s] = esd_from_v2(Gv*Mb[b]/(R*1e6), R)
        X[s, b] = esd_from_v2(np.exp(-R/L) if np.isfinite(L) else np.ones_like(R), R)
    return X, base
def fit(L):
    X, base = design(L); r = y - base
    A = np.linalg.solve(X.T@Ci@X, X.T@Ci@r); res = r - X@A
    return res@Ci@res, A
out=[]; P=lambda s="": (print(s), out.append(s))
c_inf, A_inf = fit(np.inf)
P(f"no screening: chi2 = {c_inf:.1f} for {N} points, 4 amplitudes; flat extra speeds (km/s) = {np.round(np.sqrt(np.clip(A_inf,0,None)),0).tolist()}")
Ls = np.logspace(-1.5, 2, 200); c2 = np.array([fit(L)[0] for L in Ls])
ib = np.argmin(c2)
P(f"best screening length L = {Ls[ib]:.2f} Mpc, chi2 = {c2[ib]:.1f} (delta vs none {c2[ib]-c_inf:+.1f})")
lim = Ls[np.where(c2 <= c2[ib] + 2.71)[0][0]]
P(f"95% lower limit (one-sided, delta chi2 2.71 from best): L > {lim:.2f} Mpc")
for L in (0.1, 0.3, 0.5, 1.0, 2.0, 5.0):
    P(f"   L = {L:4.1f} Mpc: delta chi2 vs no screening {fit(L)[0]-c_inf:+.1f}")
# baryon-mass free-choice check: masses x0.5 and x2
for f in (0.5, 2.0):
    Mb = [f*1.4*10**x for x in logMs]
    ci = fit(np.inf)[0]; cc = np.array([fit(L)[0] for L in Ls]); jb = np.argmin(cc)
    l2 = Ls[np.where(cc <= cc[jb] + 2.71)[0][0]]
    P(f"baryon masses x{f}: best L {Ls[jb]:.2f} Mpc (delta {cc[jb]-ci:+.1f}), 95% lower limit L > {l2:.2f} Mpc")
open("RESULT_143_numbers.txt","w").write("\n".join(out)+"\n")
