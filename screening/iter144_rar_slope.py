"""PREREG 144: deep slope of the KiDS lensing RAR (g_obs = 4 G ESD), full covariance, amplitude profiled."""
import numpy as np
conv = 4*6.674e-11*1.989e30/(3.086e16)**2          # ESD [Msun/pc^2] -> g_obs [m/s^2]
def load(stem):
    d = np.loadtxt(f"data/{stem}_Nobins.txt"); x = d[:, 0]; y = d[:, 1]/d[:, 4]*conv
    c = np.loadtxt(f"data/{stem}_covmatrix.txt", comments="#"); n = len(x); C = np.zeros((n, n))
    for row in c:
        i = np.argmin(abs(np.log(x/row[2]))); j = np.argmin(abs(np.log(x/row[3]))); C[i, j] = row[4]/row[6]*conv**2
    return x, y, C
def slope(x, y, C, lo, hi):
    k = (x >= lo) & (x < hi); xs, ys = x[k], y[k]; Ci = np.linalg.inv(C[np.ix_(k, k)])
    ss = np.linspace(-0.5, 2.0, 2501); chi = []
    for s in ss:
        f = xs**s; K = (f@Ci@ys)/(f@Ci@f); r = ys - K*f; chi.append(r@Ci@r)
    chi = np.array(chi); b = np.argmin(chi); ok = ss[chi <= chi[b] + 1]
    return ss[b], (ok.max() - ok.min())/2, k.sum(), chi[b]
out=[]; P=lambda s="": (print(s), out.append(s))
for stem, lab in (("Fig-4-5-C1_RAR-KiDS-isolated", "isolated, standard baryons"),
                  ("Fig-4_RAR-KiDS-isolated_hotgas", "isolated, + hot gas"),
                  ("Fig-10_RAR-KiDS-isolated-dwarfs", "isolated dwarfs")):
    x, y, C = load(stem)
    P(f"\n{lab}: g_bar {x.min():.1e}..{x.max():.1e}; g_obs/g_bar at lowest point {y[0]/x[0]:.0f}")
    for lo, hi, tag in ((1e-16, 1e-13, "deep (g_bar < 1e-13)"), (1e-16, 1e-14, "lowest half (< 1e-14)"), (1e-14, 1e-13, "upper half (1e-14..1e-13)")):
        s, e, n, c2 = slope(x, y, C, lo, hi)
        if n >= 3:
            P(f"   {tag:28s}: slope {s:.3f} +/- {e:.3f} ({n} pts, chi2 {c2:.1f}); vs 0.5: {(s-0.5)/e:+.1f} sigma; vs SPARC 0.515: {(s-0.515)/np.hypot(e,0.067):+.1f} sigma")
open("RESULT_144_numbers.txt","w").write("\n".join(out)+"\n")
