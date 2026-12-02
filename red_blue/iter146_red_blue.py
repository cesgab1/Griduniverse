"""PREREG 146: amplitude ratio red/blue in the deep lensing RAR; implied extra hot gas for red galaxies."""
import numpy as np
conv = 4*6.674e-11*1.989e30/(3.086e16)**2
xs, ys = [], []
for b in (1, 2):
    d = np.loadtxt(f"data/Fig-8_RAR-KiDS-isolated_Colorbin_{b}.txt"); xs.append(d[:, 0]); ys.append(d[:, 1]/d[:, 4]*conv)
n = len(xs[0]); C = np.zeros((2*n, 2*n)); raw = np.loadtxt("data/Fig-8_RAR-KiDS-isolated_Colorbins_covmatrix.txt", comments="#")
mins = np.unique(raw[:, 0])
for r in raw:
    m = np.where(mins == r[0])[0][0]; k = np.where(mins == r[1])[0][0]
    i = np.argmin(abs(np.log(xs[0]/r[2]))); j = np.argmin(abs(np.log(xs[0]/r[3])))
    C[m*n+i, k*n+j] = r[4]/r[6]*conv**2
sel = np.r_[xs[0] < 1e-12, xs[1] < 1e-12]
x = np.r_[xs[0], xs[1]][sel]; y = np.r_[ys[0], ys[1]][sel]; isred = np.r_[np.zeros(n), np.ones(n)][sel].astype(bool)
Ci = np.linalg.inv(C[np.ix_(sel, sel)])
def chi2(ratio):
    f = np.sqrt(x)*np.where(isred, ratio, 1.0); K = (f@Ci@y)/(f@Ci@f); r = y - K*f; return r@Ci@r, K
rs = np.linspace(0.5, 3.0, 2501); c = np.array([chi2(q)[0] for q in rs]); b = np.argmin(c)
ok = rs[c <= c[b] + 1]; R, eR = rs[b], (ok.max() - ok.min())/2
out = [f"deep range g_bar < 1e-12: {sel.sum()} points (blue + red); joint chi2 {c[b]:.1f}",
       f"K_red / K_blue = {R:.3f} +/- {eR:.3f}  ({(R-1)/eR:.1f} sigma from 1); chi2 at ratio 1: +{chi2(1.0)[0]-c[b]:.1f}"]
for hb in (0.7, 1.5, 4.2):
    need = R**2*(1+hb) - 1; lo = (R-eR)**2*(1+hb) - 1; hi = (R+eR)**2*(1+hb) - 1
    out.append(f"   if blue galaxies hold {hb} x M* of uncounted hot gas: red need {need:.1f} x M* ({lo:.1f}-{hi:.1f}); "
               f"extra over blue {need-hb:+.1f} x M*")
v = R**2*(1+1.5) - 1
out.append(f"verdict (headline h_blue = 1.5): red need {v:.1f} x M* -> " + ("EXPLAINABLE" if v <= 4 else "NOT explainable" if v > 6 else "INCONCLUSIVE"))
print("\n".join(out)); open("RESULT_146_numbers.txt","w").write("\n".join(out)+"\n")
