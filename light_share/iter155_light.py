"""PREREG 155: share of the extra pull felt by light (eta), and isolated-vs-all lensing comparison."""
import numpy as np
conv = 4*6.674e-11*1.989e30/(3.086e16)**2
S = "../screening/data/"
out=[]; P=lambda s="": (print(s), out.append(s))
def load(stem):
    d = np.loadtxt(f"{S}{stem}_Nobins.txt"); x = d[:,0]; y = d[:,1]/d[:,4]*conv
    c = np.loadtxt(f"{S}{stem}_covmatrix.txt", comments="#"); n = len(x); C = np.zeros((n,n))
    for r in c:
        i = np.argmin(abs(np.log(x/r[2]))); j = np.argmin(abs(np.log(x/r[3]))); C[i,j] = r[4]/r[6]*conv**2
    return x, y, C
a0 = 1.128e-10
gRAR = lambda gb: gb/(1-np.exp(-np.sqrt(gb/a0)))
def eta_fit(x, y, C, k, shift=0.0):
    gb = x[k]*10**shift; X = gRAR(gb)-gb; z = y[k]-gb; Ci = np.linalg.inv(C[np.ix_(k,k)])
    F = X@Ci@X; e = (X@Ci@z)/F; r = z-e*X
    return e, 1/np.sqrt(F), r@Ci@r, k.sum()
P("A) eta = share of the extra pull (from rotation curves) that light feels; 1 = full, 0.5 = half")
for stem, lab in (("Fig-4-5-C1_RAR-KiDS-isolated","standard baryons"), ("Fig-4_RAR-KiDS-isolated_hotgas","+ hot gas")):
    x, y, C = load(stem)
    for rng, k in (("g_bar >= 1e-13 (PRIMARY)", x >= 1e-13), ("all points", x > 0)):
        e, s, c2, n = eta_fit(x, y, C, k)
        lo = eta_fit(x, y, C, k, -0.1)[0]; hi = eta_fit(x, y, C, k, +0.1)[0]
        P(f"  {lab:17s} {rng:25s}: eta = {e:.3f} +/- {s:.3f} (chi2 {c2:.1f}/{n-1}); M* -0.1 dex: {lo:.3f}, +0.1 dex: {hi:.3f};"
          f" vs 0.5: {(e-0.5)/s:+.1f} sigma, vs 1: {(e-1)/s:+.1f} sigma")
# ---- B: isolated vs all, mass bins ----
def load_bins(pref, cov):
    xs, ys, es = [], [], []
    for b in range(1,5):
        d = np.loadtxt(f"data/{pref}_Massbin-{b}.txt"); xs.append(d[:,0]); ys.append(d[:,1]/d[:,4]*conv); es.append(d[:,3]/d[:,4]*conv)
    return xs, ys, es
P("\nB) isolated vs all galaxies (stellar-mass bins); ratio all/isolated of g_obs, inverse-variance mean over points")
xi, yi, ei = load_bins("Fig-9_RAR-KiDS-isolated", None); xa, ya, ea = load_bins("Fig-A4_RAR-KiDS-all", None)
tot = []
for b in range(4):
    m = (yi[b] > 0) & (ya[b] > 0) & np.isclose(xi[b], xa[b], rtol=0.05)
    r = ya[b][m]/yi[b][m]; er = r*np.hypot(ea[b][m]/ya[b][m], ei[b][m]/yi[b][m]); w = 1/er**2
    R = np.sum(w*r)/w.sum(); eR = 1/np.sqrt(w.sum()); tot.append((R, eR))
    P(f"  mass bin {b+1}: matched points {m.sum():2d}, g_bar {xi[b][m].min():.0e}-{xi[b][m].max():.0e}; all/isolated = {R:.3f} +/- {eR:.3f} ({(R-1)/eR:+.1f} sigma)")
R = np.array(tot); w = 1/R[:,1]**2; Rm = np.sum(w*R[:,0])/w.sum(); eRm = 1/np.sqrt(w.sum())
P(f"  combined: all/isolated = {Rm:.3f} +/- {eRm:.3f} ({(Rm-1)/eRm:+.1f} sigma); errors treated as independent"
  f" (conservative: 'isolated' is a subset of 'all')")
P("  rule: lower by > 2 sigma -> dimming wins; higher -> confounded by neighbours' own mass, inconclusive")
open("RESULT_155_numbers.txt","w").write("\n".join(out)+"\n")
