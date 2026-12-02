"""Robustness (added after the main run, labelled): drop inner radii where the point-mass + flat model is crude."""
import numpy as np, runpy
ns = runpy.run_path("iter143_screening.py")
out = []
for rmin in (0.1, 0.2):
    keep = ns["Rall"] >= rmin; idx = np.where(keep)[0]
    Ci2 = np.linalg.inv(ns["C"][np.ix_(idx, idx)]); y2 = ns["y"][idx]
    def fit2(L):
        X, base = ns["design"](L); X, base = X[idx], base[idx]; r = y2 - base
        A = np.linalg.solve(X.T@Ci2@X, X.T@Ci2@r); res = r - X@A; return res@Ci2@res
    ci = fit2(np.inf); cc = np.array([fit2(L) for L in ns["Ls"]]); jb = np.argmin(cc)
    lim = ns["Ls"][np.where(cc <= cc[jb] + 2.71)[0][0]]
    out.append(f"R >= {rmin} Mpc ({len(idx)} pts): no-screening chi2 {ci:.1f}; best L {ns['Ls'][jb]:.1f} Mpc; 95% L > {lim:.1f} Mpc")
print("\n".join(out)); open("RESULT_143_robustness.txt", "w").write("\n".join(out)+"\n")
