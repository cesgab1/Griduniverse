"""PREREG 159: zero-parameter test of a(z) = a_loc E(z), against constant (K). Inputs: SOURCES_159.md."""
import numpy as np
E = lambda z: np.sqrt(0.315*(1+z)**3 + 0.685)
out=[]; P=lambda s="": (print(s), out.append(s))
a_loc, s_loc = 1.13, 0.26                      # e-10; SPARC anchor and its systematic (McGaugh+2016 style)
z = np.array([0.503, 0.825, 1.047, 1.276]); a = np.array([1.990, 2.200, 2.571, 2.710]); e = np.array([0.0855, 0.105, 0.112, 0.136])
P("P2 direct threshold (MUSE-DARK bins), a in 1e-10 m/s^2:")
for zi, ai, ei in zip(z, a, e):
    P(f"  z {zi:.3f}: measured {ai:.2f} +/- {ei:.3f}; C predicts {a_loc*E(zi):.2f}; K predicts {a_loc:.2f}")
def chi2(pred, J):                               # J = d pred / d a_loc (anchor systematic, fully correlated)
    C = np.diag(e**2) + s_loc**2*np.outer(J, J); r = a - pred; return r@np.linalg.solve(C, r)
cC = chi2(a_loc*E(z), E(z)); cK = chi2(np.full(4, a_loc), np.ones(4))
P(f"  with anchor systematic: chi2 C = {cC:.1f}, K = {cK:.1f} (4 points)")
r_obs = a[-1]/a[0]; er = r_obs*np.hypot(e[-1]/a[-1], e[0]/a[0]); r_C = E(z[-1])/E(z[0])
P(f"  anchor-free SHAPE test: a(1.276)/a(0.503) = {r_obs:.3f} +/- {er:.3f}; C {r_C:.3f} ({(r_obs-r_C)/er:+.1f} sigma); K 1.000 ({(r_obs-1)/er:+.1f} sigma)")
P("P1 baryonic Tully-Fisher zero point (dex in mass at fixed speed): C predicts -log10 E(z)")
bt = [("Jeanneau+2026 (MUSE-DARK II)", 1.0, 0.00, 0.06, 0.20), ("ALPINE-CRISTAL-JWST", 5.0, -0.57, 0.20, 0.0)]
cCb = cKb = 0.0; cCs = cKs = 0.0
for nm, zz, off, st, gsys in bt:
    pC = -np.log10(E(zz)); s1 = st; s2 = np.hypot(st, gsys)
    P(f"  {nm:30s} z~{zz:.0f}: measured {off:+.2f} +/- {st:.2f} (gas-prescription sys {gsys:.2f}); C {pC:+.2f}, K +0.00"
      f" -> C off {(off-pC)/s1:+.1f} sigma (stat) / {(off-pC)/s2:+.1f} (stat+sys); K off {off/s1:+.1f} / {off/s2:+.1f}")
    cCb += ((off-pC)/s1)**2; cKb += (off/s1)**2; cCs += ((off-pC)/s2)**2; cKs += (off/s2)**2
P("  Ubler+2017: HI omitted (gas = lower limits) -> R4: counts as neither. RC100: zero point unconstrained -> excluded.")
P(f"R2 combined (threshold bins + bTFR, stat only for bTFR): chi2 C {cC+cCb:.1f}, K {cK+cKb:.1f}, Delta(K-C) {cK+cKb-cC-cCb:+.1f}")
P(f"R2 combined (bTFR with gas sys):                         chi2 C {cC+cCs:.1f}, K {cK+cKs:.1f}, Delta(K-C) {cK+cKs-cC-cCs:+.1f}")
open("RESULT_159_numbers.txt","w").write("\n".join(out)+"\n")
