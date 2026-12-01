"""PREREG 140: CMB-normalised sigma8 and f*sigma8 for LambdaCDM and thinning powers (smooth tension)."""
import numpy as np, camb
from scipy.integrate import solve_ivp
out=[]; P=lambda s="": (print(s), out.append(s))
def w_of_a(xi, n, zmax=3000):
    x = np.linspace(0, -np.log(1+zmax), 8000)
    s = solve_ivp(lambda t, y: [-3*y[0] + 3*xi*y[0]**((n+1)/2)], (0, x[-1]), [1.0], t_eval=x, rtol=1e-11, atol=1e-13)
    a = np.exp(s.t); E2 = s.y[0]; z = 1/a - 1
    Om = np.median((E2/(1+z)**3)[z > 2000])
    rT = E2 - Om*(1+z)**3
    lna = np.log(a); w = -1 - np.gradient(np.log(np.clip(rT, 1e-30, None)), lna)/3
    keep = rT > 1e-6*E2           # where the tension is negligible w is ill-defined; hold the last value
    w[~keep] = w[keep][-1]
    return a[::-1], w[::-1], Om
vl = np.array([float(l.split()[1]) for l in open("../does_it_clump/data/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8.dat") if l.strip()])
vq = np.array([float(l.split()[1]) for l in open("../does_it_clump/data/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8.dat") if l.strip()])
cl = np.loadtxt("../does_it_clump/data/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8_covtot.txt"); cq = np.loadtxt("../does_it_clump/data/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8_covtot.txt")
iL = [2, 5, 8]; zd = np.array([0.38, 0.51, 0.698, 1.48]); fd = np.r_[vl[iL], vq[2]]
Cm = np.zeros((4, 4)); Cm[:3, :3] = cl[np.ix_(iL, iL)]; Cm[3, 3] = cq[2, 2]; Ci = np.linalg.inv(Cm)
S8_wl, S8_wl_err = 0.77, 0.02
P(f"SDSS DR16 f*sigma8: {np.round(fd,3).tolist()} at z {zd.tolist()}")
for lab, xi, n in (("LambdaCDM (n = -1)", 0.697, -1.0), ("thinning n = -0.75", 0.657, -0.75), ("thinning n = -0.5", 0.613, -0.5)):
    p = camb.CAMBparams()
    if n != -1.0:                 # dark-energy behaviour must be set BEFORE H0 is solved from theta (bug fix)
        a, w, Omf = w_of_a(xi, n); p.set_dark_energy_w_a(a, w, dark_energy_model="ppf")
        wtxt = f"w_T today {w[-1]:+.3f}, at z=1 {np.interp(0.5, a, w):+.3f}"
    else:
        wtxt = "w = -1"
    p.set_cosmology(cosmomc_theta=0.0104092, ombh2=0.02237, omch2=0.1200, tau=0.0544, mnu=0.06, nnu=3.044, num_massive_neutrinos=1)
    p.InitPower.set_params(As=np.exp(3.044)*1e-10, ns=0.9649)
    zs = sorted(set([0.0] + zd.tolist()), reverse=True)
    p.set_matter_power(redshifts=zs, kmax=2.0); p.WantTransfer = True
    r = camb.get_results(p)
    zr = np.array(zs); fs8 = r.get_fsigma8(); s8 = r.get_sigma8()
    H0 = p.H0; Om = (p.ombh2 + p.omch2 + p.omnuh2)/(H0/100)**2
    s8_0 = s8[zr == 0][0]; S8 = s8_0*np.sqrt(Om/0.3)
    pred = np.array([fs8[np.argmin(abs(zr - z))] for z in zd]); d = fd - pred; c2 = d@Ci@d
    P(f"\n{lab}: {wtxt}")
    P(f"   H0 = {H0:.2f}, Om = {Om:.3f}, sigma8 = {s8_0:.3f}, S8 = {S8:.3f} (lensing {S8_wl} +/- {S8_wl_err}: {(S8-S8_wl)/S8_wl_err:+.1f} sigma)")
    P(f"   predicted f*sigma8 {np.round(pred,3).tolist()}; growth chi2 (no free amplitude) = {c2:.2f}")
open("RESULT_140_numbers.txt","w").write("\n".join(out)+"\n")
