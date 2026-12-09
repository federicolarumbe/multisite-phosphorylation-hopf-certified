"""Generic 3-site Hopf certificate builder: x rational, lam rational except lam[idx] = t; scans
for a crossing of the leading real part along t, brackets it with a rational interval, writes JSON.
usage: hopf3_make_cert_general.py candidate.npy out.json"""
import sys, json, numpy as np
from fractions import Fraction as F
from scipy.optimize import brentq
sys.path.insert(0, '.')
from multisite import build
from l1_float import l1, jac
sp_, rx, N, Y, R, Q = build(3)
z = np.load(sys.argv[1]); idx = int(z[21])
def r2(a):
    e = int(np.floor(np.log10(a))) - 1; return F(round(a/10**e))*F(10)**e
lam = [r2(a) for a in z[:9]]; x = [r2(a) for a in z[9:21]]
lf = np.array([float(a) for a in lam]); xf = np.array([float(a) for a in x])
def mr(s):
    l = lf.copy(); l[idx] = s; return np.linalg.eigvals(jac(l, xf)).real.max()
ss = np.logspace(np.log10(lf[idx]) - 1, np.log10(lf[idx]) + 1, 201); v = [mr(s) for s in ss]
cr = [(a, b) for a, b, va, vb in zip(ss, ss[1:], v, v[1:]) if va*vb < 0]
a, b = cr[0]; ts = brentq(mr, a, b, xtol=1e-14)
l = lf.copy(); l[idx] = ts; print("crossing t* ~", ts, " l1, omega (float):", l1(l, xf))
t0, t1 = r2(ts*0.97), r2(ts*1.03)
lam[idx] = None
rates = []
for j, (re, pr) in enumerate(rx):
    const = sum(int(R[j, i])*lam[i] for i in range(9) if lam[i] is not None)
    mon = F(1)
    for s, cnt in re.items(): mon *= x[sp_.index(s)]**cnt
    rates.append({"reactants": re, "products": pr, "k_const": str(const/mon), "k_slope_in_t": str(F(int(R[j, idx]))/mon)})
cert = {"network": "3-site sequential distributive phosphorylation cycle, mass action",
        "species": sp_, "x_equilibrium": {s: str(v) for s, v in zip(sp_, x)},
        "reactions": rates, "parameter": "t", "interval": [str(t0), str(t1)],
        "claim": "exactly one transversal Hopf crossing (Liu's criterion) for t in the interval"}
json.dump(cert, open(sys.argv[2], "w"), indent=1); print("interval", t0, t1)
