"""Build the 3-site Hopf certificate: rational equilibrium x, rate constants affine in t,
and a rational interval [t0, t1] containing exactly one Hopf crossing.  Uses multisite.py."""
import sys, json, numpy as np
from fractions import Fraction as F
sys.path.insert(0, '.')
from multisite import build
sp_, rx, N, Y, R, Q = build(3)
lam = [F(1), F(9,5), F(42,5), F(16,25), None, F(33,5), F(20), F(37), F(7,25)]   # None = t (index 4)
x = [F(4,125), F(37,100), F(7,100), F(19,10), F(11), F(11,100), F(13,10), F(51,100), F(18), F(33,500), F(13), F(11,250)]
rates = []
for j, (a, b) in enumerate(rx):
    const = sum(int(R[j, i])*lam[i] for i in range(9) if lam[i] is not None)
    slope = int(R[j, 4])
    mon = F(1)
    for s, cnt in a.items(): mon *= x[sp_.index(s)]**cnt
    rates.append({"reactants": a, "products": b, "k_const": str(const/mon), "k_slope_in_t": str(F(slope)/mon)})
cert = {"network": "3-site sequential distributive phosphorylation cycle, mass action",
        "species": sp_, "x_equilibrium": {s: str(v) for s, v in zip(sp_, x)},
        "reactions": rates, "parameter": "t", "interval": ["69/10", "46/5"],
        "claim": "exactly one transversal Hopf crossing (Liu's criterion) for t in the interval"}
json.dump(cert, open("../hopf3_certificate.json", "w"), indent=1)
print(json.dumps(cert)[:600])
