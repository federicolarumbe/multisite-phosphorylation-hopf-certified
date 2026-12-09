"""Sanity simulation: integrate the mass-action ODE from a certificate at t = factor * t*, starting
near the equilibrium, and report the late-time oscillation amplitude of S0 (stiff solver)."""
import sys, json, numpy as np
from fractions import Fraction as F
from scipy.integrate import solve_ivp
c = json.load(open(sys.argv[1])); tval = float(sys.argv[2]); T = float(sys.argv[3])
spc = c["species"]; x0 = np.array([float(F(c["x_equilibrium"][s])) for s in spc])
rx = [( {spc.index(s): n for s, n in r["reactants"].items()}, {spc.index(s): n for s, n in r["products"].items()},
        float(F(r["k_const"]) + F(r["k_slope_in_t"])*F(tval))) for r in c["reactions"]]
def f(_, x):
    out = np.zeros(len(x))
    for re, pr, k in rx:
        v = k*np.prod([x[i]**n for i, n in re.items()])
        for i, n in re.items(): out[i] -= n*v
        for i, n in pr.items(): out[i] += n*v
    return out
print("residual at equilibrium:", np.abs(f(0, x0)).max())
y0 = x0.copy(); y0[0] *= 1.01; y0[1] -= 0.01*x0[0]   # perturb inside the same compatibility class
sol = solve_ivp(f, (0, T), y0, method='LSODA', rtol=1e-10, atol=1e-12, dense_output=True)
ts = np.linspace(0.8*T, T, 4000); s0 = sol.sol(ts)[0]
print(f"t = {tval}: late-time S0 range [{s0.min():.6g}, {s0.max():.6g}], relative amplitude {(s0.max()-s0.min())/x0[0]:.3e}")
