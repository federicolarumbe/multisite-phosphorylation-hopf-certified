"""Float first-Lyapunov coefficient for the n-site cycle at (lam, x) (Kuznetsov formula), and a
scan for Hopf crossings along single lam coordinates starting from random unstable-focus points."""
import sys, numpy as np
from scipy.optimize import brentq
sys.path.insert(0, '.')
from multisite import build
n = int(sys.argv[1]) if (__name__ == "__main__" and len(sys.argv) > 1) else 3
spc, rx, N, Y, R, Q = build(n); m = len(spc); d = 3*n
import sympy as sp
Ns = sp.Matrix(N.astype(int)); cols = []
for j in range(Ns.shape[1]):
    if Ns[:, cols+[j]].rank() > len(cols): cols.append(j)
K = np.array(Ns[:, cols].tolist(), dtype=float); P = np.linalg.solve(K.T@K, K.T)
def jac(lam, x): return P @ (N @ np.diag(R@lam) @ Y.T @ np.diag(1/x)) @ K
def l1(lam, x, fd=False):
    v = R@lam; k = v/np.prod(x[:, None]**Y, axis=0)
    A = jac(lam, x); ev, V = np.linalg.eig(A); i0 = np.argmin(np.abs(ev.real)/np.abs(ev)+ (ev.imag <= 0)*10)
    w = ev[i0].imag; q = V[:, i0]
    evl, W = np.linalg.eig(A.T); p = W[:, np.argmin(np.abs(evl + 1j*w))]; p = p/np.conj(np.conj(p)@q)
    def B(u, vv):
        U, Vv = K@u, K@vv; out = np.zeros(m, complex)
        for j in range(len(k)):
            idx = np.nonzero(Y[:, j])[0]
            if Y[:, j].sum() < 2: continue
            a, b = (idx[0], idx[0]) if len(idx) == 1 else idx
            out += N[:, j]*k[j]*(U[a]*Vv[b] + U[b]*Vv[a])
        return P@out
    if fd:  # finite-difference second derivative of the true vector field, as a check
        f = lambda xx: N @ (k*np.prod(xx[:, None]**Y, axis=0))
        def B(u, vv, e=1e-4):
            U, Vv = K@u, K@vv
            g = lambda a, b: f(x + a*U + b*Vv)
            # complex directions: use bilinearity on real/imag parts
            def Br(Ur, Vr):
                ff = lambda a, b: f(x + a*Ur + b*Vr)
                return (ff(e, e) - ff(e, -e) - ff(-e, e) + ff(-e, -e))/(4*e*e)
            parts = 0
            for cu, Ur in ((1, U.real), (1j, U.imag)):
                for cv, Vr in ((1, Vv.real), (1j, Vv.imag)):
                    parts = parts + cu*cv*Br(Ur, Vr)
            return P@parts
    qb = np.conj(q); I = np.eye(d)
    t1 = B(q, np.linalg.solve(A, B(q, qb))); t2 = B(qb, np.linalg.solve(2j*w*I - A, B(q, q)))
    return (np.conj(p)@(-2*t1 + t2)).real/(2*w), w
if __name__ == "__main__":
    import json
    from fractions import Fraction as F
    c = json.load(open('../hopf3_certificate.json'))
    # check on the certified point (lam index 4 = t*)
    lam = np.array([1, 9/5, 42/5, 16/25, 8.250596751777637785, 33/5, 20, 37, 7/25]); x = np.array([float(F(c["x_equilibrium"][s])) for s in spc])
    print("certified point: l1 analytic B", l1(lam, x), " finite-difference B", l1(lam, x, fd=True))
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0); res = []
    for trial in range(int(sys.argv[3]) if len(sys.argv) > 3 else 3000):
        z = rng.uniform(-3, 3, 9 + m); lam0, x0 = np.exp(z[:9]), np.exp(z[9:])
        ev = np.linalg.eigvals(jac(lam0, x0))
        if not (np.any((ev.real > 0) & (np.abs(ev.imag) > 1e-6)) and np.prod(-ev).real > 0): continue
        i = rng.integers(9)
        def mr(s):
            l = lam0.copy(); l[i] *= s; e = np.linalg.eigvals(jac(l, x0)); return e.real.max()
        ss = np.logspace(-3, 3, 121); vals = [mr(s) for s in ss]
        for a, b, va, vb in zip(ss, ss[1:], vals, vals[1:]):
            if va > 0 > vb or va < 0 < vb:
                s0 = brentq(mr, a, b, xtol=1e-13); l = lam0.copy(); l[i] *= s0
                e = np.linalg.eigvals(jac(l, x0)); j = np.argmax(e.real)
                if abs(e[j].imag) < 1e-6: continue
                v1, w = l1(l, x0); res.append((v1, w, i, l, x0))
                break
    neg = [r for r in res if r[0] < 0]
    print(f"Hopf crossings found: {len(res)}, supercritical (l1<0): {len(neg)}, subcritical: {len(res)-len(neg)}")
    if neg:
        best = min(neg, key=lambda r: r[0]/abs(r[1]))
        np.save('../n3_supercritical_candidate.npy', np.concatenate([best[3], best[4], [best[2]]]))
        print("candidate l1 =", best[0], "omega", best[1], "index", best[2])
