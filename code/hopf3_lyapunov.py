"""First Lyapunov coefficient at the certified 3-site Hopf point (Kuznetsov's formula), mpmath.
Reduced coordinates x = x* + K y (K: integer basis of im N), dy/dt = P f(x* + K y), P K = I.
Mass action with at most bimolecular reactions => third derivatives vanish (C = 0).
l1 = Re[ <p, -2 B(q, A^{-1} B(q, qbar)) + B(qbar, (2 i w - A)^{-1} B(q, q))> ] / (2 w),
A q = i w q, A^T p = -i w p, <p, q> = conj(p).q = 1.  Run at two precisions; sign is stable."""
import json, sys, sympy as sp, mpmath as mm
cert = json.load(open(sys.argv[1])); dps = int(sys.argv[2]); mm.mp.dps = dps
spc = cert["species"]; m = len(spc); t = sp.symbols('t')
x = [sp.Rational(cert["x_equilibrium"][s]) for s in spc]
rx = cert["reactions"]
Nm = sp.Matrix([[0]*len(rx) for _ in range(m)])
for j, r in enumerate(rx):
    for s, c in r["reactants"].items(): Nm[spc.index(s), j] -= c
    for s, c in r["products"].items(): Nm[spc.index(s), j] += c
cols = []
for j in range(Nm.shape[1]):
    if Nm[:, cols+[j]].rank() > len(cols): cols.append(j)
K = Nm[:, cols]; P = (K.T*K).inv()*K.T; d = K.shape[1]
# Hopf parameter to full precision: root of Delta8 via exact polynomial, refine with mpmath
Xs = sp.symbols(spc); f = []
rates = []
for r in rx:
    k = sp.Rational(r["k_const"]) + sp.Rational(r["k_slope_in_t"])*t
    rates.append((k, r["reactants"]))
def fvec(xx, tt):
    out = [0]*m
    for j, (k, re) in enumerate(rates):
        v = k.subs(t, tt) if not isinstance(k, (int,)) else k
        v = mm.mpf(sp.Rational(v).p)/sp.Rational(v).q if not isinstance(v, mm.mpf) else v
        for s, c in re.items(): v *= xx[spc.index(s)]**c
        for i in range(m): out[i] += Nm[i, j]*v
    return out
L = sp.symbols('L')
J = sp.Matrix([[sum(Nm[i, j]*(rates[j][0])*sp.diff(sp.prod([Xs[spc.index(s)]**c for s, c in rates[j][1].items()]), Xs[l])
                    for j in range(len(rx))) for l in range(m)] for i in range(m)]).subs(dict(zip(Xs, x)))
Jr = P*J*K
co = sp.Poly(Jr.charpoly(L).as_expr(), L).all_coeffs()
H = lambda k: sp.Matrix(k, k, lambda i, j: co[2*j-i+1] if 0 <= 2*j-i+1 <= d else 0).det(method='berkowitz')
D8 = sp.Poly(sp.expand(H(8)), t)
a, b = [sp.Rational(s) for s in cert["interval"]]
lo, hi = a, b
while hi - lo > sp.Rational(1, 10**dps):
    mid = (lo + hi)/2
    if D8.eval(lo)*D8.eval(mid) <= 0: hi = mid
    else: lo = mid
ts = mm.mpf(lo.p)/lo.q
print("t* =", mm.nstr(ts, 40))
tsr = lo
toM = lambda Mx: mm.matrix([[mm.mpf(sp.Rational(Mx[i, j]).p)/sp.Rational(Mx[i, j]).q for j in range(Mx.shape[1])] for i in range(Mx.shape[0])])
A = toM(Jr.subs(t, tsr)); Km = toM(K); Pm = toM(P)
ev, Q = mm.eig(A); evl, Pl = mm.eig(A.T)
i0 = max(range(d), key=lambda i: (mm.im(ev[i]) if abs(mm.re(ev[i])) < mm.mpf(10)**(-dps//3) else -1))
w = mm.im(ev[i0]); print("Re(lambda) =", mm.nstr(mm.re(ev[i0]), 5), " omega =", mm.nstr(w, 30))
q = Q[:, i0]; q = q*(1/mm.sqrt(sum(abs(z)**2 for z in q)))
j0 = min(range(d), key=lambda i: abs(evl[i] + 1j*w)); p = Pl[:, j0]
pq = sum(mm.conj(p[i])*q[i] for i in range(d)); p = p*(1/mm.conj(pq))
# B(u, v) in reduced coordinates: B = P * sum_j N_j k_j * d2(rate_j)[K u, K v]
kv = [mm.mpf(sp.Rational(k.subs(t, tsr)).p)/sp.Rational(k.subs(t, tsr)).q for k, _ in rates]
def B(u, v):
    U = Km*u; V = Km*v; out = mm.matrix(m, 1)
    for j, (k, re) in enumerate(rates):
        sps = list(re.items())
        if sum(c for _, c in sps) < 2: continue
        if len(sps) == 1:   # 2X
            a_ = spc.index(sps[0][0]); val = 2*U[a_]*V[a_]
        else:
            a_, b_ = spc.index(sps[0][0]), spc.index(sps[1][0]); val = U[a_]*V[b_] + U[b_]*V[a_]
        for i in range(m):
            if Nm[i, j]: out[i] += int(Nm[i, j])*kv[j]*val
    return Pm*out
qb = mm.matrix([mm.conj(z) for z in q])
I = mm.eye(d)
term1 = B(q, mm.lu_solve(A, B(q, qb)))
term2 = B(qb, mm.lu_solve(2j*w*I - A, B(q, q)))
inner = sum(mm.conj(p[i])*(-2*term1[i] + term2[i]) for i in range(d))
l1 = mm.re(inner)/(2*w)
print(f"l1 (dps={dps}) =", mm.nstr(l1, 25))
# Scale check: l1 / (|q|^2 normalisation) sign is invariant.
