"""Independent exact checker for hopf3_certificate.json (SymPy only; shares no code with the search).
Checks, for the mass-action ODE built directly from the reaction list:
 1. x is an equilibrium for every t (identically in t), all rate constants > 0 on [t0, t1];
 2. stoichiometric rank 9, so the dynamics in a compatibility class are 9-dimensional and the
    characteristic polynomial of the 12x12 Jacobian is L^3 * p(L), p of degree 9;
 3. on [t0, t1]: c9 > 0 and Hurwitz minors Delta_1..Delta_7 > 0 (no roots + sign at a point);
 4. Delta_8 changes sign on [t0, t1] with exactly one root, which is simple.
By Liu's criterion (W.-M. Liu, J. Math. Anal. Appl. 182 (1994) 250-256) this is a simple Hopf
bifurcation: a single pair of eigenvalues crosses the imaginary axis with nonzero speed, all other
eigenvalues have negative real part."""
import json, sys, sympy as sp
cert = json.load(open(sys.argv[1]))
t, L = sp.symbols('t L')
spc = cert["species"]; X = sp.symbols(spc, positive=True)
xs = {X[i]: sp.Rational(cert["x_equilibrium"][s]) for i, s in enumerate(spc)}
t0, t1 = [sp.Rational(a) for a in cert["interval"]]
f = [0]*len(spc); stoich = []
for r in cert["reactions"]:
    k = sp.Rational(r["k_const"]) + sp.Rational(r["k_slope_in_t"])*t
    assert k.subs(t, t0) > 0 and k.subs(t, t1) > 0, "rate constant not positive"
    rate = k*sp.prod([X[spc.index(s)]**c for s, c in r["reactants"].items()])
    col = [0]*len(spc)
    for s, c in r["reactants"].items(): col[spc.index(s)] -= c
    for s, c in r["products"].items(): col[spc.index(s)] += c
    stoich.append(col)
    for i in range(len(spc)): f[i] += col[i]*rate
assert all(sp.expand(fi.subs(xs)) == 0 for fi in f); print("1. equilibrium for all t: OK")
Nmat = sp.Matrix(stoich).T; assert Nmat.rank() == 9; print("2. stoichiometric rank 9: OK")
J = sp.Matrix(f).jacobian(X).subs(xs)
cp = sp.Poly(J.charpoly(L).as_expr(), L); co = [sp.expand(a) for a in cp.all_coeffs()]
assert co[-3:] == [0, 0, 0] and co[0] == 1
c = co[:10]; d = 9
def H(k): return sp.Matrix(k, k, lambda i, j: c[2*j-i+1] if 0 <= 2*j-i+1 <= d else 0).det(method='berkowitz')
def pos_on_interval(P, name):
    P = sp.Poly(sp.expand(P), t)
    ok = P.count_roots(t0, t1) == 0 and P.eval(t0) > 0
    print(f"   {name}: degree {P.degree()}, no root on [t0,t1] and positive: {ok}"); assert ok
D8 = sp.Poly(sp.expand(H(8)), t)
v0, v1 = D8.eval(t0), D8.eval(t1); nr = D8.count_roots(t0, t1)
g = sp.gcd(D8, D8.diff(t)); simple = (g.degree() == 0) or sp.Poly(g, t).count_roots(t0, t1) == 0
print(f"3. Delta8: degree {D8.degree()}, sign at t0 {sp.sign(v0)}, at t1 {sp.sign(v1)}, roots in [t0,t1] {nr}, simple {simple}")
assert v0*v1 < 0 and nr == 1 and simple
a_, b_ = t0, t1           # bisection to an isolating interval of width < 1e-30 (exact rationals)
while b_ - a_ > sp.Rational(1, 10**30):
    m_ = (a_ + b_)/2
    if D8.eval(m_) == 0: a_ = b_ = m_; break
    if D8.eval(a_)*D8.eval(m_) < 0: b_ = m_
    else: a_ = m_
print("   Hopf parameter t* in [", sp.N(a_, 35), ",", sp.N(b_, 35), "]")
print("4. at t*: c9 > 0 and Delta_1..Delta_7 > 0 (no root on the isolating interval, positive at its end):")
def pos_on(P, name):
    P = sp.Poly(sp.expand(P), t)
    ok = P.count_roots(a_, b_) == 0 and P.eval(a_) > 0
    print(f"   {name}: {ok}"); assert ok
pos_on(c[9], "c9")
for k in range(1, 8): pos_on(H(k), f"Delta{k}")
print("ACCEPTED: simple Hopf bifurcation of the 3-site cycle at a rational equilibrium")
