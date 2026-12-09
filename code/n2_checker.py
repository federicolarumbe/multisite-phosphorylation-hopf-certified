"""Independent SymPy checker for the 2-site no-Hopf proof (parts that do not need the big expansions).
 (a) Build the mass-action ODE from an explicit reaction list (no shared code), with rate constants
     k_j = v_j / x^{y_j}, v = R lam; check x is a steady state identically, that lam > 0 <=> v > 0 on
     ker N, and that the characteristic-polynomial coefficients equal those used by the flint expansion.
 (b) Check the generic identities: Delta5 = c5*Delta4 - c6*B1; P6*Delta5 = (N6P5 - N5P6)*Delta4 + c6*T0
     with T0 = P5*Delta4 - P6*B1; Vassena's Lemma 5.7 algebra: on p(i w) = 0, Delta2*Delta5 =
     Delta3*Delta4*w^2 - c6*Delta3^2."""
import sys, sympy as sp, pickle
sys.path.insert(0, '.')
sp_names = ['A', 'B', 'C', 'E', 'F', 'U', 'V', 'X', 'Y']   # A=S0 B=S1 C=S2, U=ES0 V=ES1 X=FS2 Y=FS1
rxn = [('A+E', 'U'), ('U', 'A+E'), ('U', 'B+E'), ('B+E', 'V'), ('V', 'B+E'), ('V', 'C+E'),
       ('C+F', 'X'), ('X', 'C+F'), ('X', 'B+F'), ('B+F', 'Y'), ('Y', 'B+F'), ('Y', 'A+F')]
X = sp.symbols(sp_names, positive=True)
cplx = lambda s: {sp_names.index(t): 1 for t in s.split('+')}
N = sp.zeros(9, 12); Ym = sp.zeros(9, 12)
for j, (a, b) in enumerate(rxn):
    for i in cplx(a): N[i, j] -= 1; Ym[i, j] += 1
    for i in cplx(b): N[i, j] += 1
lam = sp.symbols('l1:7', positive=True)
# flux basis written by hand: binding pairs and the two futile cycles
rays = {0: [0, 1], 1: [9, 10], 2: [3, 4], 3: [6, 7], 4: [0, 2, 9, 11], 5: [3, 5, 6, 8]}
# l1: A+E<->U pair, l2: B+F<->Y pair, l3: B+E<->V pair, l4: C+F<->X pair, l5: site-1 cycle, l6: site-2 cycle
v = [sum(lam[i] for i in rays if j in rays[i]) for j in range(12)]
assert all(sp.expand(e) == 0 for e in N*sp.Matrix(v)) and N.rank() == 6
print("(a) fluxes Rl are steady-state fluxes; rank N = 6, dim ker N = 6 = number of rays")
# lam_i are read off single fluxes (v2, v11, v5, v8, v3, v6), so v > 0 <=> lam > 0
assert [v[1], v[10], v[4], v[7], v[2], v[5]] == list(lam)
k = [v[j]/sp.prod([X[i]**Ym[i, j] for i in range(9)]) for j in range(12)]
Z = sp.symbols('z1:10', positive=True)   # state variables; X = steady state
f = [sum(N[i, j]*k[j]*sp.prod([Z[a]**Ym[a, j] for a in range(9)]) for j in range(12)) for i in range(9)]
assert all(sp.simplify(fi.subs(dict(zip(Z, X)))) == 0 for fi in f)
J = sp.Matrix(f).jacobian(Z).subs(dict(zip(Z, X)))
L = sp.symbols('L')
cp = sp.Poly(sp.simplify(J.charpoly(L).as_expr()), L).all_coeffs()
assert all(sp.simplify(a) == 0 for a in cp[-3:])
c_ode = [sp.expand(sp.simplify(a)) for a in cp[:7]]
# compare with flint coefficients (h_i = 1/x_i, species order identical: S0,S1,S2,E,F,ES0,ES1,FS1,FS2)
from charpoly_sym import charcoeffs
ctx, cfl = charcoeffs(2)
order = ['A', 'B', 'C', 'E', 'F', 'U', 'V', 'Y', 'X']
lmap = {'l1': lam[0], 'l2': lam[1], 'l3': lam[2], 'l4': lam[3], 'l5': lam[4], 'l6': lam[5]}
# flint ray order (multisite.build): kin pair 0, phos pair at S1 (FS1), kin pair 1, phos pair at S2 (FS2), cycle 0, cycle 1
syms = [lmap[f"l{i+1}"] for i in range(6)] + [1/X[sp_names.index(s)] for s in order]
for kk in range(1, 7):
    P = sum(int(co)*sp.prod([s**e for s, e in zip(syms, m)]) for m, co in cfl[kk].to_dict().items())
    assert sp.simplify(sp.expand(P - c_ode[kk])) == 0, kk
print("(a) c1..c6 from the ODE equal the flint coefficients exactly")
C = sp.symbols('c0:7', real=True); c1, c2, c3, c4, c5, c6 = C[1:]
H = lambda kk: sp.expand(sp.Matrix(kk, kk, lambda i, j: C[2*j-i+1] if 0 <= 2*j-i+1 <= 6 else 0).det().subs(C[0], 1))
D2, D3, D4, D5 = H(2), H(3), H(4), H(5)
B1 = c3*D3 - c1*c5*D2 + c1**3*c6
assert sp.expand(D5 - (c5*D4 - c6*B1)) == 0
P5, N5, P6, N6 = sp.symbols('P5 N5 P6 N6')
sub = {c5: P5 - N5, c6: P6 - N6}
T0 = P5*D4.subs(sub) - P6*B1.subs(sub)
assert sp.expand(P6*D5.subs(sub) - ((N6*P5 - N5*P6)*D4.subs(sub) + (P6 - N6)*T0)) == 0
print("(b) Delta5 = c5 Delta4 - c6 B1 and P6 Delta5 = (N6P5 - N5P6) Delta4 + c6 T0: identities hold")
w = sp.symbols('w', positive=True)
p = lambda z: z**6 + c1*z**5 + c2*z**4 + c3*z**3 + c4*z**2 + c5*z + c6
re_, im_ = sp.expand(p(sp.I*w)).as_real_imag()
# eliminate c6 and c5 using Re = 0, Im = 0, then check Delta2*Delta5 - (Delta3*Delta4*w^2 - c6*Delta3^2) = 0
sol = sp.solve([re_, im_], [c5, c6], dict=True)[0]
expr = sp.expand((D2*D5 - (D3*D4*w**2 - c6*D3**2)).subs(sol))
assert sp.simplify(expr) == 0
print("(b) Lemma 5.7 identity: on p(iw) = 0, Delta2 Delta5 = w^2 Delta3 Delta4 - c6 Delta3^2")
