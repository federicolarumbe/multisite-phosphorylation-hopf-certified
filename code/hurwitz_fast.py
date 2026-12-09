"""Delta_4 and Delta_5 of the 2-site cycle: Hurwitz minors as polynomials in c1..c6 (sympy, generic),
then evaluated on the exact flint polynomials c_k(lam,h).  Dehomogenised by l6 = 1, h9 = 1 (c_k is
bihomogeneous of bidegree (k,k) in (lam,h), so signs of all Hurwitz minors are unchanged)."""
import sys, time, pickle, sympy as sp, flint
sys.path.insert(0, '.')
from charpoly_sym import charcoeffs
ctx, c = charcoeffs(2)
names = ctx.names(); one = ctx.from_dict({(0,)*ctx.nvars(): 1})
sub = list(ctx.gens()); sub[names.index('l6')] = one; sub[names.index('h9')] = one
c = [ck.compose(*sub) for ck in c]
C = sp.symbols('c0:7')
H = lambda k: sp.Matrix(k, k, lambda i, j: C[2*j-i+1] if 0 <= 2*j-i+1 <= 6 else 0).det().subs(C[0], 1)
which = [int(a) for a in sys.argv[1:]] or [4, 5]
for k in which:
    expr = sp.Poly(sp.expand(H(k)), *C[1:])
    print(f"Delta{k} in c's:", expr.as_expr(), flush=True)
    t = time.time(); D = ctx.from_dict({})
    for mon, coef in expr.terms():
        term = one*int(coef)
        for i, e in enumerate(mon):
            if e: term = term * c[i+1]**e
        D += term
    negs = [x for x in D.coeffs() if x < 0]
    print(f"Delta{k}: {len(D)} terms, negative coeffs: {len(negs)}, time {time.time()-t:.1f}s", flush=True)
    pickle.dump((names, D.to_dict()), open(f"../Delta{k}_n2_dehom.pkl", "wb"))
