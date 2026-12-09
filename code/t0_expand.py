"""Expand T0 = P5*Delta4 - P6*B1 for the 2-site cycle (dehomogenised l6 = h9 = 1) and count
negative coefficients.  B1 = c3*Delta3 - c1*c5*Delta2 + c1^3*c6, c5 = P5 - N5, c6 = P6 - N6
(P = positive-coefficient part, N = minus the negative part, in the (lam, h) parametrisation)."""
import sys, time, flint
sys.path.insert(0, '.')
from charpoly_sym import charcoeffs
try: flint.ctx.threads = 4
except Exception as e: print("threads:", e)
t = time.time()
ctx, c = charcoeffs(2)
names = ctx.names(); one = ctx.from_dict({(0,)*ctx.nvars(): 1})
sub = list(ctx.gens()); sub[names.index('l6')] = one; sub[names.index('h9')] = one
c = [ck.compose(*sub) for ck in c]
c1, c2, c3, c4, c5, c6 = c[1:]
split = lambda P: (ctx.from_dict({m: v for m, v in P.to_dict().items() if v > 0}),
                   ctx.from_dict({m: -v for m, v in P.to_dict().items() if v < 0}))
P5, N5 = split(c5); P6, N6 = split(c6)
D2 = c1*c2 - c3
D3 = c3*D2 - c1*(c1*c4 - c5)
D4 = (c1**2*c2*c6 - c1**2*c4**2 - c1*c2**2*c5 + c1*c2*c3*c4 - c1*c3*c6 + 2*c1*c4*c5
      + c2*c3*c5 - c3**2*c4 - c5**2)
print("D3 check terms", len(D3), "D4 terms", len(D4), "neg D4:", sum(1 for x in D4.coeffs() if x < 0), f"{time.time()-t:.0f}s", flush=True)
B1 = c3*D3 - c1*c5*D2 + c1**3*c6
print("B1 terms", len(B1), f"{time.time()-t:.0f}s", flush=True)
X = P6*B1; del B1
print("P6*B1 terms", len(X), f"{time.time()-t:.0f}s", flush=True)
T0 = P5*D4 - X; del X
negs = sum(1 for x in T0.coeffs() if x < 0)
print("T0 terms", len(T0), "negative coefficients:", negs, f"{time.time()-t:.0f}s", flush=True)
if negs:
    import pickle
    neg = {m: int(v) for m, v in T0.to_dict().items() if v < 0} if negs < 10**6 else None
    pickle.dump((names, neg), open("../T0_negative_terms.pkl", "wb"))
