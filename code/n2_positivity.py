"""Steps 1 and 2 of the 2-site no-Hopf proof: coefficient signs of Delta1..Delta4 and of
N6*P5 - N5*P6 (python-flint, exact integers), in the dehomogenised coordinates l6 = h9 = 1.
c_k is bihomogeneous of bidegree (k, k) in (lam, h), so dehomogenising maps monomials one-to-one
and keeps every coefficient: "all coefficients positive" is the same statement before and after.
Expected: Delta3 196,405 terms and Delta4 11,753,259 terms, all positive; N6*P5 - N5*P6 32,130
terms, all positive.  This consolidates checks that were run inside hurwitz_fast.py, t0_expand.py
and an interactive session (the last one was not saved as a script before)."""
import sys, time, flint
sys.path.insert(0, '.')
from charpoly_sym import charcoeffs
t = time.time()
ctx, c = charcoeffs(2)
names = ctx.names(); one = ctx.from_dict({(0,)*ctx.nvars(): 1})
sub = list(ctx.gens()); sub[names.index('l6')] = one; sub[names.index('h9')] = one
c = [ck.compose(*sub) for ck in c]
c1, c2, c3, c4, c5, c6 = c[1:]
def report(name, P):
    co = P.coeffs(); neg = sum(1 for x in co if x < 0)
    print(f"{name}: {len(co)} terms, negative coefficients {neg}, all positive: {len(co) > 0 and neg == 0}", flush=True)
    return len(co) > 0 and neg == 0
for k in range(1, 7):
    report(f"c{k}", c[k])
split = lambda P: (ctx.from_dict({m: v for m, v in P.to_dict().items() if v > 0}),
                   ctx.from_dict({m: -v for m, v in P.to_dict().items() if v < 0}))
P5, N5 = split(c5); P6, N6 = split(c6)
D1 = c1
D2 = c1*c2 - c3
D3 = c3*D2 - c1*(c1*c4 - c5)
D4 = (c1**2*c2*c6 - c1**2*c4**2 - c1*c2**2*c5 + c1*c2*c3*c4 - c1*c3*c6 + 2*c1*c4*c5
      + c2*c3*c5 - c3**2*c4 - c5**2)
ok = [report("Delta1", D1), report("Delta2", D2), report("Delta3", D3), report("Delta4", D4),
      report("N6*P5 - N5*P6", N6*P5 - N5*P6)]
# the explicit formulas used above equal the Hurwitz determinants (SymPy, symbolic c1..c6)
import sympy as sp
C = sp.symbols('c0:7'); s1, s2, s3, s4, s5, s6 = C[1:]
H = lambda k: sp.expand(sp.Matrix(k, k, lambda i, j: C[2*j-i+1] if 0 <= 2*j-i+1 <= 6 else 0).det().subs(C[0], 1))
d2 = s1*s2 - s3; d3 = s3*d2 - s1*(s1*s4 - s5)
d4 = (s1**2*s2*s6 - s1**2*s4**2 - s1*s2**2*s5 + s1*s2*s3*s4 - s1*s3*s6 + 2*s1*s4*s5 + s2*s3*s5 - s3**2*s4 - s5**2)
same = all(sp.expand(H(k) - e) == 0 for k, e in [(1, s1), (2, d2), (3, d3), (4, d4)])
print("formulas for Delta1..Delta4 equal the Hurwitz determinants:", same); ok.append(same)
print("steps 1-2:", "OK" if all(ok) else "FAILED")
