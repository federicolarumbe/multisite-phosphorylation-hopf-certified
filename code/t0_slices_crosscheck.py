"""Coefficient-sign check of T0 = P5*Delta4 - P6*B1 (2-site cycle, dehomogenised l6 = h9 = 1)
in slices by the exponents of two variables, to bound memory.  For each target exponent pair (a, b)
of (v1, v2), T0_ab = sum P5_{a1 b1} D4_{a-a1, b-b1} - sum P6_{a1 b1} B1_{a-a1, b-b1}; every slice's
coefficients are the coefficients of T0 with that (a, b), so all slices >= 0  <=>  T0 >= 0 coefficientwise."""
import sys, time, flint, collections, gc
sys.path.insert(0, '.')
from charpoly_sym import charcoeffs
v1, v2 = sys.argv[1], sys.argv[2]
t = time.time()
ctx, c = charcoeffs(2)
names = ctx.names(); nv = ctx.nvars(); one = ctx.from_dict({(0,)*nv: 1})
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
B1 = c3*D3 - c1*c5*D2 + c1**3*c6
del D3, D2
i1, i2 = names.index(v1), names.index(v2)
def slices(P):
    buckets = collections.defaultdict(dict)
    for mon, co in P.to_dict().items():
        buckets[(mon[i1], mon[i2])][mon] = co
    return {k: ctx.from_dict(d) for k, d in buckets.items()}
sP5, sP6 = slices(P5), slices(P6)
sD4 = slices(D4); del D4; gc.collect()
sB1 = slices(B1); del B1; gc.collect()
print(f"setup {time.time()-t:.0f}s; slices D4 {len(sD4)}, B1 {len(sB1)}", flush=True)
targets = sorted({(a[0]+b[0], a[1]+b[1]) for a in sP5 for b in sD4} | {(a[0]+b[0], a[1]+b[1]) for a in sP6 for b in sB1})
total = 0; totneg = 0; negs_all = {}
for (A, Bx) in targets:
    S = ctx.from_dict({})
    for k, p in sP5.items():
        q = sD4.get((A-k[0], Bx-k[1]))
        if q is not None: S += p*q
    for k, p in sP6.items():
        q = sB1.get((A-k[0], Bx-k[1]))
        if q is not None: S -= p*q
    co = S.coeffs(); neg = sum(1 for x in co if x < 0)
    if neg:
        negs_all.update({m: int(cf) for m, cf in zip(S.monoms(), co) if cf < 0})
    total += len(co); totneg += neg
    print(f"slice {v1}^{A} {v2}^{Bx}: {len(co)} terms, negative {neg}, {time.time()-t:.0f}s", flush=True)
    del S, co; gc.collect()
print(f"T0 total terms {total}, negative coefficients {totneg}, time {time.time()-t:.0f}s")
import json
json.dump({"variables": list(names), "note": "negative coefficients of T0 (2-site cycle), dehomogenised l6 = h9 = 1; each entry is [exponent vector, coefficient]",
           "terms": [[[int(e) for e in m], c] for m, c in sorted((tuple(int(e) for e in m), c) for m, c in negs_all.items())]}, open("../T0_negative_terms_crosscheck.json", "w"))
