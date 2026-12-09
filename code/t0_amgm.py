"""AM-GM certificate for the few negative coefficients of T0 (2-site cycle, dehomogenised).
For each negative term -a*m, find pairs of monomials m1 = m + d, m2 = m - d (so m^2 = m1*m2) whose
T0 coefficients b1, b2 are positive; then b1*m1 + b2*m2 >= 2*sqrt(b1*b2)*m on the positive orthant.
Positive terms shared by several negative terms are split equally among them (budget b/u).
Check (exact rationals): for every negative term, (sum over its pairs of 2*sqrt(b1 b2/(u1 u2)))
>= a, verified as: the sum of floor-safe rational lower bounds of the square roots >= a.
Then T0 = (positive terms not used) + sum of nonnegative AM-GM blocks >= 0, and > 0 off a null set."""
import sys, time, pickle, itertools, flint, collections
from fractions import Fraction as F
from math import isqrt
sys.path.insert(0, '.')
from charpoly_sym import charcoeffs
t = time.time()
import json
_j = json.load(open("../T0_negative_terms.json"))
names = tuple(_j["variables"]); negs = {tuple(m): c for m, c in _j["terms"]}
print("negative terms:", len(negs), flush=True)
ctx, c = charcoeffs(2)
nv = ctx.nvars(); one = ctx.from_dict({(0,)*nv: 1})
sub = list(ctx.gens()); sub[names.index('l6')] = one; sub[names.index('h9')] = one
c = [ck.compose(*sub) for ck in c]
c1, c2, c3, c4, c5, c6 = c[1:]
split = lambda P: ({m: int(v) for m, v in P.to_dict().items() if v > 0}, {m: -int(v) for m, v in P.to_dict().items() if v < 0})
P5, N5 = split(c5); P6, N6 = split(c6)
D2 = c1*c2 - c3; D3 = c3*D2 - c1*(c1*c4 - c5)
D4 = (c1**2*c2*c6 - c1**2*c4**2 - c1*c2**2*c5 + c1*c2*c3*c4 - c1*c3*c6 + 2*c1*c4*c5 + c2*c3*c5 - c3**2*c4 - c5**2)
B1 = c3*D3 - c1*c5*D2 + c1**3*c6
D4d = {m: int(v) for m, v in D4.to_dict().items()}; del D4
B1d = {m: int(v) for m, v in B1.to_dict().items()}; del B1
print(f"dicts ready {time.time()-t:.0f}s", flush=True)
P5l = list(P5.items()); P6l = list(P6.items())
def coef(m):
    s = 0
    for mm, a in P5l:
        r = tuple(x - y for x, y in zip(m, mm))
        if min(r) >= 0: s += a*D4d.get(r, 0)
    for mm, a in P6l:
        r = tuple(x - y for x, y in zip(m, mm))
        if min(r) >= 0: s -= a*B1d.get(r, 0)
    return s
# recompute every negative coefficient by direct convolution (second method, independent of the slicing)
bad = [m for m, a in negs.items() if coef(m) != a]
assert not bad, bad
print(f"all {len(negs)} negative coefficients recomputed by direct convolution: identical", flush=True)
# candidate directions d: one or two coordinates changed by +-1 (and opposite)
dirs = set()
for i in range(nv):
    e = [0]*nv; e[i] = 1; dirs.add(tuple(e))
for i, j in itertools.combinations(range(nv), 2):
    for s in (1, -1):
        e = [0]*nv; e[i] = 1; e[j] = s; dirs.add(tuple(e))
cache = {}
def C(m):
    if m not in cache: cache[m] = coef(m)
    return cache[m]
pairs = {}
for m in negs:
    lst = []
    for d in dirs:
        m1 = tuple(x + y for x, y in zip(m, d)); m2 = tuple(x - y for x, y in zip(m, d))
        if min(m2) < 0: continue
        b1, b2 = C(m1), C(m2)
        if b1 > 0 and b2 > 0: lst.append((m1, m2))
    pairs[m] = lst
print(f"pairs found {time.time()-t:.0f}s; negatives with no pair: {sum(1 for v in pairs.values() if not v)}", flush=True)
use = collections.Counter(x for lst in pairs.values() for p in lst for x in p)
ok = 0; fails = []
for m, a in negs.items():
    a = -a; tot = F(0)
    for m1, m2 in pairs[m]:
        # 2*sqrt(X), X = b1*b2/(u1*u2): rational lower bound isqrt(N*K^2)/K etc.
        num, den = C(m1)*C(m2), use[m1]*use[m2]
        K = 10**6
        tot += F(2*isqrt(num*K*K//den), K) if num*K*K//den > 0 else 0
    if tot >= a: ok += 1
    else: fails.append((m, a, float(tot)))
print(f"AM-GM certified: {ok}/{len(negs)}; failures {len(fails)}; time {time.time()-t:.0f}s")
pickle.dump({"pairs": pairs, "use": dict(use), "coef": {k: cache[k] for k in cache}, "fails": fails}, open("../T0_amgm_certificate.pkl", "wb"))
for f_ in fails[:10]: print("FAIL", dict(zip(names, f_[0])), f_[1], f_[2])
