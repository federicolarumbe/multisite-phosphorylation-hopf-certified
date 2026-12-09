"""Exact symbolic characteristic polynomial of the n-site cycle at ALL positive steady states.
J = N diag(R lam) Y^T diag(h), h = 1/x > 0, lam > 0.  c_k = E_k(-J) = sum_{|S|=k} h^S det(-M[S,S]),
M = N diag(R lam) Y^T.  Uses python-flint fmpz_mpoly (exact integers)."""
import sys, itertools, pickle, time
import numpy as np, flint
sys.path.insert(0, __file__.rsplit('/',1)[0])
from multisite import build

def setup(n):
    sp, rx, N, Y, R, Q = build(n)
    nl, m = R.shape[1], len(sp)
    names = tuple([f"l{i+1}" for i in range(nl)] + [f"h{i+1}" for i in range(m)])
    ctx = flint.fmpz_mpoly_ctx.get(names, 'degrevlex')
    g = ctx.gens(); lam, h = g[:nl], g[nl:]
    v = [sum(int(R[j, i])*lam[i] for i in range(nl)) for j in range(R.shape[0])]
    M = [[sum(int(N[a, j])*int(Y[b, j])*v[j] for j in range(len(v))) for b in range(m)] for a in range(m)]
    return sp, ctx, lam, h, M, 3*n

def det(A):
    """Bareiss fraction-free determinant over Z[vars]."""
    A = [row[:] for row in A]; k = len(A); sign = 1; prev = None
    if k == 0: return 1
    for p in range(k-1):
        if A[p][p] == 0:
            for r in range(p+1, k):
                if A[r][p] != 0: A[p], A[r] = A[r], A[p]; sign = -sign; break
            else: return A[0][0]*0
        for i in range(p+1, k):
            for j in range(p+1, k):
                num = A[i][j]*A[p][p] - A[i][p]*A[p][j]
                A[i][j] = num if prev is None else num // prev  # exact division (Bareiss)
        prev = A[p][p]
    return sign*A[k-1][k-1]

def charcoeffs(n):
    sp, ctx, lam, h, M, d = setup(n); m = len(sp)
    c = [ctx.from_dict({(0,)*ctx.nvars(): 1})]
    for k in range(1, d+1):
        tot = ctx.from_dict({})
        for S in itertools.combinations(range(m), k):
            D = det([[-M[a][b] for b in S] for a in S])
            if D != 0:
                hs = 1
                for a in S: hs = hs*h[a]
                tot += D*hs
        c.append(tot)
    for k in range(d+1, m+1):  # sanity: higher coefficients vanish (conservation laws)
        for S in itertools.combinations(range(m), k):
            assert det([[-M[a][b] for b in S] for a in S]) == 0
    return ctx, c

def hurwitz(c, k, d):
    """k-th leading principal minor of the Hurwitz matrix of c0 t^d + ... + cd (c0 = 1)."""
    get = lambda i: c[i] if 0 <= i <= d else c[0]*0
    return det([[get(2*j - i + 1) for j in range(k)] for i in range(k)])

if __name__ == "__main__":
    n = int(sys.argv[1]); t = time.time()
    ctx, c = charcoeffs(n)
    for k, ck in enumerate(c): print(f"c{k}: {len(ck)} terms, all coeffs > 0: {all(x > 0 for x in ck.coeffs())}", flush=True)
    print("time", time.time()-t)
    pickle.dump((ctx.names(), [ck.to_dict() for ck in c]), open(f"../charcoeffs_n{n}.pkl", "wb"))
