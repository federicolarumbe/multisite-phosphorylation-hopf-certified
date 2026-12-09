"""n-site sequential distributive phosphorylation cycle, mass action, reversible binding.
Kinase:      S_i + E <-> ES_i -> S_{i+1} + E     (i=0..n-1)
Phosphatase: S_{i+1} + F <-> FS_{i+1} -> S_i + F (i=0..n-1)
For n=2 this is the 12-reaction, 9-species dual futile cycle of
Conradi-Feliu-Mincheva 2019 / Vassena 2026 (A=S0,B=S1,C=S2,U=ES0,V=ES1,Y=FS1,X=FS2).

Steady-state parametrization (convex parameters / 'h trick'):
 positive steady-state fluxes are v = R @ lam, lam>0, with R the 3n extreme rays of
 ker(N) (2n reversible binding pairs + n futile cycles); concentrations x>0 are free,
 rate constants are k_j = v_j / x^{y_j}.  Jacobian J = N diag(v) Y^T diag(1/x).
"""
import numpy as np

def build(n):
    sp = [f"S{i}" for i in range(n+1)] + ["E", "F"] + [f"ES{i}" for i in range(n)] + [f"FS{i+1}" for i in range(n)]
    idx = {s: k for k, s in enumerate(sp)}
    rxns = []  # (reactant dict, product dict)
    for i in range(n):
        rxns += [({f"S{i}":1,"E":1},{f"ES{i}":1}), ({f"ES{i}":1},{f"S{i}":1,"E":1}), ({f"ES{i}":1},{f"S{i+1}":1,"E":1})]
    for i in range(n):
        rxns += [({f"S{i+1}":1,"F":1},{f"FS{i+1}":1}), ({f"FS{i+1}":1},{f"S{i+1}":1,"F":1}), ({f"FS{i+1}":1},{f"S{i}":1,"F":1})]
    m, r = len(sp), len(rxns)
    Y = np.zeros((m, r)); N = np.zeros((m, r))
    for j, (a, b) in enumerate(rxns):
        for s, c in a.items(): Y[idx[s], j] += c; N[idx[s], j] -= c
        for s, c in b.items(): N[idx[s], j] += c
    # extreme rays of the flux cone
    R = []
    for i in range(n):  # kinase binding pair i, phosphatase binding pair i
        e = np.zeros(r); e[3*i] = e[3*i+1] = 1; R.append(e)
        e = np.zeros(r); e[3*n+3*i] = e[3*n+3*i+1] = 1; R.append(e)
    for i in range(n):  # futile cycle at site i
        e = np.zeros(r); e[3*i] = e[3*i+2] = 1; e[3*n+3*i] = e[3*n+3*i+2] = 1; R.append(e)
    R = np.array(R).T
    assert np.allclose(N @ R, 0)
    assert np.linalg.matrix_rank(N) == 3*n and np.linalg.matrix_rank(R) == 3*n
    # orthonormal basis of the stoichiometric subspace
    U, S, _ = np.linalg.svd(N); Q = U[:, :3*n]
    return sp, rxns, N, Y, R, Q

def jac(N, Y, R, lam, x):
    v = R @ lam
    return N @ np.diag(v) @ Y.T @ np.diag(1.0/x)

def reduced_eigs(N, Y, R, Q, lam, x):
    J = jac(N, Y, R, lam, x)
    return np.linalg.eigvals(Q.T @ J @ Q)

def hurwitz_signs(ev):
    """c_d = prod(-ev) and Orlando: Delta_{d-1} = (-1)^{d(d-1)/2} prod_{i<j}(ev_i+ev_j) (monic)."""
    d = len(ev)
    cd = np.prod(-ev).real
    s = 1.0 + 0j; logm = 0.0
    for i in range(d):
        for j in range(i+1, d):
            z = ev[i] + ev[j]; s *= z/abs(z); logm += np.log(abs(z))
    sign = (-1)**(d*(d-1)//2) * s.real
    return np.sign(cd), np.sign(sign), logm
