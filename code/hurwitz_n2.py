import sys, time, pickle
sys.path.insert(0, '.')
from charpoly_sym import charcoeffs, hurwitz
ctx, c = charcoeffs(2)
neg = lambda P: sum(1 for x in P.coeffs() if x < 0)
for k in range(1, 6):
    t = time.time(); D = hurwitz(c, k, 6)
    print(f"Delta{k}: {len(D)} terms, negative coeffs: {neg(D)}, time {time.time()-t:.1f}s", flush=True)
    pickle.dump(D.to_dict(), open(f"../Delta{k}_n2.pkl", "wb"))
print("c5 neg", neg(c[5]), "c6 neg", neg(c[6]))
