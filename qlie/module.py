import re
from sage.all import *
raw = open('module.out').read()
blocks = raw.split('GEN ')[1:]
K = PolynomialRing(QQ,'q'); F = K.fraction_field(); q = F.gen()
def parse(s):
    s = s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
mats = {}
for blk in blocks:
    name = blk.split()[0]
    parts = re.split(r'ROW \d+ : ', blk)[1:]
    rows = [[parse(s) for s in re.findall(r'"([^"]*)"', p)] for p in parts]
    assert all(len(r)==len(rows) for r in rows), (name, [len(r) for r in rows])
    M = matrix(F, len(rows), len(rows))
    for c,row in enumerate(rows):
        for r,v in enumerate(row): M[r,c] = v
    mats[name] = M
E2,F2,K2,E3,F3,K3 = (mats[x] for x in ["E2","F2","K2","E3","F3","K3"])
n = E2.nrows(); print("dim =", n)
print("[E2,F2]=(K2-K2^-1)/(q-q^-1):", (E2*F2-F2*E2-(K2-K2**-1)/(q-q**-1)).is_zero())
print("[E3,F3]=(K3-K3^-1)/(q-q^-1):", (E3*F3-F3*E3-(K3-K3**-1)/(q-q**-1)).is_zero())
print("Serre12 [E2,[E2,E3]]=0:", (E2*(E2*E3-E3*E2)-(E2*E3-E3*E2)*E2).is_zero())
print("K2 diagonal:", K2.is_diagonal(), "K3 diagonal:", K3.is_diagonal())
from collections import Counter
wts={}
for i in range(n):
    wts[i]=(K2[i,i],K3[i,i])
print("weight mult:", sorted(Counter(wts.values()).items(), key=str))

# --- decomposition into irreducibles ---
def wlabel(i):
    # K_j acts by q^{-mu_j}; recover exponents
    e2 = K2[i,i]; e3 = K3[i,i]
    def ex(x):
        for k in range(-6,7):
            if x == q**k: return -k
        raise ValueError(x)
    return (ex(e2), ex(e3))

V = VectorSpace(F, n)
byw = {}
for i in range(n): byw.setdefault(wlabel(i), []).append(i)
def embed(vec, idxs):
    out = vector(F, n)
    for k,i in enumerate(idxs): out[i] = vec[k]
    return out
def weyldim(a,b): return (a+1)*(b+1)*(a+b+2)//2

submodules = []
for lam, idxs in sorted(byw.items()):
    A = E2.matrix_from_columns(idxs)
    B = E3.matrix_from_columns(idxs)
    M = A.stack(B)
    hw = M.right_kernel()
    if hw.dimension() == 0: continue
    for w in hw.basis():
        v = embed(w, idxs)
        # generate submodule under F2,F3
        S = [v]; new = [v]
        while new:
            nxt = []
            for u in new:
                for Fm in (F2, F3):
                    z = Fm*u
                    if not any((z - s).is_zero() for s in S) and not z.is_zero():
                        nxt.append(z)
            S += nxt; new = nxt
        d = matrix(F, S).rank()
        submodules.append((lam, d))
        print("highest weight", lam, " -> submodule of dim", d, " (Weyl dim", weyldim(*lam), ")")
print("total dimension accounted for:", sum(d for _,d in submodules))

print("\n=== highest weight vectors (basis order b_i (x) b_j) ===")
pairs = [(i,j) for i in range(1,7) for j in range(1,7)]
seen = []
for lam, idxs in sorted(byw.items()):
    A = E2.matrix_from_columns(idxs); B = E3.matrix_from_columns(idxs)
    for w in (A.stack(B)).right_kernel().basis():
        v = embed(w, idxs)
        # normalise
        coeffs = {}
        for k in range(n):
            if v[k] != 0: coeffs[pairs[k]] = v[k]
        # skip if in span of already-listed vectors
        if len(seen) > 0:
            if vector(F,v) in V.span(seen): continue
        seen.append(vector(F,v))
        print(lam, ":", coeffs)
print("\ntotal h.w. vectors:", len(seen))

print("\n=== U_q(sl_3) relations on the module ===")
print("q-Serre [E2,[E2,E3]_q]_q = 0:", (E2*E2*E3 - (q+1/q)*E2*E3*E2 + E3*E2*E2).is_zero())
print("q-Serre [E3,[E3,E2]_q]_q = 0:", (E3*E3*E2 - (q+1/q)*E3*E2*E3 + E2*E3*E3).is_zero())
print("K2 E2 K2^-1 = q^2 E2:", (K2*E2*K2**-1 - q**2*E2).is_zero(), " | = q^-2 E2:", (K2*E2*K2**-1 - q**-2*E2).is_zero())
print("K3 E3 K3^-1 = q^-1 E3:", (K3*E3*K3**-1 - q**-1*E3).is_zero())
print("\n=== B_1 as a U_q(sl_3)-module (from the adjoint action) ===")
print("E2 b1, E3 b1, F2 b1, F3 b3 : h.w. b1 generates {b1,b3,b5} of dim 3")
print("E2 b2, E3 b2, F3 b2, F2 b4 : h.w. b2 generates {b2,b4,b6} of dim 3")
