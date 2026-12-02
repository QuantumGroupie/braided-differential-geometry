import re
from sage.all import *
raw = open('module_c3.out').read()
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
print("[E3,F3]=(K3-K3^-1)/(q^2-q^-2):", (E3*F3-F3*E3-(K3-K3**-1)/(q**2-q**-2)).is_zero())
print("q-Serre node2: E2^2E3-(q+q^-1)E2E3E2+E3E2^2=0:", (E2*E2*E3-(q+1/q)*E2*E3*E2+E3*E2*E2).is_zero())
print("q-Serre node3: E3^2E2-(q^2+q^-2)E3E2E3+E2E3^2=0:", (E3*E3*E2-(q**2+q**-2)*E3*E2*E3+E2*E3*E3).is_zero())
print("Serre12 [E2,[E2,E3]]=0:", (E2*(E2*E3-E3*E2)-(E2*E3-E3*E2)*E2).is_zero())
print("K2 diagonal:", K2.is_diagonal(), "K3 diagonal:", K3.is_diagonal())
from collections import Counter
wts={}
for i in range(n):
    wts[i]=(K2[i,i],K3[i,i])
print("weight mult:", sorted(Counter(wts.values()).items(), key=str))


V=VectorSpace(F,n)
def wlabel(i):
    def ex(x):
        for k in range(-8,9):
            if x==q**k: return -k
        raise ValueError(x)
    return (ex(K2[i,i]), ex(K3[i,i]))
byw={}
for i in range(n): byw.setdefault(wlabel(i),[]).append(i)
def embed(vec,idxs):
    out=vector(F,n)
    for k,i in enumerate(idxs): out[i]=vec[k]
    return out
print("weights of the basis:", [wlabel(i) for i in range(n)])
seen=[]
for lam,idxs in sorted(byw.items()):
    A=E2.matrix_from_columns(idxs); B=E3.matrix_from_columns(idxs)
    for w in (A.stack(B)).right_kernel().basis():
        v=embed(w,idxs)
        if seen and vector(F,v) in V.span(seen): continue
        seen.append(vector(F,v))
        S=[v]; new=[v]
        while new:
            nxt=[]
            for u in new:
                for Fm in (F2,F3):
                    z=Fm*u
                    if not z.is_zero() and not any((z-t).is_zero() for t in S): nxt.append(z)
            S+=nxt; new=nxt
        d=matrix(F,S).rank()
        print("lowest weight",lam,"-> submodule dim",d," vector:",{((i//4)+1,(i%4)+1):v[i] for i in range(n) if v[i]!=0})
print("total:",len(seen),"summands")
