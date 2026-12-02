import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('module_d4.out').read()
blocks=raw.split('GEN ')[1:]
mats={}
for blk in blocks:
    name=blk.split()[0]
    parts=re.split(r'ROW \d+ : ', blk)[1:]
    rows=[[parse(s) for s in re.findall(r'"([^"]*)"',p)] for p in parts]
    n=len(rows); M=matrix(F,n,n)
    for c,row in enumerate(rows):
        for r,v in enumerate(row): M[r,c]=v
    mats[name]=M
E1,F1,K1,E3,F3,K3,E4,F4,K4=(mats[x] for x in ["E1","F1","K1","E3","F3","K3","E4","F4","K4"])
n=E1.nrows(); print("dim =",n)
print("[E1,F1] ok:",(E1*F1-F1*E1-(K1-K1**-1)/(q-q**-1)).is_zero(),
      "[E3,F3] ok:",(E3*F3-F3*E3-(K3-K3**-1)/(q-q**-1)).is_zero(),
      "[E4,F4] ok:",(E4*F4-F4*E4-(K4-K4**-1)/(q-q**-1)).is_zero())
V=VectorSpace(F,n)
def wl(i):
    def ex(x):
        for k in range(-6,7):
            if x==q**k: return -k
        raise ValueError(x)
    return (ex(K1[i,i]),ex(K3[i,i]),ex(K4[i,i]))
wts=[wl(i) for i in range(n)]
from collections import Counter
print("weight multiplicities:", sorted(Counter(wts).items(), key=lambda t:-t[1])[:8])
def embed(vec,idxs):
    out=vector(F,n)
    for k,i in enumerate(idxs): out[i]=vec[k]
    return out
byw={}
for i,w in enumerate(wts): byw.setdefault(w,[]).append(i)
seen=[]; total=0
for lam,idxs in sorted(byw.items()):
    A=E1.matrix_from_columns(idxs); B=E3.matrix_from_columns(idxs); C=E4.matrix_from_columns(idxs)
    for v0 in (A.stack(B).stack(C)).right_kernel().basis():
        v=embed(v0,idxs)
        if seen and vector(F,v) in V.span(seen): continue
        seen.append(vector(F,v))
        S=[v]; new=[v]
        while new:
            nxt=[]
            for u in new:
                for Fm in (F1,F3,F4):
                    z=Fm*u
                    if not z.is_zero() and not any((z-t).is_zero() for t in S): nxt.append(z)
            S+=nxt; new=nxt
        d=matrix(F,S).rank(); total+=d
        print("lowest weight",lam,"-> dim",d)
print("summands:",len(seen)," total dim:",total)
