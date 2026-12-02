import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=re.sub(r'\\\n','',open('module_a5.out').read())
blocks=raw.split('GEN ')[1:]; mats={}
for blk in blocks:
    name=blk.split()[0]
    parts=re.split(r'ROW \d+ : ', blk)[1:]
    rows=[[parse(s) for s in re.findall(r'"([^"]*)"',p)] for p in parts]
    n=len(rows); M=matrix(F,n,n)
    for c,row in enumerate(rows):
        for r,v in enumerate(row): M[r,c]=v
    mats[name]=M
E2,F2,K2,E3,F3,K3,E4,F4,K4=(mats[x] for x in ["E2","F2","K2","E3","F3","K3","E4","F4","K4"])
n=E2.nrows(); print("dim =",n)
print("[Ei,Fi] ok:", all((mats["E%d"%i]*mats["F%d"%i]-mats["F%d"%i]*mats["E%d"%i]
      -(mats["K%d"%i]-mats["K%d"%i]**-1)/(q-q**-1)).is_zero() for i in (2,3,4)))
V=VectorSpace(F,n)
def wl(i):
    def ex(x):
        for k in range(-8,9):
            if x==q**k: return -k
        raise ValueError(x)
    return tuple(ex(mats["K%d"%j][i,i]) for j in (2,3,4))
byw={}
for i in range(n): byw.setdefault(wl(i),[]).append(i)
def embed(vec,idxs):
    out=vector(F,n)
    for k,i in enumerate(idxs): out[i]=vec[k]
    return out
seen=[]; total=0
for lam,idxs in sorted(byw.items()):
    A=E2.matrix_from_columns(idxs).stack(E3.matrix_from_columns(idxs)).stack(E4.matrix_from_columns(idxs))
    for v0 in A.right_kernel().basis():
        v=embed(v0,idxs)
        if seen and vector(F,v) in V.span(seen): continue
        seen.append(vector(F,v))
        S=[v]; new=[v]
        while new:
            nxt=[]
            for u in new:
                for Fm in (F2,F3,F4):
                    z=Fm*u
                    if not z.is_zero() and not any((z-t).is_zero() for t in S): nxt.append(z)
            S+=nxt; new=nxt
        d=matrix(F,S).rank(); total+=d
        print("lowest weight",lam,"-> dim",d)
print("summands:",len(seen)," total:",total)
