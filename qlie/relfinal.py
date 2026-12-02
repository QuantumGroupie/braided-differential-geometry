import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
cases={
 "c2d2": ("products_c2d2.out", 3, [(-2,4),(0,2),(2,0)]),
 "c2d1": ("products_c2d1.out", 2, [(2,-2),(0,2)]),
 "a3d2": ("products_a3.out", 4, [(-1,2,-1),(1,1,-1),(-1,1,1),(1,0,1)]),
 "d4d2": ("products_d4d2.out", 8, [(-1,2,-1,-1),(1,1,-1,-1),(-1,1,1,-1),(-1,1,-1,1),(1,0,1,-1),(1,0,-1,1),(-1,0,1,1),(1,-1,1,1)]),
}
for tag,(fn,n,wts) in cases.items():
    raw=open(fn).read(); cols=re.split(r'COL \d+ : ', raw)[1:]
    A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
    for c,blk in enumerate(cols):
        for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
    pairs=[(i,j) for i in range(1,n+1) for j in range(1,n+1)]
    g={}
    for c,p in enumerate(pairs):
        g.setdefault(tuple(a+b for a,b in zip(wts[p[0]-1],wts[p[1]-1])),[]).append(c)
    rels=[]; tot=0
    for key,idx in sorted(g.items()):
        sub=A.matrix_from_columns(idx); tot+=sub.rank(); k=len(idx)-sub.rank()
        for v in sub.right_kernel().basis():
            rels.append((key,{pairs[idx[i]]: v[i] for i in range(len(idx)) if v[i]!=0}))
    print(f"=== {tag}: dim(B1xB1)={n*n}, dim B_2={A.rank()}, relations={n*n-A.rank()}, block ranks sum={tot} (check: {tot==A.rank()}) ===")
    for key,r in rels: print("   ", r)
