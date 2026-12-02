import re, sys
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
cases={
 "c2d2": (3, [(-2,4),(0,2),(2,0)]),
 "c2d1": (2, [(2,-2),(0,2)]),
 "a3d2": (4, [(-1,2,-1),(1,1,-1),(-1,1,1),(1,0,1)]),
 "d4d2": (8, [(-1,2,-1,-1),(1,1,-1,-1),(-1,1,1,-1),(-1,1,-1,1),(1,0,1,-1),(1,0,-1,1),(-1,0,1,1),(1,-1,1,1)]),
}
for tag,(n,wts) in cases.items():
    raw=open(('products_a3.out' if tag=='a3d2' else 'products_%s.out'%tag)).read(); cols=re.split(r'COL \d+ : ', raw)[1:]
    A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
    for c,blk in enumerate(cols):
        for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
    pairs=[(i,j) for i in range(n) for j in range(n)]
    print(f"=== {tag}: dim(B1 x B1)={n*n}, dim B_2={A.rank()}, relations={n*n-A.rank()} ===")
    g={}
    for c,p in enumerate(pairs):
        key=tuple(a+b for a,b in zip(wts[p[0]-1],wts[p[1]-1]))
        g.setdefault(key,[]).append(c)
    for key,idx in sorted(g.items()):
        sub=A.matrix_from_columns(idx); k=len(idx)-sub.rank()
        if True:
            print(f"  block {key}: {len(idx)} products, relations {k}")
            for v in sub.right_kernel().basis():
                print("     ", {pairs[idx[i]]: v[i] for i in range(len(idx)) if v[i]!=0})
