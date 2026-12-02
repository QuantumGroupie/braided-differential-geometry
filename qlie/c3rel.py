import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('products_c3.out').read(); cols=re.split(r'COL \d+ : ', raw)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
pairs=[(i,j) for i in range(1,5) for j in range(1,5)]
w={1:(1,0,0),2:(1,1,0),3:(1,1,1),4:(1,2,1)}
def tot(p): return tuple(x+y for x,y in zip(w[p[0]],w[p[1]]))
g={}
for c,p in enumerate(pairs): g.setdefault(tot(p),[]).append(c)
for key,idx in sorted(g.items()):
    sub=A.matrix_from_columns(idx); k=len(idx)-sub.rank()
    if k>0:
        print(f"weight {key}: {len(idx)} products, rank {sub.rank()}, relations {k}")
        for v in sub.right_kernel().basis():
            print("   ", {pairs[idx[i]]: v[i] for i in range(len(idx)) if v[i]!=0})
