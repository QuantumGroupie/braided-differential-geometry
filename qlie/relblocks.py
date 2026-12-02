import re
from sage.all import *
K = PolynomialRing(QQ,'q'); F = K.fraction_field(); q = F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('products.out').read()
cols=re.split(r'COL \d+ : ', raw)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
pairs=[(i,j) for i in range(1,7) for j in range(1,7)]
w={1:(1,0,0,0),2:(0,0,0,1),3:(1,1,0,0),4:(0,0,1,1),5:(1,1,1,0),6:(0,1,1,1)}
def tot(p): return tuple(x+y for x,y in zip(w[p[0]],w[p[1]]))
groups={}
for c,p in enumerate(pairs): groups.setdefault(tot(p),[]).append(c)
print("dim B_2 total =", A.rank())
for g,idx in sorted(groups.items()):
    sub=A.matrix_from_columns(idx)
    r=sub.rank(); k=len(idx)-r
    print(f"weight {g}: {len(idx)} products, rank {r}, relations {k}")
    if k>0:
        for v in sub.right_kernel().basis():
            terms={pairs[idx[i]]: v[i] for i in range(len(idx)) if v[i]!=0}
            print("     relation:", terms)
