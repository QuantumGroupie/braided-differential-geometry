import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('products_c2d2.out').read(); cols=re.split(r'COL \d+ : ', raw)[1:]
print("ncols:", len(cols), " nrows:", len(re.findall(r'"([^"]*)"', cols[0])))
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    strs=re.findall(r'"([^"]*)"', blk)
    for r,s in enumerate(strs): A[r,c]=parse(s)
print("A rank:", A.rank(), " zero columns:", [c for c in range(A.ncols()) if A.column(c).is_zero()])
wts=[(-2,4),(0,2),(2,0)]
pairs=[(i,j) for i in range(1,4) for j in range(1,4)]
g={}
for c,p in enumerate(pairs):
    key=tuple(a+b for a,b in zip(wts[p[0]-1],wts[p[1]-1]))
    g.setdefault(key,[]).append(c)
tot=0
for key,idx in sorted(g.items()):
    r=A.matrix_from_columns(idx).rank(); tot+=r
    print(key, "cols", idx, "rank", r)
print("sum of block ranks:", tot)
