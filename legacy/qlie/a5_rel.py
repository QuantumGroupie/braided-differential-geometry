import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
txt=re.sub(r'\\\n','',open('products_a5.out').read())
cols=re.split(r'COL \d+ : ', txt)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
wts=[(2,-1,0,0,0),(0,0,0,-1,2),(1,1,-1,0,0),(0,0,-1,1,1),(1,0,1,-1,0),(0,-1,1,0,1),(1,0,0,1,-1),(-1,1,0,0,1)]
pairs=[(i,j) for i in range(1,9) for j in range(1,9)]
g={}
for c,p in enumerate(pairs):
    g.setdefault(tuple(a+b for a,b in zip(wts[p[0]-1],wts[p[1]-1])),[]).append(c)
rels=[]; tot=0
for key,idx in sorted(g.items()):
    sub=A.matrix_from_columns(idx); tot+=sub.rank()
    for v in sub.right_kernel().basis():
        rels.append({pairs[idx[i]]: v[i] for i in range(len(idx)) if v[i]!=0})
print("check rank sum:",tot==A.rank()," dim B_2 =",A.rank()," relations:",len(rels))
from collections import Counter
print("by length:",Counter(len(r) for r in rels))
for r in rels:
    if len(r)<=3: print("   ",r)
