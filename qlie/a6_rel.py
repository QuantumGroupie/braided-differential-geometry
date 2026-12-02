import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(eval(s,{'q':q}))
txt=re.sub(r'\\\n','',open('products_a6.out').read())
cols=re.split(r'COL \d+ : ', txt)[1:]
strs=[[t for t in re.findall(r'"([^"]*)"', blk)] for blk in cols]
ncol=len(strs); nrow=len(strs[0])
print("matrix:",nrow,"x",ncol)
data={}
for c in range(ncol):
    for r in range(nrow):
        s=strs[c][r]
        if s!='0': data[(r,c)]=parse(s)
A=matrix(F,nrow,ncol,data,sparse=True)
wts=[(2,-1,0,0,0,0),(0,0,0,0,-1,2),(1,1,-1,0,0,0),(0,0,0,-1,1,1),(1,0,1,-1,0,0),
     (0,0,-1,1,0,1),(1,0,0,1,-1,0),(0,-1,1,0,0,1),(1,0,0,0,1,-1),(-1,1,0,0,0,1)]
pairs=[(i,j) for i in range(1,11) for j in range(1,11)]
g={}
for c,p in enumerate(pairs):
    g.setdefault(tuple(a+b for a,b in zip(wts[p[0]-1],wts[p[1]-1])),[]).append(c)
rels=[]; tot=0
for key,idx in sorted(g.items()):
    sub=A[:,idx]; tot+=sub.rank()
    for v in sub.right_kernel().basis():
        rels.append({pairs[idx[i]]: v[i] for i in range(len(idx)) if v[i]!=0})
print("rank sum check:",tot==A.rank()," rank:",A.rank()," relations:",len(rels))
from collections import Counter
print("by length:",dict(Counter(len(r) for r in rels)))
# classify 2-term
q2=[r for r in rels if len(r)==2]
print("two-term with coefficient -q:",sum(1 for r in q2 if any(v==-q for v in r.values())))
print("two-term with coefficient -1:",sum(1 for r in q2 if any(v==-1 for v in r.values())))
import json
open('a6_rels.txt','w').write("\n".join(str(dict(sorted(r.items()))) for r in rels))
