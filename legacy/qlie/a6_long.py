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
for key,idx in sorted(g.items()):
    sub=A[:,idx]
    for v in sub.right_kernel().basis():
        d={pairs[idx[i]]: v[i] for i in range(len(idx)) if v[i]!=0}
        if len(d)>2:
            print("weight",key,":",{k:str(x) for k,x in sorted(d.items())})
