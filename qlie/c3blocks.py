import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('braid_c3.out').read().split('COL ')[1:]
pairs=[]; M=matrix(F,16,16)
for c,blk in enumerate(raw):
    head,rest=blk.split(' : ',1); pairs.append(tuple(eval(head)))
    for r,s in enumerate(re.findall(r'"([^"]*)"',rest)):
        if s!='0': M[r,c]=parse(s)
w={1:(1,0,0),2:(1,1,0),3:(1,1,1),4:(1,2,1)}
def tot(p): return tuple(x+y for x,y in zip(w[p[0]],w[p[1]]))
g={}
for i,p in enumerate(pairs): g.setdefault(tot(p),[]).append(i)
for key,idx in sorted(g.items()):
    sub=M.matrix_from_rows_and_columns(idx,idx)
    print("weight",key,"basis",[pairs[i] for i in idx])
    print("   ",sub,"  charpoly:",sub.charpoly().factor())
