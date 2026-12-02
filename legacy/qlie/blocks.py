import re
from sage.all import *
lines = open('braid.out').read().split('COL ')[1:]
pairs, cols = [], []
for blk in lines:
    head, rest = blk.split(' : ', 1)
    pairs.append(tuple(eval(head))); cols.append(re.findall(r'"([^"]*)"', rest))
n=len(pairs)
K = PolynomialRing(QQ,'q'); F = K.fraction_field(); qf = F.gen()
def parse(s):
    s = s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':qf}))
M = matrix(F,n,n)
for c,col in enumerate(cols):
    for r,s in enumerate(col):
        if s!='0': M[r,c]=parse(s)
w = {1:(1,0,0,0), 2:(0,0,0,1), 3:(1,1,0,0), 4:(0,0,1,1), 5:(1,1,1,0), 6:(0,1,1,1)}
def tot(p): 
    a,b=w[p[0]],w[p[1]]; return tuple(x+y for x,y in zip(a,b))
groups={}
for i,p in enumerate(pairs): groups.setdefault(tot(p),[]).append(i)
print("blocks by total weight:")
for g,idxs in sorted(groups.items()):
    print("\n== total weight", g, " basis:", [pairs[i] for i in idxs])
    sub = M.matrix_from_rows_and_columns(idxs, idxs)
    print(sub)
    print("  char poly:", sub.charpoly().factor())
