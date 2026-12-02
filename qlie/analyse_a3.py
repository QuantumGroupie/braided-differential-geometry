import re
from sage.all import *
lines = open('braid_a3.out').read().split('COL ')[1:]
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
print("n =", n, " pairs =", pairs)
print("char poly factored:", M.charpoly().factor())
