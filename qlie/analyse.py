import re
from sage.all import *

lines = open('braid.out').read().split('COL ')[1:]
pairs, cols = [], []
for blk in lines:
    head, rest = blk.split(' : ', 1)
    pairs.append(tuple(eval(head)))
    cols.append(re.findall(r'"([^"]*)"', rest))
n = len(pairs)

K = PolynomialRing(QQ, 'q'); qq = K.gen(); F = K.fraction_field(); qf = F.gen()
def parse(s):
    s = s.replace('^', '**').replace(' ', '')
    return F(0) if s == '' else F(eval(s, {'q': qf}))

M = matrix(F, n, n)
for c, col in enumerate(cols):
    for r, s in enumerate(col):
        if s != '0':
            M[r, c] = parse(s)
print("basis order:", pairs)
print("nonzero entries:", sum(1 for x in M.list() if x != 0))
cp = M.charpoly()
print("\nchar poly factored:", cp.factor())
print("\neigenvalues:")
for ev, mult in cp.roots():
    print("  lambda =", ev, " alg mult =", mult, " geom mult =", (M-ev).nullity())
