import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('products_a3.out').read(); cols=re.split(r'COL \d+ : ', raw)[1:]
n=len(cols); A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), n)
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
print("A3 D={2}: dim V(x)V =", n, " rank =", A.rank(), " relations =", n-A.rank())
raw2=open('braid_a3.out').read().split('COL ')[1:]
M=matrix(F,n,n)
for c,blk in enumerate(raw2):
    head, rest=blk.split(' : ',1)
    for r,s in enumerate(re.findall(r'"([^"]*)"', rest)):
        if s!='0': M[r,c]=parse(s)
print("char poly:", M.charpoly().factor())
KerMu=A.right_kernel(); KerOne=(identity_matrix(F,n)+M).right_kernel()
print("dim ker(mu) =", KerMu.dimension(), " dim ker(1+Psi) =", KerOne.dimension(), " equal?", KerMu==KerOne)
