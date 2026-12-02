import re
from sage.all import *
K = PolynomialRing(QQ,'q'); F = K.fraction_field(); q = F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
# --- product matrix ---
raw=open('products.out').read()
cols=re.split(r'COL \d+ : ', raw)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    strs=re.findall(r'"([^"]*)"', blk)
    for r,s in enumerate(strs): A[r,c]=parse(s)
print("product space: rows(monomials)=", A.nrows(), " cols(products)=", A.ncols())
r = A.rank(); print("rank of {b_i b_j} =", r, " => dim B_2 =", r, ", quadratic relation space dim =", 36-r)
KerProd = A.right_kernel()
print("dim ker(mu) =", KerProd.dimension())
# --- braiding matrix ---
raw2=open('braid.out').read().split('COL ')[1:]
pairs=[]; ccols=[]
for blk in raw2:
    head, rest = blk.split(' : ',1)
    pairs.append(tuple(eval(head))); ccols.append(re.findall(r'"([^"]*)"', rest))
M=matrix(F,36,36)
for c,col in enumerate(ccols):
    for r2,s in enumerate(col):
        if s!='0': M[r2,c]=parse(s)
KerPsi=(M-1).right_kernel()
print("dim ker(Psi - 1) =", KerPsi.dimension())
print("ker(mu) subset of ker(Psi-1)?", KerProd.is_subspace(KerPsi))
print("ker(Psi-1) subset of ker(mu)?", KerPsi.is_subspace(KerProd))
print("equal?", KerProd == KerPsi)
