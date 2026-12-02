import re
from sage.all import *
K = PolynomialRing(QQ,'q'); F = K.fraction_field(); q = F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('products.out').read(); cols=re.split(r'COL \d+ : ', raw)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
raw2=open('braid.out').read().split('COL ')[1:]
M=matrix(F,36,36); pairs=[]
for c,blk in enumerate(raw2):
    head, rest = blk.split(' : ',1); pairs.append(tuple(eval(head)))
    for r,s in enumerate(re.findall(r'"([^"]*)"', rest)):
        if s!='0': M[r,c]=parse(s)
KerMu = A.right_kernel(); print("dim relations (ker mu) =", KerMu.dimension())
print("eigenvalue multiplicities:", M.charpoly().factor())
ImOnePlus = (identity_matrix(F,36)+M).column_space(); print("dim im(1+Psi) =", ImOnePlus.dimension())
print("ker(mu) == im(1+Psi)?", KerMu == ImOnePlus)
print("ker(mu) subset im(1+Psi)?", KerMu.is_subspace(ImOnePlus))
print("im(1+Psi) subset ker(mu)?", ImOnePlus.is_subspace(KerMu))
KerOnePlus = (identity_matrix(F,36)+M).right_kernel()
print("\ndim ker(1+Psi) =", KerOnePlus.dimension())
print("ker(mu) == ker(1+Psi)?", KerMu == KerOnePlus)
print("ker(mu) subset ker(1+Psi)?", KerMu.is_subspace(KerOnePlus))
print("ker(1+Psi) subset ker(mu)?", KerOnePlus.is_subspace(KerMu))
