import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
def loadmat(fn,n):
    raw=open(fn).read().split('COL ')[1:]; M=matrix(F,n,n)
    for c,blk in enumerate(raw):
        head,rest=blk.split(' : ',1)
        for r,s in enumerate(re.findall(r'"([^"]*)"',rest)):
            if s!='0': M[r,c]=parse(s)
    return M
M=loadmat('braid_c3.out',16)
print("C3 D={1}: char poly of Psi:", M.charpoly().factor())
raw=open('products_c3.out').read(); cols=re.split(r'COL \d+ : ', raw)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
print("dim B_1(x)B_1 =", A.ncols(), " dim B_2 =", A.rank(), " quadratic relations =", A.ncols()-A.rank())
KerMu=A.right_kernel(); KerOne=(identity_matrix(F,16)+M).right_kernel()
print("ker(mu) = ker(1+Psi)?", KerMu==KerOne, " dims:", KerMu.dimension(), KerOne.dimension())
