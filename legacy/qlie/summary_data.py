import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
def load(fn,n):
    raw=open(fn).read().split('COL ')[1:]; M=matrix(F,n,n)
    for c,blk in enumerate(raw):
        head,rest=blk.split(' : ',1)
        for r,s in enumerate(re.findall(r'"([^"]*)"',rest)):
            if s!='0': M[r,c]=parse(s)
    return M
def prods(fn,n):
    raw=open(fn).read(); cols=re.split(r'COL \d+ : ', raw)[1:]
    A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
    for c,blk in enumerate(cols):
        for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
    return A
for tag,n in [("c2d2",9),("c2d1",4),("d4d2",64),("c3",16)]:
    bf = 'braid_%s.out'%tag if tag!="c3" else 'braid_c3.out'
    pf = 'products_%s.out'%tag if tag!="c3" else 'products_c3.out'
    M=load(bf,n); A=prods(pf,n)
    cp=M.charpoly(); fac=cp.factor()
    KerMu=A.right_kernel(); KerOne=(identity_matrix(F,n)+M).right_kernel()
    print(f"{tag}: dim={n}, dim B_2={A.rank()}, relations={n-A.rank()}")
    print(f"    char poly: {fac}")
    print(f"    ker(mu)=ker(1+Psi)? {KerMu==KerOne}")
