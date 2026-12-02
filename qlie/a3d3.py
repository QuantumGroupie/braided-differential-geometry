import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
def load(fn,n):
    txt=re.sub(r'\\\n','',open(fn).read()); raw=txt.split('COL ')[1:]
    M=matrix(F,n,n)
    for c,blk in enumerate(raw):
        head,rest=blk.split(' : ',1)
        for r,s in enumerate(re.findall(r'"([^"]*)"',rest)):
            if s!='0': M[r,c]=parse(s)
    return M
M=load('braid_a3d3.out',9)
print("A3 D={3}: char poly of Psi:", M.charpoly().factor())
txt=re.sub(r'\\\n','',open('products_a3d3.out').read())
cols=re.split(r'COL \d+ : ', txt)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
print("dim B_2 =", A.rank(), " relations =", 9-A.rank())
print("ker(mu)=ker(1+Psi)?", A.right_kernel()==(identity_matrix(F,9)+M).right_kernel())
