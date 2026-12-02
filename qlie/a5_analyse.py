import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
def load(fn,n):
    txt=re.sub(r'\\\n','',open(fn).read())
    raw=txt.split('COL ')[1:]; M=matrix(F,n,n); pairs=[]
    for c,blk in enumerate(raw):
        head,rest=blk.split(' : ',1); pairs.append(tuple(eval(head)))
        for r,s in enumerate(re.findall(r'"([^"]*)"',rest)):
            if s!='0': M[r,c]=parse(s)
    return M,pairs
M,pairs=load('braid_a5.out',64)
print("|B1(x)B1| = 64; char poly of Psi:")
print(M.charpoly().factor())
txt=re.sub(r'\\\n','',open('products_a5.out').read())
cols=re.split(r'COL \d+ : ', txt)[1:]
A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
print("dim B_2 =",A.rank(),"  quadratic relations =",64-A.rank())
KerMu=A.right_kernel(); KerOne=(identity_matrix(F,64)+M).right_kernel()
print("ker(mu) = ker(1+Psi)?", KerMu==KerOne, " dims", KerMu.dimension(), KerOne.dimension())
