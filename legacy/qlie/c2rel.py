import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
raw=open('products_c2.out').read(); cols=re.split(r'COL \d+ : ', raw)[1:]
n=len(cols); A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), n)
for c,blk in enumerate(cols):
    for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
print("C2 D={2}: dim B1(x)B1 =", n, " dim B_2 =", A.rank(), " relations =", n-A.rank())
