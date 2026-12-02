from sage.all import *
exec(open('certs.py').read().split('cases=')[0])
sel,coords=build("A",3,[1,3])
print("dims:", len(sel))
for M,c in zip(sel,coords): print(c); print(M)
