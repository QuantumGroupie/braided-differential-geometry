from sage.all import *
K = PolynomialRing(QQ,'q'); F = K.fraction_field(); q = F.gen()
N = matrix(F, [
[0,0,0,0,0,q],
[0,0,0,0,q,0],
[0,0,0,q,0,1-q**2],
[0,0,q,0,1-q**2,0],
[0,q,0,1-q**2,0,q**3-q],
[q,0,1-q**2,0,q**3-q,0]])
names = ["b1xb6","b2xb5","b3xb4","b4xb3","b5xb2","b6xb1"]
print("char poly:", N.charpoly().factor())
for ev, mult in N.charpoly().roots():
    print("\neigenvalue", ev, "mult", mult)
    for v in (N-ev).right_kernel_matrix().rows():
        nz = {names[i]: v[i] for i in range(6) if v[i] != 0}
        print("   ", nz)
