from sage.all import *
import random
def contact_test(basis, name, seed=1):
    n=len(basis)
    A=matrix(QQ, len(basis[0].list()), n, lambda r,col: basis[col].list()[r])
    c={}
    for i in range(n):
        for j in range(n):
            M=basis[i]*basis[j]-basis[j]*basis[i]
            if M.is_zero(): continue
            try:
                sol=A.solve_right(vector(QQ,M.list()))
            except Exception:
                print("   FAILING PAIR",i,j,"bracket =",M); raise
            c[(i,j)]=[sol[k] for k in range(n)]
    E=ExteriorAlgebra(QQ,n); f=E.gens()
    th=[QQ(seed[i]) for i in range(n)] if isinstance(seed,list) else None
    if th is None:
        random.seed(seed); th=[QQ(random.randint(-5,5)) for _ in range(n)]
    theta=sum(th[i]*f[i] for i in range(n))
    dth=E.zero()
    for (i,j),vec in c.items():
        val=sum(th[k]*vec[k] for k in range(n))
        if val!=0: dth = dth - val*(f[i]*f[j])
    p=(n-1)//2
    tot=theta
    for _ in range(p): tot=tot*dth
    ok = (tot != 0)
    print(f"{name}: n={n}   theta={th}   theta^(dtheta)^{p} = {tot}   contact: {ok}")
    return ok
n=5
def E(i,j):
    M=matrix(QQ,n,n); M[i-1,j-1]=1; return M
basis=[E(1,2),E(1,3),E(1,4),E(1,5),E(2,5),E(3,5),E(4,5)]
contact_test(basis,"A4 D={1,4}, n^-_D")
contact_test(basis,"A4, theta = dual of highest root", seed=[0,0,0,1,0,0,0])
contact_test(basis,"A4, theta = dual basis elt 1", seed=[1,0,0,0,0,0,0])
def M6(entries):
    M=matrix(QQ,6,6)
    for (i,j),v in entries.items(): M[i-1,j-1]=v
    return M
basis2=[M6({(1,2):1}), M6({(1,3):1}), M6({(1,5):1,(2,4):1}),
        M6({(1,6):1,(3,4):1}), M6({(1,4):1})]
contact_test(basis2,"C3 D={1}, n^-_D")
contact_test(basis2,"C3, theta = dual of highest root", seed=[0,0,0,0,1])
