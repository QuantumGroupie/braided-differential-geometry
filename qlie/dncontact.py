from sage.all import *
import random
def build(n,D,seed=1,tries=1):
    simples=[vector(QQ,[1 if k==i else -1 if k==i+1 else 0 for k in range(n)]) for i in range(n-1)]
    simples.append(vector(QQ,[0]*(n-2)+[1,1]))
    A=matrix(QQ,n,n,lambda i,j: simples[j][i]); Ainv=A.inverse()
    def E(i,j):
        M=matrix(QQ,2*n,2*n); M[i-1,j-1]=1; return M
    def rootmatrix(coords):
        nz=[(k,v) for k,v in enumerate(coords) if v!=0]
        (i,si),(j,sj)=nz
        assert i<j and si==1
        return E(i+1,j+1)-E(j+1+n,i+1+n) if sj==-1 else E(i+1,j+1+n)-E(j+1,i+1+n)
    sel=[]
    for i in range(n):
        for j in range(i+1,n):
            for sign in (-1,1):
                r=[0]*n; r[i]=1; r[j]=sign
                c=Ainv*vector(QQ,r); assert all(x in ZZ for x in c)
                c=[int(x) for x in c]
                if sum(c[d-1] for d in D)>0: sel.append((r,c,rootmatrix(r)))
    d=len(sel)
    B=matrix(QQ,(2*n)**2,d,lambda i,j: sel[j][2].list()[i])
    st={}
    for i in range(d):
        for j in range(d):
            M=sel[i][2]*sel[j][2]-sel[j][2]*sel[i][2]
            if not M.is_zero():
                sol=B.solve_right(vector(QQ,M.list())); st[(i,j)]=[sol[k] for k in range(d)]
    Ev=ExteriorAlgebra(QQ,d); f=Ev.gens(); p=(d-1)//2
    res=[]
    for t in range(tries):
        random.seed(seed+t)
        th=[QQ(random.randint(-6,6)) for _ in range(d)]
        theta=sum(th[i]*f[i] for i in range(d)); dth=Ev.zero()
        for (i,j),vec in st.items():
            val=sum(th[k]*vec[k] for k in range(d))
            if val!=0: dth=dth-val*(f[i]*f[j])
        tot=theta
        for _ in range(p): tot=tot*dth
        res.append(tot!=0)
    return d,res,sel,st,f,p
for (n,D) in [(4,[2]),(5,[3])]:
    d,res,sel,st,f,p=build(n,D,tries=5)
    print(f"D{n}, D={D}: dim n^-_D = {d}, contact over 5 random forms: {res}")
