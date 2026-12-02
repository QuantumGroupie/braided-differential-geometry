from sage.all import *
import random
def setup(n,D):
    simples=[vector(QQ,[1 if k==i else -1 if k==i+1 else 0 for k in range(n)]) for i in range(n-1)]
    simples.append(vector(QQ,[0]*(n-2)+[1,1]))
    A=matrix(QQ,n,n,lambda i,j: simples[j][i]); Ainv=A.inverse()
    def E(i,j):
        M=matrix(QQ,2*n,2*n); M[i-1,j-1]=1; return M
    def rmat(c):
        nz=[(k,v) for k,v in enumerate(c) if v!=0]
        (i,si),(j,sj)=nz
        return E(i+1,j+1)-E(j+1+n,i+1+n) if sj==-1 else E(i+1,j+1+n)-E(j+1,i+1+n)
    sel=[]
    for i in range(n):
        for j in range(i+1,n):
            for s in (-1,1):
                r=[0]*n; r[i]=1; r[j]=s
                c=[int(x) for x in Ainv*vector(QQ,r)]
                if sum(c[d-1] for d in D)>0: sel.append(rmat(r))
    return sel
def analyse(sel):
    d=len(sel); N=sel[0].nrows()
    B=matrix(QQ,N*N,d,lambda i,j: sel[j].list()[i])
    st={}; Z=[]
    for i in range(d):
        central=True
        for j in range(d):
            M=sel[i]*sel[j]-sel[j]*sel[i]
            if not M.is_zero():
                central=False
                st[(i,j)]=[B.solve_right(vector(QQ,M.list()))[k] for k in range(d)]
        if central: Z.append(i)
    return d,st,Z
def is_contact(d,st,tries=3):
    Ev=ExteriorAlgebra(QQ,d); f=Ev.gens(); p=(d-1)//2; out=[]
    for t in range(tries):
        random.seed(100+t)
        th=[QQ(random.randint(-6,6)) for _ in range(d)]
        theta=sum(th[i]*f[i] for i in range(d)); dth=Ev.zero()
        for (i,j),vec in st.items():
            val=sum(th[k]*vec[k] for k in range(d))
            if val!=0: dth=dth-val*(f[i]*f[j])
        tot=theta
        for _ in range(p): tot=tot*dth
        out.append(tot!=0)
    return out
for n in [4,5,6,7]:
    sel=setup(n,[2]); d,st,Z=analyse(sel)
    print(f"D{n}, D={{2}} (black node): dim n^-_D = {d}, dim centre = {len(Z)}, contact = {is_contact(d,st)}")
