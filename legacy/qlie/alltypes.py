from sage.all import *
import random
def contact_test(basis, tries=3):
    d=len(basis); N=basis[0].nrows()
    B=matrix(QQ,N*N,d,lambda i,j: basis[j].list()[i])
    st={}
    for i in range(d):
        for j in range(d):
            M=basis[i]*basis[j]-basis[j]*basis[i]
            if not M.is_zero():
                st[(i,j)]=[B.solve_right(vector(QQ,M.list()))[k] for k in range(d)]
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
def build(ty,n,D):
    def E(N,i,j):
        M=matrix(QQ,N,N); M[i-1,j-1]=1; return M
    if ty=="A":
        N=n+1
        simples=[vector(QQ,[1 if k==i else -1 if k==i+1 else 0 for k in range(N)]) for i in range(n)]
        def rmat(r):
            nz=[(k,v) for k,v in enumerate(r) if v!=0]; (i,_),(j,_)=nz
            return E(N,i+1,j+1)
        rng=[(i,j) for i in range(N) for j in range(i+1,N)]
        roots=[[1 if k==i else -1 if k==j else 0 for k in range(N)] for i,j in rng]
        # simple-root coordinates of e_i - e_j : 1 on [i, j-1]
        def simple_coords(r, idx=None):
            i,j=[k for k,v in enumerate(r) if v!=0]
            c=[0]*n
            for k in range(i,j): c[k]=1
            return c
        sel=[rmat(r) for r in roots if sum(simple_coords(r)[d-1] for d in D)>0]
        return sel
    elif ty=="C":
        N=2*n
        simples=[vector(QQ,[1 if k==i else -1 if k==i+1 else 0 for k in range(n)]) for i in range(n-1)]
        simples.append(vector(QQ,[0]*(n-1)+[2]))
        A=matrix(QQ,n,n,lambda i,j: simples[j][i]); Ainv=A.inverse()
        def rmat(r):
            nz=[(k,v) for k,v in enumerate(r) if v!=0]
            if len(nz)==1:
                (i,v),=nz; return E(N,i+1,i+1+n)
            (i,si),(j,sj)=nz
            return E(N,i+1,j+1)-E(N,j+1+n,i+1+n) if sj==-1 else E(N,i+1,j+1+n)+E(N,j+1,i+1+n)
        roots=[]
        for i in range(n):
            r=[0]*n; r[i]=2; roots.append(r)
            for j in range(i+1,n):
                for s in (-1,1):
                    r=[0]*n; r[i]=1; r[j]=s; roots.append(r)
    elif ty=="B":
        N=2*n+1
        simples=[vector(QQ,[1 if k==i else -1 if k==i+1 else 0 for k in range(n)]) for i in range(n-1)]
        simples.append(vector(QQ,[0]*(n-1)+[1]))
        A=matrix(QQ,n,n,lambda i,j: simples[j][i]); Ainv=A.inverse()
        def rmat(r):
            nz=[(k,v) for k,v in enumerate(r) if v!=0]
            if len(nz)==1:
                (i,v),=nz
                return E(N,i+1,2*n+1)-E(N,2*n+1,i+1+n)
            (i,si),(j,sj)=nz
            return E(N,i+1,j+1)-E(N,j+1+n,i+1+n) if sj==-1 else E(N,i+1,j+1+n)-E(N,j+1,i+1+n)
        roots=[]
        for i in range(n):
            for s in (-1,1):
                r=[0]*n; r[i]=1 if s==1 else 1
            r=[0]*n; r[i]=1; roots.append(r)
            for j in range(i+1,n):
                for s in (-1,1):
                    r=[0]*n; r[i]=1; r[j]=s; roots.append(r)
    def simple_coords(r):
        return [int(x) for x in Ainv*vector(QQ,r)]
    sel=[rmat(r) for r in roots if sum(simple_coords(r)[d-1] for d in D)>0]
    return sel
tests=[("A",3,[1,3]),("A",4,[1,4]),("A",5,[1,5]),
       ("C",3,[1]),("C",4,[1]),("C",5,[1]),
       ("B",3,[2]),("B",4,[2]),("B",5,[2])]
for ty,n,D in tests:
    sel=build(ty,n,D); d=len(sel)
    if d%2==0:
        print(f"{ty}{n} D={D}: dim {d} (even -> no contact possible)"); continue
    print(f"{ty}{n} D={D}: dim {d}, contact = {contact_test(sel)}")
