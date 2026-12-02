from sage.all import *
def E(N,i,j):
    M=matrix(QQ,N,N); M[i-1,j-1]=1; return M
def build(ty,n,D):
    if ty!="A":
        simples=[vector(QQ,[1 if k==i else -1 if k==i+1 else 0 for k in range(n)]) for i in range(n-1)]
        if ty=="B": simples.append(vector(QQ,[0]*(n-1)+[1]))
        if ty=="C": simples.append(vector(QQ,[0]*(n-1)+[2]))
        if ty=="D": simples.append(vector(QQ,[0]*(n-2)+[1,1]))
        A=matrix(QQ,n,n,lambda i,j: simples[j][i]); Ainv=A.inverse()
    N={"A":n+1,"B":2*n+1,"C":2*n,"D":2*n}[ty]
    def rmat(r):
        nz=[(k,v) for k,v in enumerate(r) if v!=0]
        if len(nz)==1:
            (i,v),=nz
            if ty=="B": return E(N,i+1,2*n+1)-E(N,2*n+1,i+1+n)
            return E(N,i+1,i+1+n)
        (i,si),(j,sj)=nz
        if sj==-1: return E(N,i+1,j+1)-E(N,j+1+n,i+1+n)
        if ty=="C": return E(N,i+1,j+1+n)+E(N,j+1,i+1+n)
        return E(N,i+1,j+1+n)-E(N,j+1,i+1+n)
    sel=[]; coords=[]
    if ty=="A":
        for i in range(N):
            for j in range(i+1,N):
                r=[0]*N; r[i]=1; r[j]=-1
                c=[0]*i+[1]*(j-i)+[0]*(n-j)
                if sum(c[d-1] for d in D)>0:
                    sel.append(E(N,i+1,j+1)); coords.append(c)
    else:
        roots=[]
        if ty in ("B","C"):
            for i in range(n):
                if ty=="C":
                    r=[0]*n; r[i]=2
                else:
                    r=[0]*n; r[i]=1
                roots.append(r)
        for i in range(n):
            for j in range(i+1,n):
                for s in (-1,1):
                    r=[0]*n; r[i]=1; r[j]=s; roots.append(r)
        for r in roots:
            c=[int(x) for x in Ainv*vector(QQ,r)]
            if sum(c[d-1] for d in D)>0: sel.append(rmat(r)); coords.append(c)
    return sel,coords
def analyse(sel):
    d=len(sel); N=sel[0].nrows()
    B=matrix(QQ,N*N,d,lambda i,j: sel[j].list()[i])
    st={}
    for i in range(d):
        for j in range(d):
            M=sel[i]*sel[j]-sel[j]*sel[i]
            if not M.is_zero(): st[(i,j)]=[B.solve_right(vector(QQ,M.list()))[k] for k in range(d)]
    return st
def wedge(d,st,th):
    Ev=ExteriorAlgebra(QQ,d); f=Ev.gens(); p=(d-1)//2
    theta=sum(th[i]*f[i] for i in range(d)); dth=Ev.zero()
    for (i,j),vec in st.items():
        val=sum(th[k]*vec[k] for k in range(d))
        if val!=0: dth=dth-val*(f[i]*f[j])
    tot=theta
    for _ in range(p): tot=tot*dth
    return tot
cases=[("A",3,[1,3]),("A",4,[1,4]),("A",5,[1,5]),("B",3,[2]),("B",4,[2]),("B",5,[2]),
       ("C",3,[1]),("C",4,[1]),("C",5,[1]),("D",4,[2]),("D",5,[2]),("D",6,[2]),("D",7,[2])]
for ty,n,D in cases:
    sel,coords=build(ty,n,D); d=len(sel); st=analyse(sel)
    hi=max(range(d), key=lambda i: sum(coords[i]))
    th=[QQ(1) if i==hi else QQ(0) for i in range(d)]
    tot=wedge(d,st,th)
    deg=sum(coords[hi][k-1] for k in D)
    print(f"${ty}_{{{n}}}$, $D={set(D)}$: dim {d}, high root {coords[hi]}, D-deg {deg}, contact {tot!=0}, value {tot}")
