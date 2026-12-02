from sage.all import *
def E(N,i,j):
    M=matrix(QQ,N,N); M[i-1,j-1]=1; return M
def build(ty,n,D):
    N={"A":n+1,"B":2*n+1,"C":2*n,"D":2*n}[ty]
    if ty=="A":
        sel=[]
        for i in range(N):
            for j in range(i+1,N):
                c=[0]*i+[1]*(j-i)+[0]*(n-j)
                if sum(c[d-1] for d in D)>0: sel.append(E(N,i+1,j+1))
        return sel
    simples=[vector(QQ,[1 if k==i else -1 if k==i+1 else 0 for k in range(n)]) for i in range(n-1)]
    if ty=="B": simples.append(vector(QQ,[0]*(n-1)+[1]))
    if ty=="C": simples.append(vector(QQ,[0]*(n-1)+[2]))
    if ty=="D": simples.append(vector(QQ,[0]*(n-2)+[1,1]))
    A=matrix(QQ,n,n,lambda i,j: simples[j][i]); Ainv=A.inverse()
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
    roots=[]
    if ty in ("B","C"):
        for i in range(n):
            r=[0]*n; r[i]= 2 if ty=="C" else 1; roots.append(r)
    for i in range(n):
        for j in range(i+1,n):
            for s in (-1,1):
                r=[0]*n; r[i]=1; r[j]=s; roots.append(r)
    sel=[rmat(r) for r in roots if sum(int(x) for x in Ainv*vector(QQ,r)) and sum([int(x) for x in Ainv*vector(QQ,r)][d-1] for d in D)>0]
    return sel
def centre_dim(sel):
    d=len(sel); N=sel[0].nrows()
    B=matrix(QQ,N*N,d,lambda i,j: sel[j].list()[i])
    M=[]   # rows: for each x_j, the coordinates of [e_i,x_j] as a linear functional on e_i
    rows=[]
    for i in range(d):
        row=[]
        for j in range(d):
            C=sel[i]*sel[j]-sel[j]*sel[i]
            row.append(B.solve_right(vector(QQ,C.list())) if not C.is_zero() else vector(QQ,d*[0]))
        rows.append(row)
    # x = sum a_j e_j central  <=>  for all i: sum_j a_j [e_i,e_j] = 0
    M=matrix(QQ,d*d,d, lambda r,j: rows[r//d][j][r%d])
    return d - M.rank()
for ty,n,D in [("A",3,[1,3]),("A",4,[1,4]),("B",3,[2]),("B",4,[2]),("C",3,[1]),("C",4,[1]),("D",4,[2]),("D",5,[2]),("D",5,[3])]:
    sel=build(ty,n,D)
    print(f"{ty}{n} D={D}: dim {len(sel)}, dim centre {centre_dim(sel)}")
