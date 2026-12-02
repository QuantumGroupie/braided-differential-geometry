from sage.all import *
import itertools, random
# so_10, split realization; simple roots in e-coordinates
n=5
simples=[vector(QQ,[1,-1,0,0,0]), vector(QQ,[0,1,-1,0,0]), vector(QQ,[0,0,1,-1,0]),
         vector(QQ,[0,0,0,1,-1]), vector(QQ,[0,0,0,1,1])]
A=matrix(QQ,5,5,lambda i,j: simples[j][i])
Ainv=A.inverse()
def rootvec(r):
    M=matrix(QQ,10,10)
    if r[0]==1 and r[1]==0: pass
    return M
def tosimple(r):
    c=Ainv*vector(QQ,r)
    assert all(x in ZZ for x in c), (r,c)
    return [int(x) for x in c]
def E(i,j):
    M=matrix(QQ,10,10); M[i-1,j-1]=1; return M
def rootmatrix(coords):
    # coords in e-basis: e_i - e_j or e_i + e_j
    nz=[(k,v) for k,v in enumerate(coords) if v!=0]
    (i,si),(j,sj)=nz
    assert i<j and si==1 and sj in (1,-1), (coords,)
    if sj==-1:
        return E(i+1,j+1)-E(j+6,i+6)     # e_i - e_j
    else:
        return E(i+1,j+6)-E(j+1,i+6)     # e_i + e_j
roots=[]
for i in range(5):
    for j in range(i+1,5):
        r=[0]*5; r[i]=1; r[j]=-1; roots.append(('e%d-e%d'%(i+1,j+1), r))
        r=[0]*5; r[i]=1; r[j]=1;  roots.append(('e%d+e%d'%(i+1,j+1), r))
D=[3]
sel=[]
for name,r in roots:
    c=tosimple(r); deg=c[D[0]-1]
    if deg>0: sel.append((name,r,c,deg))
print("dim n^-_D =", len(sel), "for D =", D)
for s in sel: print("   ", s[0], "simple coords", s[2], "degree", s[3])
basis=[rootmatrix(r) for _,r,_,_ in sel]
# closure check
B=matrix(QQ,100,len(basis),lambda i,j: basis[j].list()[i])
closed=True
for i in range(len(basis)):
    for j in range(len(basis)):
        M=basis[i]*basis[j]-basis[j]*basis[i]
        if M.is_zero(): continue
        try: B.solve_right(vector(QQ,M.list()))
        except Exception:
            closed=False; print("NOT CLOSED:", i, j); break
    if not closed: break
print("closed under bracket:", closed)
# structure constants
d=len(basis); c={}
for i in range(d):
    for j in range(d):
        M=basis[i]*basis[j]-basis[j]*basis[i]
        if M.is_zero(): continue
        sol=B.solve_right(vector(QQ,M.list())); c[(i,j)]=[sol[k] for k in range(d)]
Ev=ExteriorAlgebra(QQ,d); f=Ev.gens()
p=(d-1)//2
random.seed(7)
th=[QQ(random.randint(-4,4)) for _ in range(d)]
theta=sum(th[i]*f[i] for i in range(d))
dth=Ev.zero()
for (i,j),vec in c.items():
    val=sum(th[k]*vec[k] for k in range(d))
    if val!=0: dth=dth-val*(f[i]*f[j])
tot=theta
for _ in range(p): tot=tot*dth
print("generic theta:", th)
print("theta^(dtheta)^%d != 0 :"%p, tot!=0, " value:", tot)
# highest-root dual
hi=[k for k,s in enumerate(sel) if s[3]==max(x[3] for x in sel)]
print("elements of maximal D-degree:", [(sel[k][0], sel[k][3]) for k in hi])
for k in hi:
    th2=[QQ(1) if i==k else QQ(0) for i in range(d)]
    theta2=sum(th2[i]*f[i] for i in range(d)); dt2=Ev.zero()
    for (i,j),vec in c.items():
        val=sum(th2[t]*vec[t] for t in range(d))
        if val!=0: dt2=dt2-val*(f[i]*f[j])
    t2=theta2
    for _ in range(p): t2=t2*dt2
    print(f"  theta = dual of {sel[k][0]}: contact = {t2!=0}   value {t2}")
