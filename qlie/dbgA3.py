from sage.all import *
exec(open('certs.py').read().split('cases=')[0])
sel,coords=build("A",3,[1,3])
print("coords:", coords)
d=len(sel); N=sel[0].nrows()
B=matrix(QQ,N*N,d,lambda i,j: sel[j].list()[i])
print("rank of basis:", B.rank())
for i in range(d):
    for j in range(d):
        M=sel[i]*sel[j]-sel[j]*sel[i]
        if not M.is_zero():
            try: B.solve_right(vector(QQ,M.list()))
            except Exception:
                print("FAIL", i, j, "coords", coords[i], coords[j]); print(M); raise SystemExit
print("all brackets in span")
