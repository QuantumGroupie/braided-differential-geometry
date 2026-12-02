from sage.all import *
exec(open('alltypes.py').read().split('tests=')[0])
sel=build("A",3,[1,3])
print("dim:", len(sel))
for M in sel: print(M)
for i in range(len(sel)):
    for j in range(len(sel)):
        M=sel[i]*sel[j]-sel[j]*sel[i]
        if M.is_zero(): continue
        # find decomposition
        N=sel[0].nrows()
        B=matrix(QQ,N*N,len(sel),lambda a,b: sel[b].list()[a])
        try: B.solve_right(vector(QQ,M.list()))
        except Exception:
            print("FAIL at",i,j,"commutator:"); print(M)
