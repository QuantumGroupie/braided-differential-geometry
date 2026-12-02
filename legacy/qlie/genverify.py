import re
from sage.all import *
K=PolynomialRing(QQ,'q'); F=K.fraction_field(); q=F.gen()
def parse(s):
    s=s.replace('^','**').replace(' ','')
    return F(0) if s=='' else F(eval(s,{'q':q}))
def gapstr(c):
    c=F(c)
    num=c.numerator(); den=c.denominator()
    def g(p):
        p=K(p); s=str(p).replace('q','_q'); return s
    ns, ds = g(num), g(den)
    return ns if ds=='1' else '('+ns+')/('+ds+')'
cases=[
 ("C2 D={2}", "C",2,"[2]", "products_c2d2.out", 3, [(-2,4),(0,2),(2,0)]),
 ("C2 D={1}", "C",2,"[1]", "products_c2d1.out", 2, [(2,-2),(0,2)]),
 ("A3 D={2}", "A",3,"[2]", "products_a3.out", 4, [(-1,2,-1),(1,1,-1),(-1,1,1),(1,0,1)]),
 ("D4 D={2}", "D",4,"[2]", "products_d4d2.out", 8, [(-1,2,-1,-1),(1,1,-1,-1),(-1,1,1,-1),(-1,1,-1,1),(1,0,1,-1),(1,0,-1,1),(-1,0,1,1),(1,-1,1,1)]),
]
out=[]
for name,ty,rk,dl,fn,n,wts in cases:
    raw=open(fn).read(); cols=re.split(r'COL \d+ : ', raw)[1:]
    A=matrix(F, len(re.findall(r'"([^"]*)"', cols[0])), len(cols))
    for c,blk in enumerate(cols):
        for r,s in enumerate(re.findall(r'"([^"]*)"', blk)): A[r,c]=parse(s)
    pairs=[(i,j) for i in range(1,n+1) for j in range(1,n+1)]
    g={}
    for c,p in enumerate(pairs):
        g.setdefault(tuple(a+b for a,b in zip(wts[p[0]-1],wts[p[1]-1])),[]).append(c)
    rels=[]
    for key,idx in sorted(g.items()):
        sub=A.matrix_from_columns(idx)
        for v in sub.right_kernel().basis():
            rels.append([(pairs[idx[i]], v[i]) for i in range(len(idx)) if v[i]!=0])
    out.append((name,ty,rk,dl,rels))
    print(f"{name}: {len(rels)} relations")
# emit GAP
lines=["checks := 0;; failures := [];;"]
for name,ty,rk,dl,rels in out:
    lines.append(f'type:="{ty}";; rank:={rk};; deletion:={dl};; LogToFileOn:=false;; Read("qlieinduction.g");')
    lines.append('b:=BGens;;')
    for k,rel in enumerate(rels,1):
        terms=[]
        for (i,j),c in rel:
            cs=gapstr(c)
            terms.append(f"({cs})*b[{i}]*b[{j}]")
        expr="+".join(terms)
        lines.append(f'z:={expr};; checks:=checks+1;; if z<>0 then Add(failures,["{name} rel {k}",z]); fi;')
lines.append('Print("TOTAL CHECKS: ",checks,"\\n");')
lines.append('if Length(failures)=0 then Print("ALL RELATIONS VANISH\\n"); else Print("FAILURES: ",failures,"\\n"); fi;')
open('verify_all.g','w').write("\n".join(lines)+"\n")
print("generated verify_all.g with", sum(len(r[4]) for r in out), "checks")
