type:="C";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
k:=List([1..rank],i->G0[2*i-1]);;
b:=BGens;;
for i in [1..3] do for j in [1..3] do
  p:=b[i]*b[j];
  exps:=[];
  for t in [1..rank] do
    x:=Laction(k[t],p); e:=fail;
    for s in [-8..8] do if x = _q^s*p then e:=s; fi; od;
    Add(exps,e);
  od;
  Print(i,j,": ",exps,"   b_i exps: ",List([1..rank],t->First([-8..8], s-> Laction(k[t],b[i])=_q^s*b[i])),
        "  b_j: ",List([1..rank],t->First([-8..8], s-> Laction(k[t],b[j])=_q^s*b[j])),"\n");
od; od;
