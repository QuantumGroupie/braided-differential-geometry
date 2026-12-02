type:="A";; rank:=5;; deletion:=[1,5];; LogToFileOn:=false;;
Read("qlieinduction.g");
k:=List([1..rank],i->G0[2*i-1]);;
Print("W ");
for b in BGens do
  Print("[");
  for j in [1..rank] do
    x:=Laction(k[j],b); e:=fail;
    for s in [-8..8] do if x = _q^s*b then e:=-s; fi; od;
    Print(e,",");
  od;
  Print("]");
od;
Print("\n");
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
for j in [2,3,4] do
  Print("--- E",j," ---\n");
  for i in [1..8] do Print("  E",j," b",i," = ", Laction(e[j],BGens[i]), "\n"); od;
  Print("--- F",j," ---\n");
  for i in [1..8] do Print("  F",j," b",i," = ", Laction(f[j],BGens[i]), "\n"); od;
od;
