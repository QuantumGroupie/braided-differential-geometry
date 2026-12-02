type:="C";; rank:=3;; deletion:=[1];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
kiv:=List([1..rank],i->G0[2*i]);;
b:=BGens;;
Print("BGens = ", b, "\n");
Print("primitive: ", IsPrimitiveOnList(Dbar,BGens,true), "\n");
Print("sign change: ", IsSignChangeOnList(Sbar,BGens,true), "\n");
for j in [2,3] do
  Print("--- E",j," ---\n");
  for i in [1..4] do Print("  E",j," b",i," = ", Laction(e[j],b[i]), "\n"); od;
  Print("--- F",j," ---\n");
  for i in [1..4] do Print("  F",j," b",i," = ", Laction(f[j],b[i]), "\n"); od;
  Print("--- K",j," ---\n");
  for i in [1..4] do Print("  K",j," b",i," = ", Laction(k[j],b[i]), "\n"); od;
od;
