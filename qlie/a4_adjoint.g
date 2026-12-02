type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
kiv:=List([1..rank],i->G0[2*i]);;
b:=BGens;;
acts:=[["E2",e[2]],["F2",f[2]],["K2",k[2]],["K2inv",kiv[2]],["E3",e[3]],["F3",f[3]],["K3",k[3]],["K3inv",kiv[3]]];
for a in acts do
  Print("--- ",a[1]," ---\n");
  for i in [1..6] do
    Print("  ",a[1]," . b",i," = ", Laction(a[2],b[i]), "\n");
  od;
od;
