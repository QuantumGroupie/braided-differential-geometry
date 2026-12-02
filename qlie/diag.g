type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
k:=List([1..4],i->G0[2*i-1]);;
Print("convex order roots: ",PositiveRootsInConvexOrder(RootSystem("A",4)),"\n");
for x in [Gminus[9], Gminus[6]*Gminus[10]] do
  Print("element ", x, " weights: ");
  for j in [1..4] do
    e:=fail; for s in [-4..4] do if Laction(k[j],x)=_q^s*x then e:=s; fi; od; Print(e," ");
  od;
  Print("\n");
od;
Print("F6*F10 - q F10*F6 = ", Gminus[6]*Gminus[10]-_q*Gminus[10]*Gminus[6], "\n");
Print("F9 = ", Gminus[9], "\n");
Print("ratio test: F6F10 - q F10F6 - c*F9 for c=q^-1: ", Gminus[6]*Gminus[10]-_q*Gminus[10]*Gminus[6]-_q^(-1)*Gminus[9], "\n");
