cases:=[["C",2,[2],"c2d2"],["C",2,[1],"c2d1"],["A",3,[2],"a3d2"],["D",4,[2],"d4d2"]];
for c in cases do
  type:=c[1];; rank:=c[2];; deletion:=c[3];; LogToFileOn:=false;;
  Read("qlieinduction.g");
  k:=List([1..rank],i->G0[2*i-1]);;
  Print("W ",c[4]," ");
  for b in BGens do
    Print("[");
    for j in [1..rank] do
      x:=Laction(k[j],b);
      e:=fail;
      for t in [-6..6] do
        if x = _q^t*b then e:=-t; fi;
      od;
      Print(e,",");
    od;
    Print("]");
  od;
  Print("\n");
od;
