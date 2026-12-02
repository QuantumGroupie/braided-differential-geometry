type:="A";; rank:=5;; deletion:=[1,5];; LogToFileOn:=false;;
Read("qlieinduction.g");
k:=List([1..rank],i->G0[2*i-1]);;
for i in [1..Length(BGens)] do
  Print("W",i," [");
  for j in [1..rank] do
    x:=Laction(k[j],BGens[i]); e:=fail;
    for s in [-8..8] do if x = _q^s*BGens[i] then e:=-s; fi; od;
    Print(e,",");
  od;
  Print("]\n");
od;
Print("PRIM ", IsPrimitiveOnList(Dbar,BGens,false), " SIGN ", IsSignChangeOnList(Sbar,BGens,false), "\n");
