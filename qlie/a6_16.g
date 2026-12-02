type:="A";; rank:=6;; deletion:=[1,6];; LogToFileOn:=false;;
t0:=Runtime();;
Read("qlieinduction.g");
Print("ELAPSED_MS ",Runtime()-t0,"\n");
Print("|B_1| = ",Length(BGens),"\n");
for i in [1..Length(BGens)] do Print("b",i," = ",BGens[i],"\n"); od;
k:=List([1..rank],i->G0[2*i-1]);;
for i in [1..Length(BGens)] do
  Print("W",i," [");
  for j in [1..rank] do
    x:=Laction(k[j],BGens[i]); e:=fail;
    for s in [-10..10] do if x = _q^s*BGens[i] then e:=-s; fi; od;
    Print(e,",");
  od;
  Print("]\n");
od;
