type:="A";; rank:=5;; deletion:=[1,5];; LogToFileOn:=false;;
t0:=Runtime();;
Read("qlieinduction.g");
Print("ELAPSED_MS ",Runtime()-t0,"\n");
Print("|B_1| = ",Length(BGens),"\n");
for i in [1..Length(BGens)] do Print("  b",i," = ",BGens[i],"\n"); od;
Print("primitive: ",IsPrimitiveOnList(Dbar,BGens,true),"\n");
