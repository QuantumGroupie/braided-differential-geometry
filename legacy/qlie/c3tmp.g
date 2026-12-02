type:="C";; rank:=3;; deletion:=[3];; LogToFileOn:=false;;
t0:=Runtime();;
Read("qlieinduction.g");
Print("|BGens| = ",Length(BGens),"\n");
for i in [1..Length(BGens)] do Print("  b",i," = ",BGens[i],"\n"); od;
