type:="B";; rank:=3;; deletion:=[1,2];; LogToFileOn:=false;;
t0:=Runtime();;
Read("qlieinduction.g");
Print("elapsed(ms)=",Runtime()-t0,"\n");
Print("|BGens| = ",Length(BGens),"\n");
for i in [1..Length(BGens)] do Print("  b",i," = ",BGens[i],"\n"); od;
