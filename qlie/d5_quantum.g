type:="D";; rank:=5;; deletion:=[2];; LogToFileOn:=false;;
t0:=Runtime();;
Read("qlieinduction.g");
Print("ELAPSED_MS ",Runtime()-t0,"\n");
Print("D5 D={2}: |B_1| = ",Length(BGens),"\n");
for i in [1..Length(BGens)] do Print("  b",i," = ",BGens[i],"\n"); od;
