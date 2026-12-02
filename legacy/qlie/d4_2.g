type:="D";; rank:=4;; deletion:=[2];; LogToFileOn:=false;;
t0:=Runtime();;
Read("qlieinduction.g");
Print("elapsed(ms)=",Runtime()-t0,"\n");
Print("number of positive roots = ",roots,"\n");
Print("positive roots in convex order = ",PositiveRootsList,"\n");
Print("simple root positions = ",List(SimpleRoots,x->x[2]),"\n");
Print("|BGens| = ",Length(BGens),"\n");
for i in [1..Length(BGens)] do Print("  b",i," = ",BGens[i],"\n"); od;
