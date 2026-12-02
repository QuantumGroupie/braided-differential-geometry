LoadPackage("quagroup");
R:=RootSystem("D",4);;
pr:=PositiveRootsInConvexOrder(R);;
Print("D4 convex order: ",pr,"\n");
Print("count with c2>0: ",Number(pr,a->a[2]>0),"\n");
Print("count all: ",Length(pr),"\n");
