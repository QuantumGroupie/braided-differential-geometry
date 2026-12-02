LoadPackage("quagroup");
for t in [["B",2],["C",3]] do
  R:=RootSystem(t[1],t[2]);
  Print(t,": CartanMatrix = ",CartanMatrix(R),"\n");
od;
R:=RootSystem("B",2);
Print("PositiveRoots       = ",PositiveRoots(R),"\n");
Print("ConvexOrder         = ",PositiveRootsInConvexOrder(R),"\n");
