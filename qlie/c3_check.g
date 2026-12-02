LoadPackage("quagroup");
R:=RootSystem("C",3);
Print("CartanMatrix(C3) = ",CartanMatrix(R),"\n");
Print("PositiveRoots (convex order) = ",PositiveRootsInConvexOrder(R),"\n");
Print("root lengths ((a,a)/2) by node: ");
for i in [1..3] do Print(i,":",BilinearFormMat(R)[i][i]/2,"  "); od;
Print("\n");
