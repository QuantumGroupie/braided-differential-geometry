LoadPackage("quagroup");
types:=[["C",2,[2],"C2 D={2}"],["C",2,[1],"C2 D={1}"],["D",4,[2],"D4 D={2}"],["A",4,[1,4],"A4 D={1,4}"],["C",3,[1],"C3 D={1}"]];
for spec in types do
  R:=RootSystem(spec[1],spec[2]);;
  pr:=PositiveRootsInConvexOrder(R);;
  n:=0;
  for a in pr do
    if Sum(List(spec[3], j->a[j])) > 0 then n:=n+1; fi;
  od;
  Print(spec[4],": dim n^-_D = ",n,"\n");
od;
