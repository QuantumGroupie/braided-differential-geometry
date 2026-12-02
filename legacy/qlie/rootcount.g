LoadPackage("quagroup");
cases:=[["A",2,[1],2],["A",2,[2],2],["A",2,[1,2],2],["A",3,[1],3],["A",3,[2],4],["A",4,[1,4],6],["A",5,[1],5],["B",2,[1],3],["B",2,[2],2],["B",3,[1],5],["B",3,[2],6],["B",3,[3],3],["C",2,[1],2],["C",2,[2],3],["C",3,[1],4],["D",4,[1],6],["D",4,[2],8],["G",2,[1],2],["G",2,[2],4]];
Print("case |B_1| #roots(D-height 1) agree\n");
for c in cases do
  R:=RootSystem(c[1],c[2]);; pr:=PositiveRootsInConvexOrder(R);;
  n:=Number(pr, a -> Sum(List(c[3], j->a[j])) = 1);
  Print(c[1],c[2]," ",c[3],"  ",c[4],"  ",n,"  ",c[4]=n,"\n");
od;
