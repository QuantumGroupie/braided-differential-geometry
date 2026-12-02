LoadPackage("quagroup");
R:=RootSystem("D",5);; pr:=PositiveRootsInConvexOrder(R);;
Print("D5 positive roots: ",Length(pr),"\n");
subs:=Combinations([1..5]);;
Print("D            dim n^-_D\n");
for D in subs do
  if Length(D)>0 and Length(D)<5 then
    n:=Number(pr, a -> Sum(List(D,j->a[j]))>0);
    Print(D,"   ",n,"\n");
  fi;
od;
