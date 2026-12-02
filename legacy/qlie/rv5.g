type:="A";; rank:=5;; deletion:=[1,5];; LogToFileOn:=false;;
Read("qlieinduction.g");
pr := PositiveRootsInConvexOrder(RootSystem("A",5));;
kk := List([1..5], i -> G0[2*i-1]);;
cand := [];;
for k in [1..5-1] do
  gamma := List([1..5], i -> 0);;
  for i in [1..k] do gamma[i] := 1; od;
  elt := Gminus[Position(pr, gamma)];;
  for i in [1..k] do elt := elt*kk[i]; od;
  Add(cand, elt);
  gamma := List([1..5], i -> 0);;
  for i in [5+1-k..5] do gamma[i] := 1; od;
  elt := Gminus[Position(pr, gamma)];;
  for i in [5+1-k..5] do elt := elt*kk[i]; od;
  Add(cand, elt);
od;
Print("A5: |cand|=",Length(cand)," |BGens|=",Length(BGens)," sets equal: ", Set(cand)=Set(BGens), "\n");
Print("  all in B: ", ForAll(cand, IsInB), "   all primitive: ", ForAll(cand, b -> Dbar(b)=Tensor(I,b)+Tensor(b,I)), "\n");
