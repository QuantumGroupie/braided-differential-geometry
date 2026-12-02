type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
pr := PositiveRootsInConvexOrder(RootSystem("A",4));;
kk := List([1..4], i -> G0[2*i-1]);;
cand := [];;
for k in [1..4-1] do
  gamma := List([1..4], i -> 0);;
  for i in [1..k] do gamma[i] := 1; od;
  elt := Gminus[Position(pr, gamma)];;
  for i in [1..k] do elt := elt*kk[i]; od;
  Add(cand, elt);
  gamma := List([1..4], i -> 0);;
  for i in [4+1-k..4] do gamma[i] := 1; od;
  elt := Gminus[Position(pr, gamma)];;
  for i in [4+1-k..4] do elt := elt*kk[i]; od;
  Add(cand, elt);
od;
Print("A4: |cand|=",Length(cand)," |BGens|=",Length(BGens)," sets equal: ", Set(cand)=Set(BGens), "\n");
Print("  all in B: ", ForAll(cand, IsInB), "   all primitive: ", ForAll(cand, b -> Dbar(b)=Tensor(I,b)+Tensor(b,I)), "\n");
