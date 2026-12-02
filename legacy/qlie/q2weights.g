cases:=[["A",4,[1,4]],["A",5,[1,5]],["A",6,[1,6]],["C",3,[1]],["D",4,[2]],["D",5,[2]]];
for c in cases do
  type:=c[1];; rank:=c[2];; deletion:=c[3];; LogToFileOn:=false;;
  Read("qlieinduction.g");
  k:=List([1..rank],i->G0[2*i-1]);;
  wts:=[];
  for b in BGens do
    w:=[];
    for j in [1..rank] do
      x:=Laction(k[j],b); e:=fail;
      for s in [-10..10] do if x = _q^s*b then e:=-s; fi; od;
      Add(w,e);
    od;
    Add(wts,w);
  od;
  pr:=PositiveRootsInConvexOrder(RootSystem(c[1],c[2]));;
  # roots of positive D-degree; weights in Dynkin labels <alpha, alpha_i^v> = sum_j a_j C[j][i]
  C:=CartanMatrix(RootSystem(c[1],c[2]));;
  sub:=Filtered(pr, a -> Sum(List(c[3], j->a[j]))>0);
  labels:=List(sub, a -> List([1..rank], i -> Sum([1..rank], j -> a[j]*C[j][i])));
  missing:=Difference(Set(labels), Set(wts));
  Print(c,": |B_1|=",Length(wts),"  |n^-_D roots|=",Length(sub),"  B_1 weights inside root labels: ", IsSubset(Set(labels),Set(wts)),
        "  missing label(s): ", missing, "\n");
od;
