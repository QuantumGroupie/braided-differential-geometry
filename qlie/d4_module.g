type:="D";; rank:=4;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g"); Read("linalg.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
b:=BGens;; n:=Length(b);;
basisTerms:=[];;
for i in [1..n] do for j in [1..n] do Add(basisTerms,TTerms(Tensor(b[i],b[j]))); od; od;
gens:=[["E1",e[1]],["F1",f[1]],["K1",k[1]],["E3",e[3]],["F3",f[3]],["K3",k[3]],["E4",e[4]],["F4",f[4]],["K4",k[4]]];
for g in gens do
  YS:=[];;
  for i in [1..n] do for j in [1..n] do Add(YS, TensorProdAction(g[2], b[i], b[j])); od; od;
  t0:=Runtime();;
  M:=CoordsAll(YS,basisTerms);;
  Print("GEN ", g[1], " time ", Runtime()-t0, "\n");
  if M=fail then Print("INCONSISTENT\n"); else
    for c in [1..Length(YS)] do Print("ROW ",c," : ",List(M,row->String(row[c])),"\n"); od;
  fi;
od;
