type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g"); Read("linalg.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
b:=BGens;; n:=Length(b);;
basisTerms:=[];; basis:=[];
for i in [1..n] do for j in [1..n] do
  Add(basisTerms,TTerms(Tensor(b[i],b[j]))); Add(basis,[i,j]);
od; od;
YS:=[];;
for i in [1..n] do for j in [1..n] do Add(YS, Braiding(b[i],b[j])); od; od;
t0:=Runtime();;
M:=CoordsAll(YS,basisTerms);;
Print("solve time (ms) = ", Runtime()-t0, "\n");
if M=fail then Print("INCONSISTENT\n"); else
  for c in [1..Length(YS)] do
    Print("COL ", basis[c], " : ", List(M, row -> String(row[c])), "\n");
  od;
fi;
