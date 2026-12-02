type:="C";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
Read("linalg.g");
b:=BGens;;
basisTerms:=[];; basis:=[];
for i in [1..Length(b)] do for j in [1..Length(b)] do
  Add(basisTerms,TTerms(Tensor(b[i],b[j]))); Add(basis,[i,j]);
od; od;
xx:=Braiding(b[2],b[1]);
c:=CoordsIn(xx,basisTerms,basis);
Print("coords of Psi(b2,b1) = ", c, "\n");
Print("expected: q^-2 * (1,2) + (q^-4-1) * (2,1)\n");
