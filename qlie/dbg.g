type:="C";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
Read("linalg.g");
b:=BGens;;
basisTerms:=[];; basis:=[];
for i in [1..Length(b)] do for j in [1..Length(b)] do
  Add(basisTerms,TTerms(Tensor(b[i],b[j]))); Add(basis,[i,j]);
od; od;
Print("|basis| = ", Length(basis), "\n");
Print("coords of Tensor(b1,b2) = ", CoordsIn(Tensor(b[1],b[2]),basisTerms,basis), "\n");
Print("coords of Tensor(b2,b1) = ", CoordsIn(Tensor(b[2],b[1]),basisTerms,basis), "\n");
Print("coords of Tensor(b1,b2)+Tensor(b2,b1) = ", CoordsIn(Tensor(b[1],b[2])+Tensor(b[2],b[1]),basisTerms,basis), "\n");
