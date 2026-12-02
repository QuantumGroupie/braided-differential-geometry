type:="B";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
Print("PositiveRootsList=",PositiveRootsList,"\n");
Print("SimpleRoots=",SimpleRoots,"\n");
for i in [1..Length(G)] do
  Print(i, ": ", G[i], "   ext=", ExtRepOfObj(G[i]), "   MD=", MonomialDegree(G[i]), "\n");
od;
Print("DD=", DeletionDegree, "\n");
