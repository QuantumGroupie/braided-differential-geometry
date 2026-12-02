type:="C";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
b:=BGens;;
Print("ExtRep(Tensor(b1,b2)) = ", ExtRepOfObj(Tensor(b[1],b[2])), "\n");
Print("Length = ", Length(ExtRepOfObj(Tensor(b[1],b[2]))), "\n");
Print("ExtRep(b1) = ", ExtRepOfObj(b[1]), "\n");
Print("ExtRep(b2) = ", ExtRepOfObj(b[2]), "\n");
