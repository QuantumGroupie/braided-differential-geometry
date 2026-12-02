type:="C";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g"); Read("linalg.g");
b:=BGens;;
t12:=TTerms(Tensor(b[1],b[2]));;
Print("keys of b1(x)b2 = ", List(t12,x->x[1]), "\n");
t11:=TTerms(Tensor(b[1],b[1]));;
Print("keys of b1(x)b1 = ", List(t11,x->x[1]), "\n");
t21:=TTerms(Tensor(b[2],b[1]));;
Print("keys of b2(x)b1 = ", List(t21,x->x[1]), "\n");
