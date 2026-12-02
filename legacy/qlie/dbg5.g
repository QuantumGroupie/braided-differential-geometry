type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g"); Read("linalg.g");
b:=BGens;;
t12:=TTerms(Tensor(b[1]*b[2], I));;
Print("terms of b1*b2 = ", t12, "\n");
keys:=Union(Concatenation(List([t12], ts -> List(ts, t -> t[1]))));;
Print("keys = ", keys, "\n");
Print("match test = ", Filtered(t12, t -> t[1] = keys[1]), "\n");
Print("sum = ", Sum(Filtered(t12, t -> t[1] = keys[1]), t -> t[2]), "\n");
