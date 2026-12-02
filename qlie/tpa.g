type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
k:=List([1..rank],i->G0[2*i-1]);;
b:=BGens;;
Print("Laction(k2,b3) = ", Laction(k[2],b[3]), "\n");
Print("TensorProdAction(k2,b3,b1) = ", TensorProdAction(k[2],b[3],b[1]), "\n");
Print("Tensor(K2.b3, K2.b1) = ", Tensor(Laction(k[2],b[3]),Laction(k[2],b[1])), "\n");
