type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
b:=BGens;;
Print("TPA(e2,b1,b1) = ", TensorProdAction(e[2],b[1],b[1]), "\n");
Print("TPA(e3,b1,b1) = ", TensorProdAction(e[3],b[1],b[1]), "\n");
Print("TPA(f2,b1,b1) = ", TensorProdAction(f[2],b[1],b[1]), "\n");
Print("q*b1(x)b3      = ", _q*Tensor(b[1],b[3]), "\n");
Print("TPA(e2,b2,b4)-q*TPA(e2,b4,b2) = ", TensorProdAction(e[2],b[2],b[4])-_q*TensorProdAction(e[2],b[4],b[2]), "\n");
Print("TPA(e2,b1,b3)-q*TPA(e2,b3,b1) = ", TensorProdAction(e[2],b[1],b[3])-_q*TensorProdAction(e[2],b[3],b[1]), "\n");
Print("TPA(e2, b1(x)b6 - q b3(x)b4 + q^2 b5(x)b2) = ",
  TensorProdAction(e[2],b[1],b[6])-_q*TensorProdAction(e[2],b[3],b[4])+_q^2*TensorProdAction(e[2],b[5],b[2]), "\n");
