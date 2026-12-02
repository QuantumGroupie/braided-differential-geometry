type:="C";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
e1:=SimplePosGenerators[1];; e2:=SimplePosGenerators[2];;
f1:=SimpleNegGenerators[1];; f2:=SimpleNegGenerators[2];;
k1:=G0[1];; k2:=G0[3];;
Print("BGens = ", BGens, "\n");
b1:=BGens[1];; b2:=BGens[2];; b3:=BGens[3];;
Print("b1 = ", b1, "\n");
Print("b2 = ", b2, "\n");
Print("b2 - [f1,f2]_{q^2}K1K2 = ", b2 - QCommutator(f1,f2,_q^2)*k1*k2, "\n");
Print("b3 - Ad_f1(b2) = ", b3 - Laction(f1,b2), "\n");
Print("Psi(b1,b2) - q^-2 b2(x)b1 = ", Braiding(b1,b2) - _q^(-2)*Tensor(b2,b1), "\n");
Print("Psi(b2,b2) - [q^-2 b2(x)b2+(q^-4-1)b3(x)b1] = ",
      Braiding(b2,b2) - (_q^(-2)*Tensor(b2,b2)+(_q^(-4)-1)*Tensor(b3,b1)), "\n");
Print("Primitive: ", IsPrimitiveOnList(Dbar,BGens,true), "\n");
Print("SignChange: ", IsSignChangeOnList(Sbar,BGens,true), "\n");
