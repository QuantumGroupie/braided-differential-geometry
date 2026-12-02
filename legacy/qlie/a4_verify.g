type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
b:=BGens;;
Print("Psi(b1,b1) - q^-2 b1(x)b1       = ", Braiding(b[1],b[1])-_q^(-2)*Tensor(b[1],b[1]), "\n");
Print("Psi(b1,b2) - b2(x)b1            = ", Braiding(b[1],b[2])-Tensor(b[2],b[1]), "\n");
Print("Psi(b2,b1) - b1(x)b2            = ", Braiding(b[2],b[1])-Tensor(b[1],b[2]), "\n");
Print("Psi(b1,b6) - q b6(x)b1          = ", Braiding(b[1],b[6])-_q*Tensor(b[6],b[1]), "\n");
Print("Psi(b3,b4) - q b4(x)b3 - (1-q^2) b6(x)b1 = ", Braiding(b[3],b[4])-_q*Tensor(b[4],b[3])-(1-_q^2)*Tensor(b[6],b[1]), "\n");
Print("Psi(b2,b4) - q^-1 b4(x)b2       = ", Braiding(b[2],b[4])-_q^(-1)*Tensor(b[4],b[2]), "\n");
Print("Psi(b4,b2) - q^-1 b2(x)b4 - (q^-2-1) b4(x)b2 = ", Braiding(b[4],b[2])-_q^(-1)*Tensor(b[2],b[4])-(_q^(-2)-1)*Tensor(b[4],b[2]), "\n");
# is the b1(x)b2 + b2(x)b1 direction really fixed?
Print("Psi(b1(x)b2 + b2(x)b1) - (b1(x)b2 + b2(x)b1) = ", Braiding(b[1],b[2])+Braiding(b[2],b[1])-Tensor(b[1],b[2])-Tensor(b[2],b[1]), "\n");
