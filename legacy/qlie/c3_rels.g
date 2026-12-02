type:="C";; rank:=3;; deletion:=[1];; LogToFileOn:=false;;
Read("qlieinduction.g");
b:=BGens;;
Print("b1b2-q b2b1 = ", b[1]*b[2]-_q*b[2]*b[1], "\n");
Print("b1b3-q b3b1 = ", b[1]*b[3]-_q*b[3]*b[1], "\n");
Print("b2b4-q b4b2 = ", b[2]*b[4]-_q*b[4]*b[2], "\n");
Print("b3b4-q b4b3 = ", b[3]*b[4]-_q*b[4]*b[3], "\n");
Print("b1b4+q^-1 b2b3-q b3b2-b4b1 = ", b[1]*b[4]+_q^(-1)*b[2]*b[3]-_q*b[3]*b[2]-b[4]*b[1], "\n");
Print("b1b4-b4b1 = ", b[1]*b[4]-b[4]*b[1], "\n");
