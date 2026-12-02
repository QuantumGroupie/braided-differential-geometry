type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
b:=BGens;;
F:=Gminus;;  # root vectors in convex order
Print("b3 = F2 K1K2 ? ", b[3]=F[2]*k[1]*k[2], "\n");
Print("b4 - F9 K3K4 = ", b[4]-F[9]*k[3]*k[4], "\n");
Print("b4 + F9 K3K4 = ", b[4]+F[9]*k[3]*k[4], "\n");
Print("b5 = F4 K1K2K3 ? ", b[5]=F[4]*k[1]*k[2]*k[3], "\n");
Print("b6 - F7 K1K2K3K4 = ", b[6]-F[7]*k[1]*k[2]*k[3]*k[4], "\n");
Print("F7*K1234 = ", F[7]*k[1]*k[2]*k[3]*k[4], "\n");
