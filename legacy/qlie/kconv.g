type:="A";; rank:=3;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
kiv:=List([1..rank],i->G0[2*i]);;
# T_1 on the simple generators (i=1, j=2 adjacent)
T1E2 := e[1]*e[2]-_q*e[2]*e[1];;
T1F2 := f[2]*f[1]-_q*f[1]*f[2];;
comm := T1E2*T1F2 - T1F2*T1E2;;
Print("T1(E2) = ", T1E2, "\n");
Print("T1(F2) = ", T1F2, "\n");
Print("[T1(E2),T1(F2)] = ", comm, "\n");
Print("(K2-K2^-1)/(q-q^-1)      = ", (k[2]-kiv[2])/(_q-_q^(-1)), "\n");
Print("(K1K2-(K1K2)^-1)/(q-q^-1) = ", (k[1]*k[2]-kiv[2]*kiv[1])/(_q-_q^(-1)), "\n");
Print("matches K2  : ", comm = (k[2]-kiv[2])/(_q-_q^(-1)), "\n");
Print("matches K1K2: ", comm = (k[1]*k[2]-kiv[2]*kiv[1])/(_q-_q^(-1)), "\n");
# also the E1,F1 relation image under T1:  T1([E1,F1]) = -[K1^-1 E1, F1 K1] etc.
Print("T1 pairwise check on node 1: [T1(E1),T1(F1)] = ", 
      (kiv[1]*e[1])*(f[1]*k[1]) - (f[1]*k[1])*(kiv[1]*e[1]), "\n");
Print("(K1^-1-K1)/(q-q^-1) = ", (kiv[1]-k[1])/(_q-_q^(-1)), "\n");
