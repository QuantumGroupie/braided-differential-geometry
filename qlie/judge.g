type:="A";; rank:=2;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
b:=BGens;;
Print("A2[2] gens = ", b, "\n");
for i in [1..Length(b)] do
  Print("  gen ",i," IsInB = ", IsInB(b[i]), "  primitive = ", Dbar(b[i])=Tensor(I,b[i])+Tensor(b[i],I), "\n");
od;
# m7 claim: F3*F1 - q*F1*F3 - F2 = 0 but F1*F3 - q*F3*F1 - F2 != 0
Print("F3*F1-q*F1*F3-F2 = ", Gminus[3]*Gminus[1]-_q*Gminus[1]*Gminus[3]-Gminus[2], "\n");
Print("F1*F3-q*F3*F1-F2 = ", Gminus[1]*Gminus[3]-_q*Gminus[3]*Gminus[1]-Gminus[2], "\n");
