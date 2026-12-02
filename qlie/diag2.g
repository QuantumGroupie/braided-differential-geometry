type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
Print("F6*F10 = ", Gminus[6]*Gminus[10], "\n");
Print("F10*F6 = ", Gminus[10]*Gminus[6], "\n");
Print("F9 = ", Gminus[9], "\n");
Print("ExtRep(F6*F10) = ", ExtRepOfObj(Gminus[6]*Gminus[10]), "\n");
Print("ExtRep(F9) = ", ExtRepOfObj(Gminus[9]), "\n");
