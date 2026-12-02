type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
Print("IsPrimitiveOnList(Dbar,BGens,true) = ", IsPrimitiveOnList(Dbar,BGens,true), "\n");
Print("IsSignChangeOnList(Sbar,BGens,true) = ", IsSignChangeOnList(Sbar,BGens,true), "\n");
Print("Dbar(b1) = ", Dbar(BGens[1]), "\n");
Print("Sbar(b1) = ", Sbar(BGens[1]), "\n");
