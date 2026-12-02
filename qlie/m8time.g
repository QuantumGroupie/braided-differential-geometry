LoadPackage("quagroup");
for t in [["A",5],["D",4],["F",4]] do
  tt:=Runtime();
  R:=RootSystem(t[1],t[2]);; Uq:=QuantizedUEA(R);;
  tU:=Runtime()-tt;
  tt:=Runtime(); S:=AntipodeMap(Uq);; tS:=Runtime()-tt;
  Print(t, ": Uq ", tU, " ms, AntipodeMap ", tS, " ms\n");
od;
