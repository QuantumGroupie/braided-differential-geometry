type:="A";; rank:=2;; deletion:=[1];; LogToFileOn:=false;;
Read("qlieinduction.g");
IdTen:=function(f,t)
  local xt,l,i,a,b,c,res;
  xt:=ExtRepOfObj(t); l:=Length(xt)/2; res:=0*Tensor(I,I);
  for i in [1..l] do
    a:=xt[2*i-1][1]; b:=xt[2*i-1][2]; c:=xt[2*i];
    res:=res+c*Tensor(a,f(b));
  od;
  return res;
end;
for b in BGens do
  Print("b = ", b, "\n");
  Print("  Dbar(b) = ", Dbar(b), "\n");
  Print("  Sbar(b) = ", Sbar(b), "\n");
  Print("  (id x Sbar)Dbar(b) = ", ProductMap(IdTen(Sbar,Dbar(b))), "\n");
  Print("  IsInB(b)=", IsInB(b), "\n");
od;
