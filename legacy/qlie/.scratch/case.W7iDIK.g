type:=A;; rank:=3;; deletion:=[1,2];; LogToFileOn:=false;;
Read("/workspace/nucleus/work/projects/p-5122bef170b34a4cae4c892dc4528149/repo/qlie/qlieinduction.g");
IdTen:=function(f,t) local xt,l,i,a,b,c,res;
  xt:=ExtRepOfObj(t); l:=Length(xt)/2; res:=0*Tensor(I,I);
  for i in [1..l] do a:=xt[2*i-1][1]; b:=xt[2*i-1][2]; c:=xt[2*i];
    res:=res+c*Tensor(a,f(b)); od; return res; end;
Print("|BGens| = ", Length(BGens), "\n");
for i in [1..Length(BGens)] do
  b:=BGens[i];
  Print("  g",i," = ",b,"\n");
  Print("      primitive: ", Dbar(b)=Tensor(I,b)+Tensor(b,I),
        "   Sbar=-id: ", Sbar(b)=-b,
        "   antipode axiom: ", ProductMap(IdTen(Sbar,Dbar(b)))=Zero(Uq), "\n");
od;
