type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
b:=BGens;; T:=Tensor;;
mplus := T(b[1],b[6])+T(b[2],b[5])-_q*T(b[3],b[4])-_q*T(b[4],b[3])+_q^2*T(b[5],b[2])+_q^2*T(b[6],b[1]);
mminus:= T(b[1],b[6])-T(b[2],b[5])-_q*T(b[3],b[4])+_q*T(b[4],b[3])+_q^2*T(b[5],b[2])-_q^2*T(b[6],b[1]);
n1:= T(b[1],b[6])+_q^(-1)*T(b[3],b[4])+T(b[4],b[3])+_q^(-1)*T(b[6],b[1]);
n2:= T(b[2],b[5])+T(b[3],b[4])+_q^(-1)*T(b[4],b[3])+_q^(-1)*T(b[5],b[2]);
n3:= T(b[1],b[6])+_q^(-1)*T(b[3],b[4])-T(b[4],b[3])-_q^(-1)*T(b[6],b[1]);
n4:= T(b[2],b[5])-T(b[3],b[4])+_q^(-1)*T(b[4],b[3])-_q^(-1)*T(b[5],b[2]);
# Psi is a map on tensors: apply Braiding on each (b_i,b_j) and recombine
Psi := function(t) local xt,l,i,a,c,res,coef,k;
  xt:=ExtRepOfObj(t); l:=Length(xt)/2; res:=0*Tensor(I,I);
  for i in [1..l] do
    a:=xt[2*i-1]; c:=xt[2*i];
    res:=res+c*Braiding(ExtRepOfObj(a[1])[1]*1, ExtRepOfObj(a[2])[1]*1);
  od; return res; end;
Print("Psi(m+) - q^3 m+ = ", Psi(mplus)-_q^3*mplus, "\n");
Print("Psi(m-) + q^3 m- = ", Psi(mminus)+_q^3*mminus, "\n");
Print("Psi(n1) - n1 = ", Psi(n1)-n1, "\n");
Print("Psi(n2) - n2 = ", Psi(n2)-n2, "\n");
Print("Psi(n3) + n3 = ", Psi(n3)+n3, "\n");
Print("Psi(n4) + n4 = ", Psi(n4)+n4, "\n");
