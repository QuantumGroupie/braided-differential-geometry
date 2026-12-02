type:="A";; rank:=3;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
kiv:=List([1..rank],i->G0[2*i]);;
# diagonal test with inverted K powers
Te1 := -f[1]*kiv[1];; Tf1 := -k[1]*e[1];;
Print("[Te1,Tf1] - (K1^-1-K1)/(q-q^-1) = ", Te1*Tf1-Tf1*Te1-(kiv[1]-k[1])/(_q-_q^(-1)), "\n");
Print("[Te1,Tf1] - (K1-K1^-1)/(q-q^-1) = ", Te1*Tf1-Tf1*Te1-(k[1]-kiv[1])/(_q-_q^(-1)), "\n");
# adjacent test: which ordering, and which T1(K2)?
target2a := (k[2]-kiv[2])/(_q-_q^(-1));;
target2b := (k[1]*k[2]-kiv[2]*kiv[1])/(_q-_q^(-1));;
for ord in [1,2] do
  if ord=1 then Te:=e[1]*e[2]-_q*e[2]*e[1]; Tf:=f[2]*f[1]-_q*f[1]*f[2];
  else Te:=e[2]*e[1]-_q*e[1]*e[2]; Tf:=f[1]*f[2]-_q*f[2]*f[1]; fi;
  Print("ord=",ord,"  vs K2: ", Te*Tf-Tf*Te-target2a, "   vs K1K2: ", Te*Tf-Tf*Te-target2b, "\n");
od;
