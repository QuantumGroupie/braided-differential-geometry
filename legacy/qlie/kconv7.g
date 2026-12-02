type:="A";; rank:=3;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);; kiv:=List([1..rank],i->G0[2*i]);;
targs := [ ["K2",(k[2]-kiv[2])/(_q-_q^(-1))],
           ["K1K2",(k[1]*k[2]-kiv[1]*kiv[2])/(_q-_q^(-1))],
           ["K1^-1K2",(kiv[1]*k[2]-k[1]*kiv[2])/(_q-_q^(-1))],
           ["K1K2^-1",(k[1]*kiv[2]-kiv[1]*k[2])/(_q-_q^(-1))],
           ["K1^-1K2^-1",(kiv[1]*kiv[2]-k[1]*k[2])/(_q-_q^(-1))] ];;
for ord in [1,2] do
  for c in [_q, _q^(-1), 1] do
    if ord=1 then Te:=e[1]*e[2]-c*e[2]*e[1]; Tf:=f[2]*f[1]-c*f[1]*f[2];
    else Te:=e[2]*e[1]-c*e[1]*e[2]; Tf:=f[1]*f[2]-c*f[2]*f[1]; fi;
    for t in targs do
      if Te*Tf-Tf*Te = t[2] then Print("MATCH ord=",ord," c=",c," target=",t[1],"\n"); fi;
    od;
  od;
od;
Print("done\n");
