type:="A";; rank:=3;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
kiv:=List([1..rank],i->G0[2*i]);;
# inverted-Cartan hypothesis: T_1(K_2) = K_1^-1 K_2
targ := (kiv[1]*k[2] - k[2]*kiv[2]*k[1])/(_q-_q^(-1));;
Print("target = ", targ, "\n");
for ord in [1,2] do
  for c in [_q, _q^(-1)] do
    if ord=1 then Te:=e[1]*e[2]-c*e[2]*e[1]; Tf:=f[2]*f[1]-c*f[1]*f[2];
    else Te:=e[2]*e[1]-c*e[1]*e[2]; Tf:=f[1]*f[2]-c*f[2]*f[1]; fi;
    if Te*Tf-Tf*Te = targ then Print("MATCH ord=",ord," c=",c,"\n"); fi;
  od;
od;
Print("done\n");
