type:="A";; rank:=3;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
kiv:=List([1..rank],i->G0[2*i]);;
target:=(k[2]-kiv[2])/(_q-_q^(-1));;
for ord in [1,2] do
  for c in [_q, _q^(-1), 1] do
    if ord=1 then
      Te:=e[1]*e[2]-c*e[2]*e[1]; Tf:=f[2]*f[1]-c*f[1]*f[2];
    else
      Te:=e[2]*e[1]-c*e[1]*e[2]; Tf:=f[1]*f[2]-c*f[2]*f[1];
    fi;
    Print("ord=",ord," c=",c," : [Te,Tf]-target = ", Te*Tf-Tf*Te-target, "\n");
  od;
od;
