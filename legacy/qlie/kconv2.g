type:="A";; rank:=3;; deletion:=[2];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;
k:=List([1..rank],i->G0[2*i-1]);;
kiv:=List([1..rank],i->G0[2*i]);;
target:=(k[2]-kiv[2])/(_q-_q^(-1));;
# convention A (mine): E_i E_j - q E_j E_i ; F_j F_i - q F_i F_j
Ae:=e[1]*e[2]-_q*e[2]*e[1];; Af:=f[2]*f[1]-_q*f[1]*f[2];;
# convention B (Lusztig): E_j E_i - q E_i E_j ; F_i F_j - q F_j F_i
Be:=e[2]*e[1]-_q*e[1]*e[2];; Bf:=f[1]*f[2]-_q*f[2]*f[1];;
Print("A: [T1E2,T1F2] - target = ", Ae*Af-Af*Ae-target, "\n");
Print("B: [T1E2,T1F2] - target = ", Be*Bf-Bf*Be-target, "\n");
Print("B: T1E2 = ", Be, "\n");
Print("B: T1F2 = ", Bf, "\n");
