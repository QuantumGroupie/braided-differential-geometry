type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
f:=List([1..rank],i->Gminus[SimpleRoots[i][2]]);;   # f_i = root vector of simple root i
e:=List([1..rank],i->Gplus[SimpleRoots[i][2]]);;    # e_i
k:=List([1..rank],i->G0[2*i-1]);;                   # K_i
b:=BGens;;
Print("f = ",f,"\n"); Print("e = ",e,"\n"); Print("k = ",k,"\n");
Print("b1 = f1 K1 : ", b[1]=f[1]*k[1], "\n");
Print("b2 = f4 K4 : ", b[2]=f[4]*k[4], "\n");
Print("b3 = [f1,f2]_q K1K2 : ", b[3]=QCommutator(f[1],f[2],_q)*k[1]*k[2], "\n");
Print("b4 = [f3,f4]_q K3K4 : ", b[4]=QCommutator(f[3],f[4],_q)*k[3]*k[4], "\n");
Print("b5 = [f3,b3]_q : ", b[5]=QCommutator(f[3],QCommutator(f[1],f[2],_q),_q)*k[1]*k[2]*k[3], "\n");
Print("b6 = [f3,b5]_q : ", b[6]=QCommutator(f[3],QCommutator(f[3],QCommutator(f[1],f[2],_q),_q),_q)*k[1]*k[2]*k[3]*k[4], "\n");
Print("b6 - Ad_f3(b5) = ", b[6]-Laction(f[3],b[5]), "\n");
Print("---- Ad of simple f_j, j in J={2,3} ----\n");
for i in [1..6] do
  Print("Ad_f2(b",i,") = ", Laction(f[2],b[i]), "\n");
  Print("Ad_f3(b",i,") = ", Laction(f[3],b[i]), "\n");
od;
