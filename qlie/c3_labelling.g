LoadPackage("quagroup");
R:=RootSystem("C",3);;
C:=CartanMatrix(R);;
Print("quagroup CartanMatrix      = ",C,"\n");
Print("Bourbaki C3 (a_ij=2(a_i,a_j)/(a_i,a_i)) = [[2,-1,0],[-1,2,-2],[0,-1,2]] (transpose? ",
      C=TransposedMat([[2,-1,0],[-1,2,-2],[0,-1,2]]), ")\n");
Print("root lengths (a_i,a_i)/2  = ",List([1..3],i->BilinearFormMat(R)[i][i]/2),"\n");
theta:=[2,2,1];;   # highest root of C3 in simple-root coordinates
# <theta, alpha_i^v> = sum_j theta_j C[j][i]
Print("<theta,alpha_i^v> (= coefficients of theta in the omega_i basis) = ",
      List([1..3],i->Sum([1..3],j->theta[j]*C[j][i])),"\n");
