Read("linalg.g");
A:=[[1,2],[3,4]];; B:=[[5],[6]];;
Print("rational solve: ", SolveMatQF(A,B), "  expected [[-4],[9/2]]\n");
A2:=[[1,0,1],[0,1,1]];; B2:=[[3],[4]];;
Print("underdetermined: ", SolveMatQF(A2,B2), "\n");
A3:=[[_q,0],[0,_q^2]];; B3:=[[_q^2],[_q^3]];;
Print("quantum solve: ", SolveMatQF(A3,B3), "  expected [[q],[q]]\n");
