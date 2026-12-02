LoadPackage("quagroup");
Print("IsField(QuantumField) = ", IsField(QuantumField), "\n");
Print("_q^-1 = ", _q^(-1), "\n");
a:=(_q^2-1); b:=(_q-1);
Print("(q^2-1)/(q-1) = ", a/b, "\n");
Print("SolutionMat test: ", SolutionMat([[_q,0],[0,_q^2]], [_q^2,_q^3]), "\n");
