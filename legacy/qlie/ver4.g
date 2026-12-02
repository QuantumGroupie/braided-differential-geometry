check:=function(name, x, y)
  Print(name, " = ", x, "\n");
end;
# C2 D={2}
type:="C";; rank:=2;; deletion:=[2];; LogToFileOn:=false;; Read("qlieinduction.g");
b:=BGens;;
check("C2d2 rel1", b[1]*b[2]-_q^2*b[2]*b[1], 0);
check("C2d2 rel2", b[1]*b[3]+(1-_q^2)*b[2]*b[2]-b[3]*b[1], 0);
check("C2d2 rel3", b[2]*b[3]-_q^2*b[3]*b[2], 0);
# A3 D={2}
type:="A";; rank:=3;; deletion:=[2];; LogToFileOn:=false;; Read("qlieinduction.g");
g:=BGens;;
check("A3 rel1", g[1]*g[3]-_q*g[3]*g[1], 0);
check("A3 rel4", g[2]*g[3]-g[3]*g[2], 0);
check("A3 rel3", g[1]*g[4]+(1-_q^2)/_q*g[3]*g[2]-g[4]*g[1], 0);
# D4 D={2}
type:="D";; rank:=4;; deletion:=[2];; LogToFileOn:=false;; Read("qlieinduction.g");
h:=BGens;;
check("D4 q-pair (1,2)", h[1]*h[2]-_q*h[2]*h[1], 0);
check("D4 comm (2,3)", h[2]*h[3]-h[3]*h[2], 0);
check("D4 3-term (1,5)", h[1]*h[5]+(1-_q^2)/_q*h[3]*h[2]-h[5]*h[1], 0);
check("D4 long (2,7)", h[2]*h[7]-h[4]*h[5]+_q^(-1)*h[5]*h[4]-_q^(-1)*h[7]*h[2], 0);
