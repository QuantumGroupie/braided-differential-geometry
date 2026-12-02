type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
b:=BGens;;
qpairs:=[[1,3],[1,5],[2,4],[2,6],[3,5],[4,6]];;
ipairs:=[[1,2],[1,4],[2,3],[4,5],[3,6],[5,6]];;
for p in qpairs do
  Print("b",p[1],"b",p[2],"-q b",p[2],"b",p[1]," = ", b[p[1]]*b[p[2]]-_q*b[p[2]]*b[p[1]], "\n");
od;
for p in ipairs do
  Print("b",p[1],"b",p[2],"- b",p[2],"b",p[1]," = ", b[p[1]]*b[p[2]]-b[p[2]]*b[p[1]], "\n");
od;
