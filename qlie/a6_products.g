type:="A";; rank:=6;; deletion:=[1,6];; LogToFileOn:=false;;
Read("qlieinduction.g"); Read("linalg.g");
b:=BGens;; n:=Length(b);;
YS:=[];;
for i in [1..n] do for j in [1..n] do Add(YS, b[i]*b[j]); od; od;
terms:=List(YS, x -> TTerms(Tensor(x, I)));;
keys:=[];
for tm in terms do
  for t in tm do
    if not t[1] in keys then Add(keys, t[1]); fi;
  od;
od;
Print("numkeys ", Length(keys), "\n");
Amat:=List(keys, kk -> List(terms, tm -> Sum(Filtered(tm, t -> t[1] = kk), t -> t[2])));;
for c in [1..Length(terms)] do
  Print("COL ", c, " : ", List(Amat, row -> String(row[c])), "\n");
od;
