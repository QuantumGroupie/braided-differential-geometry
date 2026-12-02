cases := [ ["A",2,[1]], ["A",2,[2]], ["A",2,[1,2]], ["A",3,[1]], ["A",3,[2]],
           ["B",2,[1]], ["B",2,[2]], ["C",3,[1]], ["G",2,[1]], ["G",2,[2]] ];
for c in cases do
  type := c[1];; rank := c[2];; deletion := c[3];; LogToFileOn := false;;
  t0 := Runtime();;
  Print("################ ", type, rank, " deletion=", deletion, "\n");
  Read("qlieinduction.g");
  Print("roots=", roots, "  DD=", DeletionDegree, "\n");
  Print("MDlist=", MDlist, "\n");
  Print("|BGens|=", Length(BGens), "  BGens=", BGens, "\n");
  Print("time(ms)=", Runtime()-t0, "\n");
od;
