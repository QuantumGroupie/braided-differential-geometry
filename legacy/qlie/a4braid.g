type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
n:=rank;;
TiLetter := function(i, L)
  local t, j;
  t:=L[1]; j:=L[2];
  if t=1 then
    if j=i then return [[ [[4,i],[2,i]], -1 ]];        # F_i -> -K_i^-1 E_i
    elif AbsInt(j-i)=1 then return [[ [[1,j],[1,i]], 1 ], [ [[1,i],[1,j]], -_q ]];
    else return [[ [L], 1 ]]; fi;
  elif t=2 then
    if j=i then return [[ [[1,i],[3,i]], -1 ]];        # E_i -> -F_i K_i
    elif AbsInt(j-i)=1 then return [[ [[2,i],[2,j]], 1 ], [ [[2,j],[2,i]], -_q ]];
    else return [[ [L], 1 ]]; fi;
  elif t=3 then
    if j=i then return [[ [[4,i]], 1 ]]; else return [[ [L], 1 ]]; fi;
  else
    if j=i then return [[ [[3,i]], 1 ]]; else return [[ [L], 1 ]]; fi;
  fi;
end;
TiWord := function(i, w)
  local parts, L, opts, neww, p, o;
  parts := [ [ [], 1 ] ];
  for L in w do
    opts := TiLetter(i, L); neww := [];
    for p in parts do for o in opts do
      Add(neww, [ Concatenation(p[1], o[1]), p[2]*o[2] ]); od; od;
    parts := neww;
  od;
  return parts;
end;
TiElt := function(i, elt)
  local res, t, cs;
  res := [];
  for t in elt do for cs in TiWord(i, t[1]) do Add(res, [ cs[1], t[2]*cs[2] ]); od; od;
  return res;
end;
EvalWord := function(w)
  local x, L, g;
  x := One(Uq);
  for L in w do
    if L[1]=1 then g := Gminus[SimpleRoots[L[2]][2]];
    elif L[1]=2 then g := Gplus[SimpleRoots[L[2]][2]];
    elif L[1]=3 then g := G0[2*L[2]-1];
    else g := G0[2*L[2]]; fi;
    x := x*g;
  od;
  return x;
end;
EvalElt := function(elt)
  local s, t;
  s := Zero(Uq);
  for t in elt do s := s + t[2]*EvalWord(t[1]); od;
  return s;
end;
red := [1,2,1,3,2,1];;
roots := PositiveRootsInConvexOrder(RootSystem("A",4));;
for k in [1..Length(red)] do
  elt := [ [ [[1, red[k]]], 1 ] ];
  for j in [k-1, k-2 .. 1] do elt := TiElt(red[j], elt); od;
  val := EvalElt(elt);
  Print("k=",k," Mu=", val, "   (expected ", Gminus[k], ")\n");
od;
