# Lusztig braid action T_i on words over {F_j, E_j, K_j, Kinv_j}, evaluated in QuaGroup.
type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;;
Read("qlieinduction.g");
n:=rank;;
# word = list of letters; letter = [t, j] with t=1:F, 2:E, 3:K, 4:K^-1
TiLetter := function(i, L)
  local t, j, res;
  t:=L[1]; j:=L[2];
  if t=1 then
    if j=i then return [[ [[4,i],[2,i]], -1 ]];       # F_i -> -K_i^-1 E_i
    elif AbsInt(j-i)=1 then return [[ [[1,j],[1,i]], 1 ], [ [[1,i],[1,j]], -_q ]];   # F_j -> F_j F_i - q F_i F_j
    else return [[ [L], 1 ]]; fi;
  elif t=2 then
    if j=i then return [[ [[1,i],[3,i]], -1 ]];       # E_i -> -F_i K_i
    elif AbsInt(j-i)=1 then return [[ [[2,i],[2,j]], 1 ], [ [[2,j],[2,i]], -_q ]];   # E_j -> E_i E_j - q E_j E_i
    else return [[ [L], 1 ]]; fi;
  elif t=3 then
    if j=i then return [[ [[4,i]], 1 ]];
    elif AbsInt(j-i)=1 then return [[ [[3,i],[3,j]], 1 ]];     # K_j -> K_i K_j
    else return [[ [L], 1 ]]; fi;
  else
    if j=i then return [[ [[3,i]], 1 ]];
    elif AbsInt(j-i)=1 then return [[ [[4,j],[4,i]], 1 ]];     # K_j^-1 -> K_j^-1 K_i^-1
    else return [[ [L], 1 ]]; fi;
  fi;
end;
TiWord := function(i, w)
  local res, L, opts, parts, p, neww;
  res := [];
  parts := [ [ [], 1 ] ];
  for L in w do
    opts := TiLetter(i, L);
    neww := [];
    for p in parts do
      for o in opts do
        Add(neww, [ Concatenation(p[1], o[1]), p[2]*o[2] ]);
      od;
    od;
    parts := neww;
  od;
  return parts;
end;
TiElt := function(i, elt)   # elt: list of [word, coeff]
  local res, t, w, cs, c;
  res := [];
  for t in elt do
    for cs in TiWord(i, t[1]) do
      Add(res, [ cs[1], t[2]*cs[2] ]);
    od;
  od;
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
red := [1,2,1,3,2,1,4,3,2,1];;
roots := PositiveRootsInConvexOrder(RootSystem("A",4));;
for k in [1..Length(red)] do
  elt := [ [ [[1, red[k]]], 1 ] ];
  for j in [k-1, k-2 .. 1] do
    elt := TiElt(red[j], elt);
  od;
  val := EvalElt(elt);
  # weight of val: from the letters of the first word
  w8 := List([1..4], i -> 0);
  for L in elt[1][1] do if L[1]=1 then w8[L[2]] := w8[L[2]]+1; fi; od;
  pos := Position(roots, w8);
  Print("k=",k,"  root=",w8,"  position in convex order=",pos,"\n");
  Print("    Lusztig F_beta = ", val, "\n");
  Print("    QuaGroup Gminus[",pos,"] = ", Gminus[pos], "\n");
od;
