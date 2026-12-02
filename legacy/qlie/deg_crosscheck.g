# deg_crosscheck.g -- independent check of the engine's degree-n dimensions
#
# Reads the legacy QuaGroup script and computes dim B_n as the rank of the
# n-fold products of BGens in U_q, in QuaGroup's monomial basis.  This is an
# independent route to the numbers the quantum-shuffle engine reports from
# homogeneous_relations(n), and it works in the non-simply-laced types.
#
# Run from this directory (QuaGroup must be installed):
#     gap -q -b deg_crosscheck.g
# Expected output is recorded in cases/degree34-crosscheck.txt.
SizeScreen([200,24]);;
NZ := function(x)
  local e, res, i;
  if IsZero(x) then return []; fi;
  e := ExtRepOfObj(x); res := [];
  for i in [1..Length(e)/2] do
    if not IsZero(e[2*i]) then Add(res, [e[2*i-1], e[2*i]]); fi;
  od;
  return res;
end;
RankQF := function(M)
  local A, m, n, r, k, i, j, fac, tmp;
  A := List(M, ShallowCopy); m := Length(A); if m = 0 then return 0; fi;
  n := Length(A[1]); r := 1;
  for k in [1..n] do
    i := r;
    while i <= m and IsZero(A[i][k]) do i := i + 1; od;
    if i <= m then
      tmp := A[r]; A[r] := A[i]; A[i] := tmp;
      for j in [r+1..m] do
        if not IsZero(A[j][k]) then
          fac := A[j][k]/A[r][k];
          A[j] := A[j] - fac*A[r];
        fi;
      od;
      r := r + 1;
      if r > m then break; fi;
    fi;
  od;
  return r - 1;
end;
# all products of exactly d factors from BGens
Prods := function(d)
  local P, old, x, b;
  P := List([1..Length(BGens)], i -> BGens[i]);
  for x in [2..d] do
    old := P; P := [];
    for b in BGens do for x2 in old do Add(P, b*x2); od; od;
  od;
  return P;
end;
Deg := function(ty, rk, del, d)
  local n, prods, keys, M, rk3;
  type := ty;; rank := rk;; deletion := del;; LogToFileOn := false;;
  Read("qlieinduction.g"); Read("linalg.g");
  n := Length(BGens);
  prods := Prods(d);
  keys := Set(Concatenation(List(prods, p -> List(NZ(p), t -> t[1]))));
  M := List(keys, kk -> List(prods, p -> (TermsOf(NZ(p), [kk]))[1]));
  rk3 := RankQF(M);
  Print("GAP  ", ty, rk, " D=", del, " deg ", d, ":  dim B1 = ", n,
        "  monomials = ", Length(prods), "  dim B", d, " = ", rk3,
        "  (relations = ", n^d - rk3, ")\n");
end;
Deg("C",2,[2],3); Deg("C",2,[2],4); Deg("C",2,[2],5);
Deg("C",2,[1],3); Deg("C",2,[1],4); Deg("C",2,[1],5);
Deg("G",2,[1],3); Deg("G",2,[1],4); Deg("G",2,[1],5);
Deg("A",3,[2],3); Deg("A",3,[2],4); Deg("A",3,[2],5);
QUIT;
