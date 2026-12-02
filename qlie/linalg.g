LoadPackage("quagroup");
# --- sparse terms of a tensor-square element, keyed by monomial pair ---
TTerms := function(t)
  local xt, l, i, res, pr;
  xt := ExtRepOfObj(ConvertToNormalFormMonomialElement(t));
  l := Length(xt)/2; res := [];
  for i in [1..l] do
    if not IsZero(xt[2*i]) then
      pr := xt[2*i-1];
      Add(res, [ String([ExtRepOfObj(pr[1])[1], ExtRepOfObj(pr[2])[1]]), xt[2*i] ]);
    fi;
  od;
  return res;
end;

TermsOf := function(terms, keys)
  local v, t, i;
  v := List([1..Length(keys)], i -> Zero(QuantumField));
  for t in terms do
    i := Position(keys, t[1]);
    if i <> fail then v[i] := v[i] + t[2]; fi;
  od;
  return v;
end;

# solve A X = B over the quantum field; A is m x n, B is m x t. Returns n x t or fail.
SolveMatQF := function(A, B)
  local m, n, t, AA, BB, i, j, k, r, fac, tmp, Y, piv, s, l;
  m := Length(A); n := Length(A[1]); t := Length(B[1]);
  AA := List(A, ShallowCopy); BB := List(B, ShallowCopy);
  piv := []; r := 1;
  for k in [1..n] do
    i := r;
    while i <= m and IsZero(AA[i][k]) do i := i+1; od;
    if i <= m then
      tmp := AA[r]; AA[r] := AA[i]; AA[i] := tmp;
      tmp := BB[r]; BB[r] := BB[i]; BB[i] := tmp;
      for j in [r+1..m] do
        if not IsZero(AA[j][k]) then
          fac := AA[j][k]/AA[r][k];
          AA[j] := AA[j] - fac*AA[r];
          BB[j] := BB[j] - fac*BB[r];
        fi;
      od;
      Add(piv, [r,k]); r := r+1;
    fi;
  od;
  for j in [r..m] do if not ForAll(BB[j], IsZero) then return fail; fi; od;
  Y := List([1..n], i -> List([1..t], j -> Zero(QuantumField)));
  for i in Reversed([1..Length(piv)]) do
    r := piv[i][1]; k := piv[i][2];
    for j in [1..t] do
      s := Zero(QuantumField);
      for l in [k+1..n] do s := s + AA[r][l]*Y[l][j]; od;
      Y[k][j] := (BB[r][j] - s)/AA[r][k];
    od;
  od;
  return Y;
end;

TermsOfKeys := ts -> List(ts, x -> x[1]);

# express tensor element Y in the basis [Tensor(bk,bl)]
CoordsIn := function(Y, basisTerms, basis)
  local keys, A, B, sol, i;
  keys := Union(Concatenation(List(basisTerms, TermsOfKeys)), List(TTerms(Y), x->x[1]));
  A := List(keys, kk -> List(basisTerms, bt -> (TermsOf(bt, [kk]))[1]));
  B := List(keys, kk -> [ (TermsOf(TTerms(Y), [kk]))[1] ]);
  sol := SolveMatQF(A, B);
  if sol = fail then return fail; fi;
  return List(sol, x -> x[1]);
end;


TermsOfKeys := ts -> List(ts, x -> x[1]);

CoordsAll := function(YS, basisTerms)
  local terms, keys, A, B, sol;
  terms := List(YS, TTerms);
  keys := Union(Concatenation(List(basisTerms, TermsOfKeys)), Concatenation(List(terms, TermsOfKeys)));
  A := List(keys, kk -> List(basisTerms, bt -> (TermsOf(bt,[kk]))[1]));
  B := List(keys, kk -> List(terms, tm -> (TermsOf(tm,[kk]))[1]));
  sol := SolveMatQF(A,B);
  if sol = fail then return fail; fi;
  return sol;
end;
