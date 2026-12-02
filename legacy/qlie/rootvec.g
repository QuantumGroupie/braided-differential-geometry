check := function(n)
  local type, rank, deletion;
  type:="A";; rank:=n;; deletion:=[1,n];; LogToFileOn:=false;;
  Read("qlieinduction.g");
  local R, pr, kk, cand, k, i, pos, gamma, elt, ok;
  pr := PositiveRootsInConvexOrder(RootSystem("A",n));
  kk := List([1..n], i -> G0[2*i-1]);
  cand := [];
  for k in [1..n-1] do
    # ascending: gamma = alpha_1+...+alpha_k
    gamma := List([1..n], i -> 0);
    for i in [1..k] do gamma[i] := 1; od;
    pos := Position(pr, gamma);
    elt := Gminus[pos];
    for i in [1..k] do elt := elt*kk[i]; od;
    Add(cand, elt);
    # descending: gamma = alpha_{n+1-k}+...+alpha_n
    gamma := List([1..n], i -> 0);
    for i in [n+1-k..n] do gamma[i] := 1; od;
    pos := Position(pr, gamma);
    elt := Gminus[pos];
    for i in [n+1-k..n] do elt := elt*kk[i]; od;
    Add(cand, elt);
  od;
  Print("A",n,": candidates = ",Length(cand)," BGens = ",Length(BGens)," equal as sets: ",
        Set(cand)=Set(BGens), "\n");
  Print("   in B (IsInB) all: ", ForAll(cand, IsInB), "\n");
  Print("   primitive all: ", ForAll(cand, b -> Dbar(b)=Tensor(I,b)+Tensor(b,I)), "\n");
  Print("   weights distinct: ", Length(Set(List(cand, b -> List([1..n], j -> First([-2..2], s -> Laction(kk[j],b)=_q^s*b))))) = Length(cand), "\n");
  QUIT;
end;
check(4);
