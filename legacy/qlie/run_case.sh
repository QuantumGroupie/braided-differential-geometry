#!/usr/bin/env bash
# usage: ./run_case.sh TYPE RANK "DELETION"      e.g. ./run_case.sh A 3 "[1,2]"
set -euo pipefail
dir=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp "$dir/.scratch/case.XXXXXX.g")
cat > "$tmp" <<EOF
type:=$1;; rank:=$2;; deletion:=$3;; LogToFileOn:=false;;
Read("$dir/qlieinduction.g");
IdTen:=function(f,t) local xt,l,i,a,b,c,res;
  xt:=ExtRepOfObj(t); l:=Length(xt)/2; res:=0*Tensor(I,I);
  for i in [1..l] do a:=xt[2*i-1][1]; b:=xt[2*i-1][2]; c:=xt[2*i];
    res:=res+c*Tensor(a,f(b)); od; return res; end;
Print("|BGens| = ", Length(BGens), "\n");
for i in [1..Length(BGens)] do
  b:=BGens[i];
  Print("  g",i," = ",b,"\n");
  Print("      primitive: ", Dbar(b)=Tensor(I,b)+Tensor(b,I),
        "   Sbar=-id: ", Sbar(b)=-b,
        "   antipode axiom: ", ProductMap(IdTen(Sbar,Dbar(b)))=Zero(Uq), "\n");
od;
EOF
cd "$dir" && timeout "${QLIE_TIMEOUT:-300}" gap -q "$tmp" | grep -v '^type :=\|^rank :=\|^deletion :=\|^BGens='
rm -f "$tmp"
