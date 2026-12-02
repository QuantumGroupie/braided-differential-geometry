type:="A";; rank:=2;; deletion:=[1];; LogToFileOn:=false;;
Read("qlieinduction.g");
b:=BGens;;
# braided tensor product: (a(x)b).(c(x)d) = sum_k a x_k (x) y_k d , Braiding(b,c)=sum_k f_k x_k(x)y_k
BraidedProd:=function(X,Y)
  local xt,yt,lx,ly,i,j,res,ai,bi,ci,di,cij,W,wl,k,wx,wy,wc;
  xt:=ExtRepOfObj(X); yt:=ExtRepOfObj(Y); lx:=Length(xt)/2; ly:=Length(yt)/2;
  res:=0*Tensor(I,I);
  for i in [1..lx] do
    for j in [1..ly] do
      ai:=xt[2*i-1][1]; bi:=xt[2*i-1][2]; cij:=xt[2*i];
      ci:=yt[2*j-1][1]; di:=yt[2*j-1][2];
      W:=Braiding(bi,ci); wl:=ExtRepOfObj(W);
      for k in [1..Length(wl)/2] do
        wx:=wl[2*k-1][1]; wy:=wl[2*k-1][2]; wc:=wl[2*k];
        res:=res+cij*yt[2*j]*wc*Tensor(ai*wx, wy*di);
      od;
    od;
  od;
  return ConvertToNormalFormMonomialElement(res);
end;
Print("Dbar(b1) = ", Dbar(b[1]), "\n");
Print("Dbar(b1*b1) = ", Dbar(b[1]*b[1]), "\n");
Print("BraidedProd(Dbar b1, Dbar b1) = ", BraidedProd(Dbar(b[1]),Dbar(b[1])), "\n");
Print("difference = ", Dbar(b[1]*b[1]) - BraidedProd(Dbar(b[1]),Dbar(b[1])), "\n");
Print("---- pair (1,2) ----\n");
Print("Dbar(b1*b2) = ", Dbar(b[1]*b[2]), "\n");
Print("BraidedProd(Dbar b1, Dbar b2) = ", BraidedProd(Dbar(b[1]),Dbar(b[2])), "\n");
Print("difference = ", Dbar(b[1]*b[2]) - BraidedProd(Dbar(b[1]),Dbar(b[2])), "\n");
