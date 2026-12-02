#Quantum Lie induction:
#
#For *simple* Lie algebras
#
#Initialise list of defined variables and their values
QLIDefinedVariables:=[];
#
#Initialise list of defined functions and the number of arguments they take
QLIDefinedFunctions:=[];
#
#Define before reading:
#
#type = "A", "B", ... , "G"
#
while not(IsBoundGlobal("type")) do
    Error("Type unspecified: set variable type \n");
od;
Print("type := "); View(type); Print("\n");
Add(QLIDefinedVariables,["type",type]);
#
#rank = integer, appropriate to type
#
while not(IsBoundGlobal("rank")) do
    Error("Rank unspecified: set variable rank \n");
od;
Print("rank := "); View(rank); Print("\n");
Add(QLIDefinedVariables,["rank",rank]);
#
#deletion = *list* of nodes from 1,..,rank to delete
#
while not(IsBoundGlobal("deletion")) do
    Error("Deletion list unspecified: set variable deletion \n");
od;
while (Maximum(deletion)>rank) do
    Error("Invalid deletion: list must be sublist of [1..rank] \n");
od;
Print("deletion := "); View(deletion); Print("\n");
Add(QLIDefinedVariables,["deletion",deletion]);
#
#Logging on/off:
while not(IsBoundGlobal("LogToFileOn")) do
    Error("Desired logging behaviour unspecified: set variable LogToFileOn=true/false \n");
od;
DefaultLogFile:=Concatenation("qli.",type,String(rank),".",ReplacedString(String(deletion)," ",""));
if LogToFileOn then 
    while not(IsBoundGlobal("LogFile")) do
        Error("Log file unspecified: set variable LogFile to \n   a) DefaultLogFile := ",DefaultLogFile,"\n   b) your own choice of log file \n");
    od;
fi; 
if LogToFileOn then
    LogTo(LogFile);
fi;
#
if LogToFileOn then AppendTo(LogFile,"Quantum Lie induction for type",type,String(rank)," and deletion ",ReplacedString(String(deletion)," ",""),"\n"); fi;
if LogToFileOn then AppendTo(LogFile,"\n"); fi;
#
LoadPackage("quagroup");
#
#
#Useful functions
#
IsNotZero:=function(x)
    return not(IsZero(x));
end;
if LogToFileOn then AppendTo(LogFile,"IsNotZero := function of 1 variable \n"); fi;
Add(QLIDefinedFunctions,["IsNotZero",1]);
#
IsNotInteger:=function(x)
    return not(IsInt(x));
end;
if LogToFileOn then AppendTo(LogFile,"IsNotInteger := function of 1 variable \n"); fi;
Add(QLIDefinedFunctions,["IsNotInteger",1]);
#
#
#
#Basic objects
#
R:=RootSystem(type,rank);
if LogToFileOn then AppendTo(LogFile,"R := "); AppendTo(LogFile,R); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["R",R]);
#
Uq:=QuantizedUEA(R);
if LogToFileOn then AppendTo(LogFile,"Uq := "); AppendTo(LogFile,Uq); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["Uq",Uq]);
#
G:=GeneratorsOfAlgebra(Uq);
if LogToFileOn then AppendTo(LogFile,"G := <Generators of Uq> \n   "); AppendTo(LogFile,G); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["G",G]);
#
I:=Identity(Uq);
if LogToFileOn then AppendTo(LogFile,"I := <Identity element of Uq> \n"); fi;
Add(QLIDefinedVariables,["I",I]);
#
Uqfam:=ElementsFamily(FamilyObj(Uq));
if LogToFileOn then AppendTo(LogFile,"Uqfam := <Elements family corresponding to Uq> \n"); fi;
Add(QLIDefinedVariables,["Uqfam",Uqfam]);
#
roots:=Length(NegativeRoots(R));
if LogToFileOn then AppendTo(LogFile,"roots := <Number of Positive/Negative roots in R> = \n   "); fi;
if LogToFileOn then AppendTo(LogFile,roots); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["roots",roots]);
#
#List of positive roots in convex order; matches G
PositiveRootsList:=PositiveRootsInConvexOrder(R);
if LogToFileOn then AppendTo(LogFile,"PositiveRootsList := <Positive roots of R in convex order> \n   "); fi;
if LogToFileOn then AppendTo(LogFile,PositiveRootsList); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["PositiveRootsList",PositiveRootsList]);
#
#Hopf structure
#
D:=ComultiplicationMap(Uq,2);
if LogToFileOn then AppendTo(LogFile,"D := <Coproduct of Uq> \n   "); AppendTo(LogFile,D); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["D",D]);
#
#D2:=ComultiplicationMap(Uq,3);
#if LogToFileOn then AppendTo(LogFile,"D2 := <(D \\tensor id) o D> \n   "); if LogToFileOn then AppendTo(LogFile,D2); if LogToFileOn then AppendTo(LogFile,"\n");
#Add(QLIDefinedVariables,["D2",D2]);
#
S:=AntipodeMap(Uq);
if LogToFileOn then AppendTo(LogFile,"S := <Antipode of Uq> \n   "); AppendTo(LogFile,S); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["S",S]);
#
#Laction := Left quantum adjoint action of Uq on itself
#
Laction:=function(h,b)
    local Dh, xDh, l, k, h1, h2, scalar, mon, img;
    if IsZero(h) then
        return Zero(Uq);
    else    
        Dh:=Image(D,h);
        xDh:=ExtRepOfObj(Dh);
        l:=Length(xDh);
        img:=Zero(Uq);
        for k in [1..(l/2)] do
            h1:=xDh[2*k-1][1];
            h2:=xDh[2*k-1][2];
            scalar:=xDh[2*k];
            mon:=h1*b*(Image(S,h2));
            img:=img+scalar*mon;
        od;
        return img;
    fi;  
end;
if LogToFileOn then AppendTo(LogFile,"Laction := function in 2 variables h,b, returns quantum adjoint action h \\laction b \n"); fi;
Add(QLIDefinedFunctions,["Laction",2]);
#
#Raction := Right quantum adjoint action of Uq on itself
#   derived from Laction by b \raction h = (Sh) \laction b
#
Raction:=function(b,h)
    local Dh, xDh, l, k, h1, h2, scalar, mon, img;
    if IsZero(h) then
        return Zero(Uq);
    else
        Dh:=Image(D,h);
        xDh:=ExtRepOfObj(Dh);
        l:=Length(xDh);
        img:=Zero(Uq);
        for k in [1..(l/2)] do
            h1:=xDh[2*k-1][1];
            h2:=xDh[2*k-1][2];
            scalar:=xDh[2*k];
            mon:=(Image(S,h2))*b*(Image(S,Image(S,h1)));
            img:=img+scalar*mon;
        od;
        return img;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"Raction := function in 2 variables b,h, returns quantum adjoint action b \\raction h \n"); fi;
Add(QLIDefinedFunctions,["Raction",2]);
#
#Uq0, minus, plus, geq and leq subalgebras
#
    #Uq0: generated by Ki and inverses
    #
    Uq0:=SubalgebraWithOne(Uq,G{[(roots+1)..(roots+2*rank)]});
    if LogToFileOn then AppendTo(LogFile,"Uq0 := <SubalgebraWithOne generated by Ki, \\inv(Ki)> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Uq0); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Uq0",Uq0]);
    #
    #G0: generators of Uq0
    #
    G0:=GeneratorsOfAlgebraWithOne(Uq0);
    if LogToFileOn then AppendTo(LogFile,"G0 := <Generators of Uq0> \n   "); AppendTo(LogFile,G0); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["G0",G0]);
    #
    #Uqminus: generated by Fi
    #
    Uqminus:=Subalgebra(Uq,G{[1..(roots)]});
    if LogToFileOn then AppendTo(LogFile,"Uqminus := <Subalgebra generated by Fi> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Uqminus); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Uqminus",Uqminus]);
    #
    #Gminus: generators of Uqminus
    #
    Gminus:=GeneratorsOfAlgebra(Uqminus);
    if LogToFileOn then AppendTo(LogFile,"Gminus := <Generators of Uqminus> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Gminus); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Gminus",Gminus]);
    #
    #Uqplus: generated by Ei
    #
    Uqplus:=Subalgebra(Uq,G{[(roots+2*rank+1)..(2*(rank+roots))]});
    if LogToFileOn then AppendTo(LogFile,"Uqplus := <Subalgebra generated by Ei> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Uqplus); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Uqplus",Uqplus]);
    #
    #Gplus: generators of Uqplus
    #
    Gplus:=GeneratorsOfAlgebra(Uqplus);
    if LogToFileOn then AppendTo(LogFile,"Gplus := <Generators of Uqplus> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Gplus); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Gplus",Gplus]);
    #
    #Uqleq: generated by Fi and Ki, \inv(Ki)
    #
    Uqleq:=Subalgebra(Uq,G{[1..(roots+2*rank)]});
    if LogToFileOn then AppendTo(LogFile,"Uqleq := <Subalgebra generated by Fi, Ki, \\inv(Ki)> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Uqleq); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Uqleq",Uqleq]);
    #
    #Gleq: generators of Uqleq
    #
    Gleq:=GeneratorsOfAlgebra(Uqleq);
    if LogToFileOn then AppendTo(LogFile,"Gleq := <Generators of Uqleq> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Gleq); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Gleq",Gleq]);
    #
    #Uqgeq: generated by Ei and Ki, \inv(Ki)
    #
    Uqgeq:=Subalgebra(Uq,G{[(roots+1)..(2*(rank+roots))]});
    if LogToFileOn then AppendTo(LogFile,"Uqgeq := <Subalgebra generated by Ei, Ki, \\inv(Ki)> \n   "); fi;
    if LogToFileOn then AppendTo(LogFile,Uqgeq); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Uqgeq",Uqgeq]);
    #
    #Ggeq: generators of Uqgeq
    #
    Ggeq:=GeneratorsOfAlgebra(Uqgeq);
    if LogToFileOn then AppendTo(LogFile,"Ggeq := <Generators of Uqgeq> \n"); fi;
    if LogToFileOn then AppendTo(LogFile,Ggeq); AppendTo(LogFile,"\n"); fi;
    Add(QLIDefinedVariables,["Ggeq",Ggeq]);
    #
    #
    #
#Tensor square definitions
#
T2Uq:=TensorPower(Uq,2);
if LogToFileOn then AppendTo(LogFile,"T2Uq := <Tensor square of Uq> \n   "); AppendTo(LogFile,T2Uq); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["T2Uq",T2Uq]);
#
#Elements family for T2Uq
#
Tfam:=ElementsFamily(FamilyObj(T2Uq));
if LogToFileOn then AppendTo(LogFile,"Tfam := <Elements family corresponding to T2Uq> \n   "); fi;
if LogToFileOn then AppendTo(LogFile,Tfam); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["Tfam",Tfam]);
#
#Tensor function: input 2 objects, returns x \tensor y
#   
Tensor:=function(x,y)
    local xx, xy, lx, ly, i, j, list, res, ximg;
    xx:=ExtRepOfObj(x);
    xy:=ExtRepOfObj(y);
    lx:=Length(xx)/2;
    ly:=Length(xy)/2;
    list:=[];
    for j in [1..(ly)] do
        for i in [1..(lx)] do
            Add(list,[ObjByExtRep(Uqfam,[xx[2*i-1],1]),ObjByExtRep(Uqfam,[xy[2*j-1],1])]);
            Add(list,Identity(QuantumField)*xx[2*i]*xy[2*j]);
        od;
    od;
    ximg:=ConvertToNormalFormMonomialElement(ObjByExtRep(Tfam,list));
    return ximg;
end;
if LogToFileOn then AppendTo(LogFile,"Tensor := function of 2 variables, returns a \\tensor b \n"); fi;
Add(QLIDefinedFunctions,["Tensor",2]);
#
#Tensor product action: input QEA generator gen, returns action of gen on tensor (ten1 \tensor ten2)
#
TensorProdAction:=function(gen,ten1,ten2)
    local dgen,dl,list,x;
    dgen:=ExtRepOfObj(D(gen));
    dl:=Length(dgen)/2;
    if dl=1 then x:=Tensor(Laction(dgen[1][1],ten1),Laction(dgen[1][2],ten2)); fi;
    if dl=2 then x:=Tensor(Laction(dgen[1][1],ten1),Laction(dgen[1][2],ten2))+Tensor(Laction(dgen[3][1],ten1),Laction(dgen[3][2],ten2)); fi;  
    if dl=3 then x:=Tensor(Laction(dgen[1][1],ten1),Laction(dgen[1][2],ten2))+dgen[4]*Tensor(Laction(dgen[3][1],ten1),Laction(dgen[3][2],ten2))+Tensor(Laction(dgen[5][1],ten1),Laction(dgen[5][2],ten2)); fi;  
    return x;
end;
if LogToFileOn then AppendTo(LogFile,"TensorProdAction := function of 3 variables, returns g \\laction a \\tensor b \n"); fi;
Add(QLIDefinedFunctions,["TensorProdAction",3]);
#
#RootMultiplicity: mult_{i}(\alpha)
#i.e. multiplicity of ith simple in positive root \alpha=PositiveRootsList[j]
#
RootMultiplicity:=function(i,j)
    return PositiveRootsList[j][i];
end;
if LogToFileOn then AppendTo(LogFile,"RootMultiplicity := function of 2 variables (i,j), returns multiplicity of the ith simple root in PositiveRootsList[j] \n"); fi;
Add(QLIDefinedFunctions,["RootMultiplicity",2]);
#
#Save above to workspace for type/rank for later recovery, if it doesn't exist
#
#if LogToFileOn then
#    LogTo();
#fi;
#SaveWorkspaceFile:=Concatenation(LogFile,".ws");
#SaveWorkspace(SaveWorkspaceFile);
#if LogToFileOn then
#    LogTo(LogFile);
#fi;
#
#Deletion-dependent functions
#Degree:
#
DeletionMultiplicity:=function(j)
    local sum, i;
    sum:=0;
    for i in deletion do
        sum:=sum+RootMultiplicity(i,j);
    od;
    return sum;
end;
if LogToFileOn then AppendTo(LogFile,"DeletionMultiplicity := function in 1 variable j, returns total multiplicity over <deletion> for PositiveRootsList[j] \n"); fi;
Add(QLIDefinedFunctions,["DeletionMultiplicity",1]);
#
#Deletion multiplicities for all roots in PositiveRootsList
DMPosRootsList:=[];;
for i in [1..(roots)] do
    Add(DMPosRootsList,DeletionMultiplicity(i));
od;
Add(QLIDefinedVariables,["DMPosRootsList",DMPosRootsList]);
#
#Degree list:
#
DeletionDegree:=[];;
for j in [1..roots] do #degree of Fj
    Add(DeletionDegree,(-1)*DeletionMultiplicity(j));
od;
for j in [1..(2*rank)] do #degree of Ki, inv(Ki)
    Add(DeletionDegree,0);
od;
for j in [1..roots] do #degree of Ej
    Add(DeletionDegree,DeletionMultiplicity(j));
od;
if LogToFileOn then AppendTo(LogFile,"DeletionDegree := list with ith position containing the deletion degree of the ith generator of Uq \n"); fi;
Add(QLIDefinedVariables,["DeletionDegree",DeletionDegree]);
#
#MonomialDegree: calculate degree of a given monomial
#
MonomialDegree:=function(m) 
    local xm, xmon, i, xmonk, k, sum;
    xm:=ExtRepOfObj(m);
    xmon:=xm[1];
    i:=PositionProperty(xmon,IsNotInteger);
    if i=fail then
        i:=Length(xmon)+1;
    fi;
    xmonk:=xmon{[1..(i-1)]};
    sum:=0;
    for k in [1..(Length(xmonk)/2)] do
        if xmonk[2*k-1]<=roots then
            sum:=sum+(DeletionDegree[xmonk[2*k-1]]*xmonk[2*k]);
        elif xmonk[2*k-1]>roots+rank then
            sum:=sum+(DeletionDegree[xmonk[(2*k-1)]+rank]*xmonk[2*k]);
        fi;
    od;
    return sum;
end;
if LogToFileOn then AppendTo(LogFile,"MonomialDegree := function in 1 variable, returns degree of monomial \n"); fi;
Add(QLIDefinedFunctions,["MonomialDegree",1]);
#
#Monomial degrees for all generators
#
MDlist:=[];
for i in [1..Length(G)] do
    Add(MDlist,MonomialDegree(G[i]));
od;
Add(QLIDefinedVariables,["MDlist",MDlist]);
#
#ProjectionOnMonomial: if degree=0 is Id, else is Zero
#
ProjectionOnMonomial:=function(m)
    if MonomialDegree(m)=0 then
        return m;
    else
        return Zero(Uq);
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"ProjectionOnMonomial := function in 1 variable m, returns m if degree(m)=0 and Zero otherwise \n"); fi;
Add(QLIDefinedFunctions,["ProjectionOnMonomial",1]);
#
#pTidoD := (p \tensor id) \circ D
#
pTidoD:=function(g)
    local Dg, xDg, l, list, k, xmon, mon, nmon, xnmon, lxnmon, j, img;
    Dg:=Image(D,g);
    xDg:=ExtRepOfObj(Dg);
    l:=Length(xDg);
    img:=0*Tensor(I,I);
    #list:=[];
    for k in [1..(l/2)] do
        xmon:=xDg[2*k]*Tensor(ProjectionOnMonomial(xDg[2*k-1][1]),xDg[2*k-1][2]);
        #mon:=ObjByExtRep(Tfam,xmon);
        nmon:=ConvertToNormalFormMonomialElement(xmon);
        #xnmon:=ExtRepOfObj(nmon);
        #lxnmon:=Length(xnmon);
        #for j in [1..(lxnmon/2)] do
        #    if IsNotZero(xnmon[2*j]) then
        #        Add(list,xnmon[2*j-1]);
        #        Add(list,xDg[2*k]*xnmon[2*j]);
        #    fi;
        #od;
        img:=img+nmon;
    od;   
    img:=ConvertToNormalFormMonomialElement(img);
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"pTidoD := function in 1 variable g, returns (p \\tensor id)(Dg) \n"); fi;
Add(QLIDefinedFunctions,["pTidoD",1]);
#
#idTpoD := (id \tensor p) \circ D
#
idTpoD:=function(g)
    local Dg, xDg, l, list, k, xmon, mon, nmon, xnmon, lxnmon, j, img;
    Dg:=Image(D,g);
    xDg:=ExtRepOfObj(Dg);
    l:=Length(xDg);
    img:=0*Tensor(I,I);
    #list:=[];
    for k in [1..(l/2)] do
        xmon:=xDg[2*k]*Tensor(xDg[2*k-1][1],ProjectionOnMonomial(xDg[2*k-1][2]));
        #mon:=ObjByExtRep(Tfam,xmon);
        nmon:=ConvertToNormalFormMonomialElement(xmon);
        #xnmon:=ExtRepOfObj(nmon);
        #lxnmon:=Length(xnmon);
        #for j in [1..(lxnmon/2)] do
        #    if IsNotZero(xnmon[2*j]) then
        #        Add(list,xnmon[2*j-1]);
        #        Add(list,xDg[2*k]*xnmon[2*j]);
        #    fi;
        #od;
        img:=img+nmon;
    od;
    img:=ConvertToNormalFormMonomialElement(img);
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"idTpoD := function in 1 variable g, returns (id \\tensor p)(g) \n"); fi;
Add(QLIDefinedFunctions,["idTpoD",1]);
#
#Functions for braided group structures of B and Bdual
#
#Dbardual := Braided coproduct on Bdual
#
#
Spid:=function(g)
    local Dg, xDg, l, img, k, g1, g2, c, mon;
    Dg:=Image(D,g);
    xDg:=ExtRepOfObj(Dg);
    l:=Length(xDg);
    img:=Zero(Uq);
    for k in [1..(l/2)] do
        g1:=xDg[2*k-1][1];
        g2:=xDg[2*k-1][2];
        c:=xDg[2*k];
        mon:=c*(Image(S,ProjectionOnMonomial(g1))*g2);
        img:=img+mon;
    od;
    return img;
end;
#
Dbardual:=function(g) 
    local Dg, xDg, l, list, k, b1, b2, xmon, mon, nmon, xnmon, lxnmon, j, img;
    Dg:=Image(D,g);
    xDg:=ExtRepOfObj(Dg);
    l:=Length(xDg);
    list:=[];
    for k in [1..(l/2)] do
        b1:=xDg[2*k-1][1];
        b2:=xDg[2*k-1][2];
        xmon:=[[b1,Spid(b2)],1];          
        mon:=ObjByExtRep(Tfam,xmon);
        nmon:=ConvertToNormalFormMonomialElement(mon);
        xnmon:=ExtRepOfObj(nmon);
        lxnmon:=Length(xnmon);
        for j in [1..(lxnmon/2)] do
            if IsNotZero(xnmon[2*j]) then
                Add(list,xnmon[2*j-1]);
                Add(list,xDg[2*k]*xnmon[2*j]);
            fi;
        od;
    od;
    img:=ObjByExtRep(Tfam,list);
    img:=ConvertToNormalFormMonomialElement(img);
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"Dbardual := function in 1 variable b, returns braided coproduct on b \\in Bdual \n"); fi;
Add(QLIDefinedFunctions,["Dbardual",1]);
#
#Sbardual := Braided antipode on B
#
Sbardual:=function(g)
    local Dg, xDg, l, list, k, b1, b2, mon, img;
    Dg:=Image(D,g);
    xDg:=ExtRepOfObj(Dg);
    l:=Length(xDg);
    img:=Zero(Uq);
    for k in [1..(l/2)] do
        b1:=xDg[2*k-1][1];
        b2:=xDg[2*k-1][2];
        mon:=xDg[2*k]*((Image(S,b1))*(ProjectionOnMonomial(b2)));
        img:=img+mon;
    od;
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"Sbardual := function in 1 variable b, returns braided antipode on b \\in Bdual \n"); fi;
Add(QLIDefinedFunctions,["Sbardual",1]);
#
#Braidingdual
#
Braidingdual:=function(b,c)
    local Db, xDb, l, list, k, b1, b2, xmon, mon, nmon, xnmon, lxnmon, j, img;
    Db:=Image(D,b);
    xDb:=ExtRepOfObj(Db);
    l:=Length(xDb);
    list:=[];
    for k in [1..(l/2)] do
        b1:=xDb[2*k-1][1];
        b2:=xDb[2*k-1][2];
        xmon:=[[b1,Raction(c,ProjectionOnMonomial(b2))],1];
        mon:=ObjByExtRep(Tfam,xmon);
        nmon:=ConvertToNormalFormMonomialElement(mon);
        xnmon:=ExtRepOfObj(nmon);
        lxnmon:=Length(xnmon);
        for j in [1..(lxnmon/2)] do
            if IsNotZero(xnmon[2*j]) then
                Add(list,xnmon[2*j-1]);
                Add(list,xDb[2*k]*xnmon[2*j]);
            fi;
        od;
    od;
    img:=ObjByExtRep(Tfam,list);
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"Braidingdual := function in 2 variables, b,c, returns braiding on b,c \\in Bdual \n"); fi;
Add(QLIDefinedFunctions,["Braidingdual",2]);
#
#Dbar := Braided coproduct on B
#
idSp:=function(g)
    local Dg, xDg, l, img, k, g1, g2, c, mon;
    Dg:=Image(D,g);
    xDg:=ExtRepOfObj(Dg);
    l:=Length(xDg);
    img:=Zero(Uq);
    for k in [1..(l/2)] do
        g1:=xDg[2*k-1][1];
        g2:=xDg[2*k-1][2];
        c:=xDg[2*k];
        mon:=c*(g1*(Image(S,ProjectionOnMonomial(g2))));
        img:=img+mon;
    od;
    return img;
end;
#
Dbar:=function(g)
    local Dg, xDg, l, list, k, b1, b2, xmon, mon, nmon, xnmon, lxnmon, j, img;
    if IsZero(g) then
        return 0;
    else
        Dg:=Image(D,g);
        xDg:=ExtRepOfObj(Dg);
        l:=Length(xDg);
        img:=0*Tensor(I,I);
        #list:=[];
        for k in [1..(l/2)] do
            b1:=xDg[2*k-1][1];
            b2:=xDg[2*k-1][2];
            xmon:=xDg[2*k]*Tensor(idSp(b1),b2);
            #mon:=ObjByExtRep(Tfam,xmon);
            nmon:=ConvertToNormalFormMonomialElement(xmon);
            #xnmon:=ExtRepOfObj(nmon);
            #lxnmon:=Length(xnmon);
            #for j in [1..(lxnmon/2)] do
            #    if IsNotZero(xnmon[2*j]) then
            #        Add(list,xnmon[2*j-1]);
            #        Add(list,xDg[2*k]*xnmon[2*j]);
            #    fi;
            #od;
            img:=img+nmon;
        od;
        #img:=ObjByExtRep(Tfam,list);
        img:=ConvertToNormalFormMonomialElement(img);
        return img;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"Dbar := function in 1 variable b, returns braided coproduct on b \\in B \n"); fi;
Add(QLIDefinedFunctions,["Dbar",1]);
#
#Sbar := Braided antipode on B
#
Sbar:=function(g)
    local Dg, xDg, l, list, k, b1, b2, mon, img;
    Dg:=Image(D,g);
    xDg:=ExtRepOfObj(Dg);
    l:=Length(xDg);
    img:=Zero(Uq);
    for k in [1..(l/2)] do
        b1:=xDg[2*k-1][1];
        b2:=xDg[2*k-1][2];
        mon:=xDg[2*k]*((ProjectionOnMonomial(b1))*(Image(S,b2)));
        img:=img+mon;
    od;
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"Sbar := function in 1 variable b, returns braided antipode on b \\in B \n"); fi;
Add(QLIDefinedFunctions,["Sbar",1]);
#
#Braiding
#
Braiding:=function(b,c)
    local Db, xDb, l, list, k, b1, b2, xmon, mon, nmon, xnmon, lxnmon, j, img, nimg;
    Db:=Image(D,b);
    xDb:=ExtRepOfObj(Db);
    img:=0*Tensor(I,I);
    l:=Length(xDb);
    #list:=[];
    for k in [1..(l/2)] do
        b1:=xDb[2*k-1][1];
        b2:=xDb[2*k-1][2];
        mon:=xDb[2*k]*Tensor(Laction(ProjectionOnMonomial(b1),c),b2);
        #mon:=ObjByExtRep(Tfam,xmon);
        nmon:=ConvertToNormalFormMonomialElement(mon);
        #xnmon:=ExtRepOfObj(nmon);
        #lxnmon:=Length(xnmon);
        #for j in [1..(lxnmon/2)] do
        #    if IsNotZero(xnmon[2*j]) then
        #        Add(list,xnmon[2*j-1]);
        #        Add(list,xDb[2*k]*xnmon[2*j]);
        #    fi;
        #od;
        img:=img+nmon;
    od;
    #img:=ObjByExtRep(Tfam,list);
    nimg:=ConvertToNormalFormMonomialElement(img);
    return nimg;
end;
if LogToFileOn then AppendTo(LogFile,"Braiding := function in 2 variables, b,c, returns braiding on b,c \\in B \n"); fi;
Add(QLIDefinedFunctions,["Braiding",2]);
#
#Flip := Tensor product flip map
#
Flip:=function(g)
    local xg, l, list, k, g1, g2, c, img;
    xg:=ExtRepOfObj(g);
    l:=Length(xg);
    list:=[];
    for k in [1..(l/2)] do
        g1:=xg[2*k-1][1];
        g2:=xg[2*k-1][2];
        c:=xg[2*k];
        Add(list,[g2,g1]);
        Add(list,c);
    od;
    img:=ObjByExtRep(Tfam,list);
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"Flip := function in 1 variable m, returns tensor product flip on g \n"); fi;
Add(QLIDefinedFunctions,["Flip",1]);
#
#IsCoCommutativeOnElt
#
IsCoCommutativeOnElt:=function(map,elt)
    if IsFunction(map) then
        if (map(elt)=Flip(map(elt))) then
            return true;
        else
            return false;
        fi;
    else
        if (Image(map,elt)=Flip(Image(map,elt))) then
            return true;
        else
            return false;
        fi;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"IsCoCommutativeOnElt := function in 2 variables map, elt, returns true if map is cocommutative on elt, \n   i.e. map(elt)=Flip(map(elt)) \n"); fi;
Add(QLIDefinedFunctions,["IsCoCommutativeOnElt",2]);
#
#IsCoCommutativeOnList
#
IsCoCommutativeOnList:=function(map,list,fulllist)
    local l, k, imglist, imgtruelist, truelist, alltrue;
    l:=Length(list);
    imglist:=[];
    imgtruelist:=[];
    truelist:=[];
    for k in [1..l] do
        Add(imglist,[list[k],IsCoCommutativeOnElt(map,list[k])]);
        Add(imgtruelist,IsCoCommutativeOnElt(map,list[k]));
        Add(truelist,true);
    od;
    if (imgtruelist=truelist) then
        alltrue:=true;
    else
        alltrue:=false;
    fi;
    if fulllist then
        return [alltrue,imglist];
    else
        return alltrue;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"IsCoCommutativeOnList := function in 3 variables, map, list, fulllist=true/false \n"); fi;
Add(QLIDefinedFunctions,["IsCoCommutativeOnList",3]);
#
#IsSignChangeOnElt
#
IsSignChangeOnElt:=function(map,elt)
    if IsFunction(map) then
        if (map(elt)=(-1)*(elt)) then
            return true;
        else
            return false;
        fi;
    else
        if (Image(map,elt)=(-1)*(elt)) then
            return true;
        else
            return false;
        fi;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"IsSignChangeOnElt := function in 2 variables map, elt, returns true if map is multiplication by -1"); fi;
Add(QLIDefinedFunctions,["IsSignChangeOnElt",2]);
#
#IsSignChangeOnList
#
IsSignChangeOnList:=function(map,list,fulllist)
    local l, k, imglist, imgtruelist, truelist, alltrue;
    l:=Length(list);
    imglist:=[];
    imgtruelist:=[];
    truelist:=[];
    for k in [1..l] do
        Add(imglist,[list[k],IsSignChangeOnElt(map,list[k])]);
        Add(imgtruelist,IsSignChangeOnElt(map,list[k]));
        Add(truelist,true);
    od;
    if (imgtruelist=truelist) then
        alltrue:=true;
    else
        alltrue:=false;
    fi;
    if fulllist then
        return [alltrue,imglist];
    else
        return alltrue;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"IsSignChangeOnList := function in 3 variables, map, list, fulllist=true/false \n"); fi;
Add(QLIDefinedFunctions,["IsSignChangeOnList",3]);
#
#IsPrimitiveOnElt
#
IsPrimitiveOnElt:=function(map,elt)
    if IsFunction(map) then
        if (map(elt)=Tensor(I,elt)+Tensor(elt,I)) then
            return true;
        else
            return [false,map(elt)];
#            return false;
        fi;
    else
        if (Image(map,elt)=Tensor(I,elt)+Tensor(elt,I)) then
            return true;
        else
            return [false,Image(map,elt)];
#            return false;
        fi;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"IsPrimitiveOnElt := function in 2 variables map, elt, returns true if map is primitive, i.e. map(x)=1 \tensor x + x\tensor 1"); fi;
Add(QLIDefinedFunctions,["IsPrimitiveOnElt",2]);
#
#IsPrimitiveOnList
#
IsPrimitiveOnList:=function(map,list,fulllist)
    local l, k, imglist, imgtruelist, truelist, alltrue;
    l:=Length(list);
    imglist:=[];
    imgtruelist:=[];
    truelist:=[];
    for k in [1..l] do
        Add(imglist,[list[k],IsPrimitiveOnElt(map,list[k])]);
        Add(imgtruelist,IsPrimitiveOnElt(map,list[k]));
        Add(truelist,true);
    od;
    if (imgtruelist=truelist) then
        alltrue:=true;
    else
        alltrue:=false;
    fi;
    if fulllist then
        return [alltrue,imglist];
    else
        return alltrue;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"IsPrimitiveOnList := function in 3 variables, map, list, fulllist=true/false \n"); fi;
Add(QLIDefinedFunctions,["IsPrimitiveOnList",3]);
#
#CODE FOR GENERATORS OF B
#
# A. Get list of simple generators Fi for all i \in I
#  - read through PositiveRootsInConvexOrder, looking for height 1 roots
#
#Height:
#
Height:=function(list)
    local sum, i;
    sum:=0;
    for i in [1..(Length(list))] do
        sum:=sum+list[i];
    od;
    return sum;
end;
if LogToFileOn then AppendTo(LogFile,"Height := function in 1 variable j, returns height of a list \n"); fi;
Add(QLIDefinedFunctions,["Height",1]);
#
#  - keep track of place in pos. rt. list
#  - identify non-zero entry for each ht 1 root
#
#SimpleRoots:= list of simple roots, their position in the convex
#order and their position in the list ordering of simples ([1,0,...,0]
#first, etc.)
#
SimpleRoots:=[];
for j in [1..(roots)] do
    if (Height(PositiveRootsList[j])=1) then
        Add(SimpleRoots,[PositiveRootsList[j],j,Position(PositiveRootsList[j],1)]);
    fi;
od;
Add(QLIDefinedVariables,["SimpleRoots",SimpleRoots]);
#    
#  - this is Fi or Ei - pick out of G using place from
#     root list
#
#SimplePosGenerators:= list of simple generators for positive part
#
#SimpleNegGenerators:= list of simple generators for negative part
#
SimplePosGenerators:=[];
for i in [1..(rank)] do
    Add(SimplePosGenerators,Gplus[(SimpleRoots[i][2])]);
od;
Add(QLIDefinedVariables,["SimplePosGenerators",SimplePosGenerators]);
#
SimpleNegGenerators:=[];
for i in [1..(rank)] do
    Add(SimpleNegGenerators,Gminus[(SimpleRoots[i][2])]);
od;
Add(QLIDefinedVariables,["SimpleNegGenerators",SimpleNegGenerators]);
#
# B1. Get list of simple generators Ei and Fi for deleted nodes
SimpleBGens:=SimpleNegGenerators{deletion};
SimpleBdualGens:=SimplePosGenerators{deletion};
# B2. Get list of simple generators for Uq(J) (Ei and Fi) 
AllSimpleIndices:=[1..(rank)];
SimpleIndicesInJ:=ShallowCopy(AllSimpleIndices);
SubtractSet(SimpleIndicesInJ,deletion);
Add(QLIDefinedVariables,["SimpleIndicesInJ",SimpleIndicesInJ]);
SimpleUqJminusGens:=SimpleNegGenerators{SimpleIndicesInJ};
SimpleUqJplusGens:=SimplePosGenerators{SimpleIndicesInJ};
# C. Shift elts of list B1. to FdHd (= -S(Fd)), d \in D
BGens:=[];
for i in [1..(Length(SimpleBGens))] do
    Add(BGens,(-1)*Image(S,SimpleBGens[i]));
od;
# D. Calculate Ad(Ej,-) and Ad(Fj,-) on list C., for j \in J; add to
#    generating set
# E. Redo D. on new set until size stabilizes
repeat
    OldLengthBGens:=Length(BGens);
    for i in [1..(Length(BGens))] do
        for j in [1..(Length(SimpleIndicesInJ))] do
#            Print("Laction("); Print(SimpleUqJminusGens[j]); Print(",");
#            Print(BGens[i]); Print(")=");
#            Print(Laction(SimpleUqJminusGens[j],BGens[i])); Print("\n");
#            Print("Laction("); Print(SimpleUqJplusGens[j]); Print(",");
#            Print(BGens[i]); Print(")=");
#            Print(Laction(SimpleUqJplusGens[j],BGens[i])); Print("\n");
            if IsNotZero(Laction(SimpleUqJminusGens[j],BGens[i])) then
                Add(BGens,Laction(SimpleUqJminusGens[j],BGens[i]));
            fi;
#            if IsNotZero(Laction(SimpleUqJplusGens[j],BGens[i])) then
#                Add(BGens,Laction(SimpleUqJplusGens[j],BGens[i]));
#            fi;
        od;
    od;
    BGens:=DuplicateFreeList(BGens);
#    Print("BGens="); Print(BGens); Print("\n");
    NewLengthBGens:=Length(BGens);
#    Print("NewLengthBGens="); Print(NewLengthBGens); Print("\n");
until
    NewLengthBGens=OldLengthBGens;
Add(QLIDefinedVariables,["BGens",BGens]);
Print("BGens="); Print(BGens); Print("\n");
#
# F. Repeat for generators of Bdual NEEDS FIXING!!
#
# C*. Shift elts of list B1. to FdHd (= -S(Fd)), d \in D
#BdualGens:=[];
#for i in [1..(Length(SimpleBdualGens))] do
#    Add(BdualGens,(-1)*Image(S,SimpleBdualGens[i]));
#od;
# D*. Calculate Ad(Ej,-) and Ad(Fj,-) on list C., for j \in J; add to
#    generating set
# E*. Redo D. on new set until size stabilizes
#repeat
#    OldLengthBdualGens:=Length(BdualGens);
#    for i in [1..(Length(BdualGens))] do
#        for j in [1..(Length(SimpleIndicesInJ))] do
#            if IsNotZero(Raction(SimpleUqJminusGens[j],BdualGens[i])) then
#                Add(BdualGens,Raction(SimpleUqJminusGens[j],BdualGens[i]));
#            fi;
#            if IsNotZero(Raction(SimpleUqJplusGens[j],BdualGens[i])) then
#                Add(BdualGens,Raction(SimpleUqJplusGens[j],BdualGens[i]));
#            fi;
#        od;
#    od;
#    BdualGens:=DuplicateFreeList(BdualGens);
#    NewLengthBdualGens:=Length(BdualGens);    
#until
#  NewLengthBdualGens=OldLengthBdualGens;
#
#q-commutator function
#
QCommutator:=function(arg)
    local elt1, elt2, q, comm;
    if Length(arg)<2 then
        Error("Too few arguments for QCommutator \n");
    elif Length(arg)=2 then
        q:=_q;
    elif Length(arg)=3 then 
        q:=arg[3];
    fi;
    elt1:=arg[1];
    elt2:=arg[2];
    comm:=elt1*elt2-q*elt2*elt1;
    return comm;
end;
if LogToFileOn then AppendTo(LogFile,"QCommutator := function in 2 or 3 variables, elt1, elt2 (, q) \n"); fi;
Add(QLIDefinedFunctions,["QCommutator","2/3"]);
#
#Right-normed q-commutator for q=_q
#
RightNormedQCommutator:=function(arg)
    local l, elts, q, comm;
    l:=Length(arg);
    comm:=arg[l];
    for i in [2..l] do
        comm:=QCommutator(arg[l-i+1],comm);
    od;
    return comm;
end;      
if LogToFileOn then AppendTo(LogFile,"RightNormedQCommutator := function in n variables, elt1, ...,  eltn \n"); fi;
Add(QLIDefinedFunctions,["RightNormedQCommutator","arbitrary"]);
#
#B := Subalgebra of Uq generated by BGens
#
B:=Subalgebra(Uq,BGens);
if LogToFileOn then AppendTo(LogFile,"B := <Subalgebra of Uq with idTpoD(b)=1 \\tensor b > \n   "); fi;
if LogToFileOn then AppendTo(LogFile,B); AppendTo(LogFile,"\n"); fi;
Add(QLIDefinedVariables,["B",B]);
#
#IsInB
IsInB:=function(elt)
    if (idTpoD(elt)=Tensor(elt,I)) then
        return true;
    else
        return false;
    fi;
end;
if LogToFileOn then AppendTo(LogFile,"IsInB := function in 1 variable elt, returns true if elt satisfies idTpoD(elt)=elt \tensor 1"); fi;
Add(QLIDefinedFunctions,["IsInB",1]);
#
#Bdual := Subalgebra of Uq generated by BdualGens
#
#Bdual:=Subalgebra(Uq,BdualGens);
#if LogToFileOn then AppendTo(LogFile,"Bdual := <Subalgebra of Uq with pTidD(b)=b \\tensor 1 > \n   "); fi;
#if LogToFileOn then AppendTo(LogFile,Bdual); AppendTo(LogFile,"\n"); fi;
#Add(QLIDefinedVariables,["Bdual",Bdual]);
#
#DbarGlist := list of images under Dbardual of generators of Bdual
#
DbarGlist:=[];
for i in [1..(Length(BGens))] do
    Add(DbarGlist,Dbar(BGens[i]));
od;
Add(QLIDefinedVariables,["DbarGlist",DbarGlist]);
#
#DbardualGlist := list of images under Dbardual of generators of B
#
#DbardualGlist:=[];
#for i in [1..Length(BdualGens)] do
#    Add(DbardualGlist,Dbardual(BdualGens[i]));
#od;
#Add(QLIDefinedVariables,["DbardualGlist",DbardualGlist]);
#
#SbarGlist := list of images under Sbar of generators of B
#
SbarGlist:=[];
for i in [1..Length(BGens)] do
    Add(SbarGlist,Sbar(BGens[i]));
od;
Add(QLIDefinedVariables,["SbarGlist",SbarGlist]);
#
#SbardualGlist := list of images under Sbardual of generators of B
#
#SbardualGlist:=[];
#for i in [1..Length(BdualGens)] do
#    Add(SbardualGlist,Sbardual(BdualGens[i]));
#od;
#Add(QLIDefinedVariables,["SbardualGlist",SbardualGlist]);
#
#Degree2Elements - set of pairwise products of elements in a
#generating set
#
#use function Tuples
#
Degree2Elements:=function(gens)
    local pairs, i, res;
    pairs:=Tuples(gens,2);
    res:=[];
    for i in [1..(Length(pairs))] do
        Add(res,pairs[i][1]*pairs[i][2]);
    od;
    return res;
end;
if LogToFileOn then AppendTo(LogFile,"Degree2Elements := function in 1 variable gens, returns set of pairs of products of elements of gens, i.e. degree 2 elements"); fi;
Add(QLIDefinedFunctions,["Degree2Elements",1]);
#
#Add(QLIDefinedVariables,["Test for braided primitive on basis of B2",IsPrimitiveOnList(Dbar,Degree2Elements(BGens),true)]);
#
#DeletionGensLactionSet:=[];
#for d in deletion do
#    for i in [1..(Length(BGens))] do
#        Add(DeletionGensLactionSet,Laction(SimpleNegGenerators[d],BGens[i]));
#    od;
#od;
#Add(QLIDefinedVariables,["DeletionGensLactionSet",DeletionGensLactionSet]);
#Add(QLIDefinedVariables,["Test for braided primitive on DeletionGensLactionSet",IsPrimitiveOnList(Dbar,DeletionGensLactionSet,true)]);
#
#ProductMap := map from H tensor H to H using *
#
ProductMap:=function(tensor)
    local xtensor, l, i, img;
    xtensor:=ExtRepOfObj(tensor);
    l:=Length(xtensor)/2;
    img:=Zero(Uq);
    for i in [1..l] do
        img:=img+xtensor[2*i]*xtensor[2*i-1][1]*xtensor[2*i-1][2];
    od;
    return img;
end;
if LogToFileOn then AppendTo(LogFile,"ProductMap := function in 1 variables tensor, returns image of product map on tensor \n"); fi;
Add(QLIDefinedFunctions,["ProductMap",1]);
#
#BrAd := Braided adjoint action of B on itself
#
BrAd:=function(h,b)
    local Dbarh, xDbarh, l, k, h1, h2, scalar, mon, img;
    if IsZero(h) then
        return Zero(Uq);
    else    
        Dbarh:=Dbar(h);
        xDbarh:=ExtRepOfObj(Dbarh);
        l:=Length(xDbarh);
        img:=Zero(Uq);
        for k in [1..(l/2)] do
            h1:=xDbarh[2*k-1][1];
            h2:=xDbarh[2*k-1][2];
            scalar:=xDbarh[2*k];
            mon:=h1*ProductMap(Braiding(Sbar(h2),b));
            img:=img+scalar*mon;
        od;
        return img;
    fi;  
end;
if LogToFileOn then AppendTo(LogFile,"BrAd := function in 2 variables h,b, returns braided adjoint action h \\laction b \n"); fi;
Add(QLIDefinedFunctions,["BrAd",2]);
#
DeletionGensBrAdSet:=[];
for d in [1..(Length(SimpleBGens))] do
    for i in [1..(Length(BGens))] do
        Add(DeletionGensBrAdSet,BrAd((-1)*Image(S,SimpleBGens[d]),BGens[i]));
    od;
od;
Add(QLIDefinedVariables,["DeletionGensBrAdSet",DeletionGensBrAdSet]);
#
#Stop logging if necessary
#
if LogToFileOn then
    AppendTo(LogFile,"QLIDefinedVariables: \n");
    AppendTo(LogFile,QLIDefinedVariables);
    AppendTo(LogFile,"\n");
    LogTo();
fi;
quit;

#OLD CODE
#
#Hwt := monomial in U0 of same weight as given monomial in Uminus
#
#Hwt:=function(m)
#    local xm, xmon, i, xmonk, hwtmon, k, hwt, img;
#    xm:=ExtRepOfObj(m);
#    xmon:=xm[1];
#    i:=PositionProperty(xmon,IsNotInteger);
#    if i=fail then
#        i:=Length(xmon)+1;
#    fi;
#    xmonk:=xmon{[1..(i-1)]};
#    hwtmon:=[];
#    for k in [1..(Length(xmonk)/2)] do
#        hwtmon[2*k-1]:=[xmonk[2*k-1]+roots,xmonk[2*k]];
#        hwtmon[2*k]:=0;
#    od;
#    hwt:=[hwtmon,1];
#    img:=ObjByExtRep(Uqfam,hwt);
#    return img;
#end;
#if LogToFileOn then AppendTo(LogFile,"Hwt := function in 1 variable m, given Fgamma returns H(wt(gamma)) \n");
#Add(QLIDefinedFunctions,["Hwt",1]);
#
#HwtShift := product of Fgamma with H(wt(gamma)) - obtained from S(F_i)
#
#HwtShift:=function(m)
#    local xm, xhwtm, sxm1, sxhwtm1, hwtshift, img;
#    xm:=ExtRepOfObj(m);
#    xhwtm:=ExtRepOfObj(Hwt(m));
#    sxm1:=ShallowCopy(xm[1]);
#    sxhwtm1:=ShallowCopy(xhwtm[1]);
#    hwtshift:=[];
#    Append(sxm1,sxhwtm1);
#    hwtshift[1]:=sxm1;
#    hwtshift[2]:=xm[2]*xhwtm[2];
#    img:=ObjByExtRep(Uqfam,hwtshift);
#    return img;
#end;
#if LogToFileOn then AppendTo(LogFile,"HwtShift := function in 1 variable m, given Fgamma returns Fgamma*H(wt(gamma)) \n");
#Add(QLIDefinedFunctions,["HwtShift",1]);
#
#Hwtdual := monomial in U0 of same weight as given monomial in Uplus
#
#Hwtdual:=function(m)
#    local xm, xmon, i, xmonk, hwtmon, k, hwt, img;
#    xm:=ExtRepOfObj(m);
#    xmon:=xm[1];
#    i:=PositionProperty(xmon,IsNotInteger);
#    if i=fail then
#        i:=Length(xmon)+1;
#    fi;
#    xmonk:=xmon{[1..(i-1)]};
#    hwtmon:=[];
#    for k in [1..(Length(xmonk)/2)] do
#        hwtmon[2*k-1]:=[xmonk[2*k-1]-roots+rank,xmonk[2*k]];
#        hwtmon[2*k]:=0;
#    od;
#    hwt:=[hwtmon,1];
#    img:=ObjByExtRep(Uqfam,hwt);
#    return img;
#end;
#if LogToFileOn then AppendTo(LogFile,"Hwtdual := function in 1 variable m, given Egamma returns H(wt(gamma)) \n");
#Add(QLIDefinedFunctions,["Hwtdual",1]);
#
#HwtdualShift := product of Egamma with H(wt(gamma))
#
#HwtdualShift:=function(m)
#    local xm, xhwtm, sxm1, sxhwtm1, hwtshift, img;
#    xm:=ExtRepOfObj(m);
#    xhwtm:=ExtRepOfObj(Hwtdual(m));
#    sxm1:=ShallowCopy(xm[1]);
#    sxhwtm1:=ShallowCopy(xhwtm[1]);
#    hwtshift:=[];
#    Append(sxm1,sxhwtm1);
#    hwtshift[1]:=sxm1;
#    hwtshift[2]:=xm[2]*xhwtm[2];
#    img:=ObjByExtRep(Uqfam,hwtshift);
#    return img;
#end;
#if LogToFileOn then AppendTo(LogFile,"HwtdualShift := function in 1 variable m, given Egamma returns Egamma*H(wt(gamma)) \n");
#Add(QLIDefinedFunctions,["HwtdualShift",1]);
#
#sG : list of generators shifted by H(i)
#
#sG:=[];
#for i in [1..roots] do
#    Add(sG,(-1)*Image(S,G[i]));
#od;
#for i in [(roots+1)..(2*rank+roots)] do
#    Add(sG,G[i]);
#od;
#for i in [(2*rank+roots+1)..(Length(G))] do
#    Add(sG,(-1)*Image(S,G[i]));
#od;
#Add(QLIDefinedVariables,["sG",sG]);
#
#POMlist: list of output of ProjectionOnMonomial for generators
#
#POMlist:=[];
#for i in [1..Length(G)] do
#    Add(POMlist,ProjectionOnMonomial(G[i]));
#od;
#Add(QLIDefinedVariables,["POMlist",POMlist]);
#
#pTidoDsGlist: list of output of pTidoD on shifted generators
#
#pTidoDsGlist:=[];
#for i in [1..(Length(sG))] do
#    Add(pTidoDsGlist,pTidoD(sG[i]));
#od;
#Add(QLIDefinedVariables,["pTidoDsGlist",pTidoDsGlist]);
#
#idTpoDGlist: list of output of idTpoD on generators
#
#idTpoDGlist:=[];
#for i in [1..(Length(G))] do
#    Add(idTpoDGlist,idTpoD(G[i]));
#od;
#Add(QLIDefinedVariables,["idTpoDGlist",idTpoDGlist]);
#
#idTpoDsGlist: list of output of idTpoD on shifted generators
#
#idTpoDsGlist:=[];
#for i in [1..(Length(sG))] do
#    Add(idTpoDsGlist,idTpoD(sG[i]));
#od;
#Add(QLIDefinedVariables,["idTpoDsGlist",idTpoDsGlist]);
#
#GB: sublist of idTpoDsGlist with idTpoD(b)=b\tensor 1
#
#GB:=[];
#for i in [1..(Length(sG))] do
#    t1:=idTpoDsGlist[i];
#    t2:=Tensor(sG[i],I);
#    if t1=t2 then
#        Add(GB,sG[i]);
#    fi;
#od;
#Add(QLIDefinedVariables,["GB",GB]);
#
#GBdual: sublist of pTidoDGlist with pTidoD(b)=b\tensor 1
#
#GBdual:=[];
#for i in [1..(Length(sG))] do
#    t1:=pTidoDsGlist[i];
#    t2:=Tensor(I,sG[i]);
#    if t1=t2 then
#        Add(GBdual,sG[i]);
#    fi;
#od;
#Add(QLIDefinedVariables,["GBdual",GBdual]);
