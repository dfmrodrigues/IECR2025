SETS
I         Operation units /O1*O30/
K         Fresh Water Sources /W1*W7/
C         Process Contaminants          /C1*C6/
ACTOP(I)  Active operations
ACTWS(K)  Active water sources
ACTCN(C)  Active contaminants
FML(I)    Operations with fixed mass load
FFO(I)    Operations with fixed flowrate
;

ALIAS(I,IL);

SCALAR    WHATM     What Model                    /8/;
SCALAR    NWATS     Number of water sources
SCALAR    LBOUND    Lower Bound from relaxation problem
SCALAR    UBOUND    Upper bound from original problem
SCALAR    OPTGAP    Optimality gap (%);

PARAMETER
CINMAX(I,C)         Maximum Inlet Concentration in Operation I of Contaminant C (ppm)
COUTMAX(I,C)        Maximum Outlet Concentration in Operation I of Contaminant C (ppm)
PFIN(I)   Inlet flowrate to fixed flowrate operation I (in th-1)
PFOUT(I)  Outlet flowrate to fixed flowrate operation I (in th-1)
FLIM(I)   Limiting Flowrate Water in Operation I (in th-1)
FMIN(I)   Minimum flowrate in operation I (th-1)
FMAX(I)   Maximum flowrate in operation I (th-1)
COFW(K,C) Concentration of Contaminant C on FreshWater K
ACTIVE(I,IL)        Active operations
MLFC(I,C) Mass to remove for operation I contaminant C
CINMIN(I,C)         Lower bound on inlet concentration operation I contaminant C
COUTMIN(I,C)        Lower bound on outlet concentration operation I contaminant C
FOOMIN(I,IL)        Minimum flowrate from fixed load operation I to operation IL
FOOMAX(I,IL)        Maximum flowrate from fixed load operation I to operation IL
FTSMIN(I) Minimum flowrate from fixed load unit I to treatment system
FTSMAX(I) Maximum flowrate from fixed load unit I to treatment system
PRICE(k)  Price of water source K
;

NWATS=2;
PRICE(k)=1;

Table CINMAX(i, c)
            C1  C2      
    o1      0   30      
    o2      50  75      
    o3      50  20      
    o4      400 40
    o5      20  55
    o6      100 0
    o7      200 60


Table COUTMAX(i, c)
            C1  C2      
    o1      100 80      
    o2      100 150     
    o3      800 200     
    o4      800 70
    o5      50  80
    o6      150 45          
    o7      250 200

Table COFW(k, c)
            C1  C2  
    w1      0   25
    w2      50  0;  


Parameters
FLIM(i) Limiting Flowrate Water in Operation i (in th-1)
          /   o1  20 , o2  100 , o3  40, o4 10/ ; 


Parameters
PFIN(i) Parameter for inlet streams (in th-1) 
          /  o5  50, O6 80, o7 70    /  ;

Parameters
PFOUT(i) Parameter for inlet streams (in th-1) 
          /  o5  50, o6 70, o7 60   /  ;

$ontext
Table Serial(t, i) All processing sequences
                    o1     o2     o3     o4
          s1        1      2      3      4
          s2        1      2      4      3
          s3        1      3      2      4
          s4        1      3      4      2
          s5        1      4      2      3
          s6        1      4      3      2
          s7        2      1      3      4
          s8        2      1      4      3
          s9        2      3      1      4
          s10       2      3      4      1
          s11       2      4      1      3
          s12       2      4      3      1
          s13       3      1      2      4
          s14       3      1      4      2
          s15       3      2      1      4
          s16       3      2      4      1
          s17       3      4      1      2
          s18       3      4      2      1
          s19       4      1      2      3
          s20       4      1      3      2
          s21       4      2      1      3
          s22       4      2      3      1
          s23       4      3      1      2
          s24       4      3      2      1;

$offtext
Table ACTIVE(i, il)
    o1  o2  o3  o4  o5  o6  o7
o1  1   1   0   0   0   0   0
o2  0   1   0   0   1   1   1
o3  0   0   1   0   0   0   0
o4  0   0   1   1   0   0   1
o5  1   1   1   1   1   1   1
o6  0   0   1   1   0   1   1
o7  0   0   1   1   0   0   1
;

ACTOP(I)=yes$(SMAX(C,COUTMAX(I,C)) GT 0);
ACTWS(K)=yes$(ord(K) LE NWATS);
ACTCN(C)=yes$(SMAX(I$(ACTOP(I)),COUTMAX(I,C)) GT 0);
FML(I)=yes$(FLIM(I) GT 0);
FFO(I)=yes$(PFIN(I) GT 0 or PFOUT(I) GT 0);
MLFC(I,C) = FLIM(I)*(COUTMAX(I,C)-CINMAX(I,C));
CINMIN(I,C)$(FML(I)) = SMIN(K$(ACTWS(K)), COFW(K,C));
COUTMIN(I,C)$(FML(I)) = SMIN(K$(ACTWS(K)), COFW(K,C))+MLFC(I,C)/FLIM(I);
FOOMIN(FML,ACTOP)=0;
FOOMAX(FML,IL)$(ACTOP(IL))=MIN(FLIM(FML), FLIM(IL)$(FML(IL))+PFIN(IL)$(FFO(IL)));
FTSMIN(FML)=0;
FTSMAX(FML)=FLIM(FML);
FMIN(FML)=SUM(ACTOP,FOOMIN(FML,ACTOP))+FTSMIN(FML);
FMAX(FML)=MIN(FLIM(FML),SUM(ACTOP,FOOMAX(FML,ACTOP))+FTSMAX(FML));

Display ACTOP,ACTWS,ACTCN,FML,FFO,MLFC,FOOMAX,COUTMIN,COUTMAX;

POSITIVE VARIABLES
FFW(K,I)  Flowrate From Fresh Water K to Operation I
FIO(I)    Flowrate Inlet Operation I
FTS(I)    Flowrate From Operation I to Treatment Systems
FOO(I,IL) Flowrate from Operation I to operation IL
CIN(I,C)  Inlet Concentration of Contaminant C to Operation I
COUT(I,C) Outlet Concentration of Contaminant C to Operation I

VARIABLES
OBJ       Variable of the objective function;

EQUATIONS
OBJ_NLP   Objective function for NLP (minimization of total flow through treatment units)
NLP_1(I)  Flow balance over mixer at unit I
NLP_2(I,C)          Mass balance over mixer in unit I contaminant C for fixed load operations
NLP_3(I,C)          Maximum inlet concentration constraint for fixed flowrate I for contaminant C
NLP_4(I,C)          Mass balance in inlet and outlet operation unit I for contaminant C
NLP_5(I)  Flow balance over splitter at operation unit I
NLP_6(I,IL)  Sparsity constraint between operation units I and IL

;

OBJ_NLP.. OBJ=e=Sum((K,I)$(ACTOP(I) and ACTWS(K)), FFW(K,I)*PRICE(K));
NLP_1(I)$(ACTOP(I))..         FIO(i)$(FML(i))+PFIN(i)$(FFO(i))=e=Sum(k$(ACTWS(k)), FFW(k,i)) + Sum(IL$(ACTOP(IL) AND ACTIVE(IL,I) GT 0), FOO(IL,I))  ;
NLP_2(I,C)$(FML(I) and ACTCN(C))..      FIO(i)*CIN(i,c)=e=Sum(k$(ACTWS(k)), FFW(k,i)*COFW(k,c)) + Sum(IL$(ACTOP(IL) AND ACTIVE(IL,I) GT 0), FOO(IL,I)*(COUT(IL,c)$(FML(IL))+COUTMAX(IL,c)$(FFO(IL))))  ;
NLP_3(I,C)$(FFO(I) and ACTCN(C))..      PFIN(i)*CINMAX(i,c)=g=Sum(k$(ACTWS(k)), FFW(k, i)*COFW(k,c)) + Sum(IL$(ACTOP(IL) AND ACTIVE(IL,I) GT 0), FOO(IL,I)*(COUT(IL,c)$(FML(IL))+COUTMAX(IL,c)$(FFO(IL))))  ;
NLP_4(I,C)$(FML(I) and ACTCN(C))..      MLFC(i,c)=e=FIO(i)*(COUT(i,c) - CIN(i,c))  ;
NLP_5(I)$(ACTOP(I))..         FIO(i)$(FML(i))+PFOUT(i)$(FFO(i))=e=FTS(i) + Sum(IL$(ACTOP(IL) AND ACTIVE(I,IL) GT 0), FOO(I,IL));
NLP_6(I,IL)$(ACTOP(I) and ACTOP(IL) and ACTIVE(I,IL) EQ 0).. FOO(I,IL)=e=0;


CIN.up(I,C)$(ACTOP(I) and ACTCN(C)) = CINMAX(I,C);
CIN.lo(I,C)$(ACTOP(I) and ACTCN(C)) = CINMIN(I,C);
COUT.up(I,C)$(ACTOP(I) and ACTCN(C)) = COUTMAX(I,C);
COUT.lo(I,C)$(ACTOP(I) and ACTCN(C)) = COUTMIN(I,C);
FOO.up(I,IL)$(FML(I) and ACTOP(IL)) = FOOMAX(I,IL);
FTS.up(i)$(FML(I)) = FTSMAX(I);
FIO.up(I)$(FML(I)) = FLIM(I);
FFW.up(K,I)$(ACTWS(K) and FML(I)) = 10000;

OPTION optcr=1E-6;
OPTION limrow=1000;
OPTION limcol=1000;
OPTION Solprint=Off;
OPTION iterlim=2000000000;
OPTION decimals=6;
OPTION threads=0;
OPTION NLP=CONOPT;
OPTION QCP=GloMIQO;
OPTION MIP=CPLEX;
OPTION reslim=300;

MODEL WUNNLP using /OBJ_NLP,NLP_1,NLP_2,NLP_3,NLP_4,NLP_5,NLP_6/;

if(WHATM EQ 6,
OPTION NLP=BARON;
);
if(WHATM EQ 8,
OPTION QCP=GUROBI;
WUNNLP.optfile=2;
);
if(WHATM LE 6,
SOLVE WUNNLP using NLP minimizing OBJ;
          if(WHATM EQ 6,LBOUND=WUNNLP.objest;);
UBOUND=WUNNLP.objval;
OPTGAP=ABS((UBOUND-LBOUND)/LBOUND)*100;
Display OBJ.l,FFW.l,FIO.l,FOO.l,FTS.l,CIN.l,COUT.l,UBOUND,LBOUND,OPTGAP;
);
if(WHATM GT 6 and WHATM LE 8,
SOLVE WUNNLP using QCP minimizing OBJ;
LBOUND=WUNNLP.objest;
UBOUND=WUNNLP.objval;
OPTGAP=ABS((UBOUND-LBOUND)/LBOUND)*100;
Display OBJ.l,FFW.l,FIO.l,FOO.l,FTS.l,CIN.l,COUT.l,UBOUND,LBOUND,OPTGAP;
);

display NWATS,CINMAX,COUTMAX,COFW,FLIM,PFIN,PFOUT;
