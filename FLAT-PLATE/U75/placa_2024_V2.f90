	 !************************************************************************
 !   TRIDIMENSIONAL CARTESIANO E CILINDRICO COM SIMPLE E TDMA
 !************************************************************************
PROGRAM NUCLEO 
 !-------------------------------------------------------------------------
IMPLICIT DOUBLE PRECISION (A-H,O-Z)     
LOGICAL LSTOP     
COMMON/CNTL/LSTOP 
real :: start_time , end_time
 !-------------------------------------------------------------------------
CALL OPENFILES
CALL SETUP0
CALL GRID 

CALL START
CALL SETUP1
PRINT*,"INICIOU A SIMULACAO  ! ! !" 
DO WHILE(.NOT.LSTOP)     
        CALL DENSE  
        CALL BOUND
        CALL OUTPUT
        CALL SETUP2  
        CALL CALCULA_GAMT
ENDDO

 CALL PRINT  !calcula pressão e linhas de corrente (no 2d), em f(i,j,k,3)
CALL GRAVA_CAMPOS1D !GRAVA O PERFIL 1D

CALL PRINTEND !FAZ AS ORNAMENTAÇÕES

CALL TECVEL_2D
    
CALL GERMAL
CALL CLOSEFILES
!CALL BEEPQQ(1000,500)
!STOP

END PROGRAM 
!*************************************************************************
 
 SUBROUTINE roots
 !-------------------------------------------------------------------------
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

COMMON /PROP_REF/G,VISCON,CP_AR,COND_AR,  SIG_K,SIGED
COMMON/CONSTKE/C1,C2,CMU,CMU4,CAPPA,ELOG,F1,F2,CD,CTRANS,USTAR,C3,WSTAR,CTE0,AKSTAR,ERROK,ERROC,PWR,PWR_C
COMMON/cte_roots/utau,up,ywall, utau_0

   do kk=1,100
     utau_0=utau
     utau =  dabs(up) / ( 1./cappa*LOG(ELOG*RHOCON*utau*ywall/VISCON)     )
     IF( dabs((utau-utau_0)/utau) .LE.1.D-5 ) THEN
        RETURN
     ELSEIF(KK.EQ.100) THEN
        UTAU=dsqrt(up*viscon/(rhocon*ywall))  !obtido fazendo u+=y+
        print*,'i,j,k=',i,j,k,'  utau=', utau
     ENDIF
  enddo
END

 !*************************************************************************

 SUBROUTINE SPALDING
 !-------------------------------------------------------------------------
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

COMMON /PROP_REF/G,VISCON,CP_AR,COND_AR,  SIG_K,SIGED
COMMON/CONSTKE/C1,C2,CMU,CMU4,CAPPA,ELOG,F1,F2,CD,CTRANS,USTAR,C3,WSTAR,CTE0,AKSTAR,ERROK,ERROC,PWR,PWR_C

COMMON/cte_roots/ utau,up,ywall, utau_0 , ax, uplus, afx, flx, A


A=0.1108
do kk=1,25
utau_0=utau
yplus=rhocon*utau*ywall/viscon;
!uplus=up/utau;

ax=cappa*uplus;
! print*,'uplus,yplus,ywall,up, utau', uplus,yplus,ywall,up, utau

afx= ax/(cappa*A) +exp(ax) -1. -ax -ax**2./2. - ax**3./6. -ax**4./24. -yplus/A ;
flx=1/(cappa*A) +exp(ax) -1. - ax -ax**2./2. -ax**3./5. -1./A*(rhocon*ywall*cappa*up/viscon)*(-1./ax**2.) ;
ax=ax-afx/flx  !metodo de newton

 uplus=ax/cappa;
 utau=up/uplus
 yplus=rhocon*utau*ywall/viscon;
! print*,'pos: uplus,utau,yplus,ax', uplus,utau,yplus,ax

     if(abs(utau-utau_0)/abs(utau) .lt. 1.D-3 ) then
     !    read(*,*)
         return
     endif

     if(kk .eq. 25 ) then
  !      print*,'não convergiu: utau antigo=', utau
  !      print*,'ax=',ax, 'fx=',afx, 'flx=', flx
        UTAU=dsqrt(up*viscon/(rhocon*ywall)) !CAMADA VISCOSA
     endif
  enddo


ENDSUBROUTINE

!*--------------- USER DEFINIDA PELO USUÁRIO ----------------------*   
!*************************************************************************
RECURSIVE SUBROUTINE USER  
!*************************************************************************
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)         
LOGICAL  LSOLVE,LPRINT,LBLK,LSTOP,LPBC  

COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&
YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

COMMON/CNTL/LSTOP
COMMON/SORC/SMAX,SSUM  
COMMON/COEF/FLOW,DIFF,ACOF 
COMMON/BC/FLOWIN
COMMON/AR4/TOL,TOL_T,TOL_K,TOL_E,TOL_C

COMMON /PROP_REF/G,VISCON,CP_AR,COND_AR,  SIG_K,SIGED

COMMON/CONSTKE/C1,C2,CMU,CMU4,CAPPA,ELOG,F1,F2,CD,CTRANS,USTAR,C3,WSTAR,CTE0,AKSTAR,ERROK,ERROC,PWR,PWR_C

COMMON/CONST_MOD/U_MED, RUG_SOLO,A_INTENSITY
COMMON/CONST_MOD2/ fac0, turb_visc_ratio,ICK
COMMON /CONC/xdeg,ydeg,ixdeg,ixdeg2,jydeg,ixp,jyp,ixp2,i1,i4,i6,i10,iuref,juref

COMMON/cte_roots/ utau,up,ywall, utau_0 , ax, uplus, afx, flx, A
COMMON/AR4/ AKV(NI,2)

COMMON/PBC/LPBC(10) !PERIODIC BOUNDARY CONDITION: TRUE OR FALSE
COMMON/CONVERG_NF/ER_NF(10),ER(10)
COMMON/CLONAR_OUTPUT_INPUT/  IU2_L2

DIMENSION GEN(NI,NJ,NK), GAMT(NI,NJ,NK)
DIMENSION U(NI,NJ,NK),V(NI,NJ,NK),W(NI,NJ,NK),PC(NI,NJ,NK)
DIMENSION T(NI,NJ,NK) ,C(NI,NJ,NK),AKE(NI,NJ,NK),DIS(NI,NJ,NK)

DIMENSION xcf(100), cf(100)
EQUIVALENCE(F(1,1,1,1),U(1,1,1)),(F(1,1,1,2),V(1,1,1)),&
(F(1,1,1,3),W(1,1,1)),(F(1,1,1,4),PC(1,1,1))
EQUIVALENCE (F(1,1,1,5),T(1,1,1)),(F(1,1,1,6),AKE(1,1,1)),&
 (F(1,1,1,7),DIS(1,1,1)),(F(1,1,1,8),C(1,1,1)),&
 (F(1,1,1,9),GAMT(1,1,1))
!-------------------------------------------------------------------------
ENTRY OPENFILES
       
        OPEN(19,FILE='XY.plt')               !TECVEL_ANIM
       OPEN(28,file='profiles_INTERPOLADOS.plt',STATUS= 'UNKNOWN' )
        OPEN(29,file='profiles_ini_meio_fim.plt',STATUS= 'UNKNOWN' )
        OPEN(120,file='campos.out',STATUS= 'UNKNOWN' )
        OPEN(121,file='u_uref.plt',STATUS= 'UNKNOWN' )  
        OPEN(122,file='skin_coef.plt',STATUS= 'UNKNOWN' ) 
        OPEN(123,file='yplus.plt',STATUS= 'UNKNOWN' ) 
        OPEN(131,file='u.plt',STATUS= 'UNKNOWN' )  
        OPEN(139,file='k_profilesy.plt',STATUS= 'UNKNOWN' ) 
        OPEN(140,file='eps_profilesy.plt',STATUS= 'UNKNOWN' ) 	
        OPEN(141,file='mut.plt',STATUS= 'UNKNOWN' )  
        OPEN(142,file='gam_X.plt',STATUS= 'UNKNOWN' )
        OPEN(150,file='lei_da_parede.plt',STATUS= 'UNKNOWN' )
        OPEN(151,file='tau.plt',STATUS= 'UNKNOWN' )
	OPEN(159,FILE='MALHA_XZ.plt')               !TECVEL_ANIM
        OPEN(160,FILE='MALHA_YZ.plt')               !TECVEL_ANIM
         OPEN(161,FILE='informa.txt')               !TECVEL_ANIM   
RETURN
!-------------------------------------------------------------------------
ENTRY CLOSEFILES
       
        CLOSE(19)
              CLOSE(28)
        CLOSE(29)
        CLOSE(120)	
        CLOSE(121)
        CLOSE(122)	
        CLOSE(123)
        CLOSE(131)
        CLOSE(139)
        CLOSE(140)
        CLOSE(141)
        CLOSE(142)
        CLOSE(150)
        CLOSE(150)
        CLOSE(159)
        CLOSE(160)
        CLOSE(161)
RETURN

!--------------------------------------------------------------------------
ENTRY SETUP0
!   INICIALIZAÇÃO DAS VARIÁVEIS (ANTIGO DATA)
DO IK=1,10
        LSOLVE(IK)=.FALSE.
        LPRINT(IK)=.FALSE.
        LBLK(IK)=.FALSE.
        RELAX(IK)=1.0D0
        NTIMES(IK)=1
        LPBC(IK)=.FALSE. 
ENDDO

DO IK=11,13
        LPRINT(IK)=.FALSE.
        RELAX(IK)=1.D0
ENDDO

        LSTOP=.FALSE.
        NFMAX=10
        NP=11
        NRHO=12
        NGAM=13
        MODE=1
        LAST=2
        ITER=0
        TIME=0.D0
        IPREF=1
        JPREF=1
        KPREF=1
        DT=1.D10  !PARA O PERMANENTE
        RHOCON=1.D0
           
RETURN 
!--------------------------------------------------------------------------
!*****************ENTRY-GRID********************* user do problema do escoamento entre blocos (cc repetitivas)
ENTRY GRID
MODE=1
LSOLVE(1) = .TRUE. !U
LSOLVE(2) = .TRUE. !V
!LSOLVE(3) = .TRUE. !W
LSOLVE(4) = .TRUE. !PC
!LSOLVE(5)=.TRUE.   !T    
     
LSOLVE(6)=.TRUE.   !AKE       !PARA K  
LSOLVE(7)=.TRUE.   !DIS        !PARA EPSILON 
       LPBC(6)=.TRUE.
       LPBC(7)=.TRUE.
LSOLVE(8) = .TRUE. !UTAU

LBLK(1)=.TRUE.
LBLK(2)=.TRUE.
LBLK(3)=.TRUE.
LBLK(4)=.TRUE.

LBLK(8)=.TRUE.

RELAX(1) = .25D0
RELAX(2) = .25D0
RELAX(3) = .465D0
!RELAX(4) = 1.0D0 !NUNCA SE DEVE SUBRELAXAR ESTA NF
RELAX(5) = .758D0 
RELAX(6) = .25D0
RELAX(7) = .25D0
RELAX(8) =0.85D0 
RELAX(9) = 0.250D0 !USADO PARA RELAXAR A VISCOSIDADE TURBULENTA EM GAMT
RELAX(11)= .365D0
DT=1.0d10
TOL=5.D-5
TOL_T=1.d-25
            TOL_K = 1.D-5
            TOL_E = 1.D-5
            TOL_C = 1.D-7 !valor de erro relativo certo para concentr. 10-7 

LAST=10000
FAC0=0.60   !0.4

 IU2_L2=0  !ESTÁ PROGRAMADO PARA FAZER ATÉ I=3, NA OUTPUT

XL=2.  !(xdeg + 100.*ydeg)    !(xdeg + 50.*ydeg)
YL= 0.127 

ZL=1.D0 !* 0.045D0

L1=200

M1=40 !30
N1=3  !6  !50  O numero minimo de pontos é 5, para percorrer os loopings k,j,i e k,i,j
!apos a malha ser criada, n1 será 5 pontos...
PRINT*,'PRECISA ITERAR COM 10-6, OU MAIS PARA ATINGIR BOA PRECISÃO!!!!!'
READ(*,*)
WRITE(25,fmt="(E12.6,3X, E12.6,3X, E12.6,3X, E12.6,3X, E12.6,1X,I8)")TOL,TOL_T,TOL_K,TOL_E,TOL_C,LAST
WRITE(25,fmt="(A32)")"TOL,TOL_T,TOL_K,TOL_E,TOL_C,LAST"
 CLOSE(25) 
iter_concentr=0
RETURN

!*********************************************
ENTRY START    

! --------------------------------------------------------------------------
!   CONSTANTES DO MODELO K-EPSILON:

            F1= 1.D0
            F2= 1.D0
            CMU=1.
            CD=1.

            
            C1=1.0 !0.92
            C2=1. !2.72d0   !1.92D0  !SEM EMPUXO, C2=1,5
            FATORC3=1.d0 

            
            SIG_K=1.  !0.91
            SIGED=0.15 !0.15 !1.30D0
            CAPPA= 0.4D0
            ELOG= 8.342D0
            CTRANS= 11.63D0
            
   ! --------------------------------------------------------------------------
!   OUTRAS CONSTANTES:
             G= 9.8D0
             SMALL = 1.D-10
             CMU4=1. !CMU**0.25D0

            PWR=4.D0  !EXPOENTE PARA PERFIS DE K-EPSILON
            PWR_C=4.D0  !EXPOENTE PARA PERFIS DE K-EPSILON
            ERROK=10**(-PWR)
            ERROC=10**(-PWR_C)
!   CÁLCULOS INICIAIS:

        !RHOCON= 1.12992126d0       !MASSA ESPECÍFICA CONSTANTE (BOUSSINESQ)
        VISCON=1.d-5        !VISCOSIDADE DO FLUIDO
        RUG_SOLO=2.5d-6
    
        ! --------------------------------------------------------------------------
        
                
!   DETERMINAÇÃO DA VELOCIDADE DE FRICÇÃO:
!       2ª FORMULAÇÃO:
   U_MED =7.5   !VELOCIDADE MEDIDA
!   Reh=61600   !30800  !12300
   RHOCON= 1. !(Reh*viscon)/(U_MED*(YL/2))
   A_INTENSITY= 0.05 ! TROCADO PARA 0.03 APOS ALGUMAS ITERAÇÕES
   AKSTAR= 3./2.*(A_INTENSITY*U_MED)**2.          !USTAR**2./CMU**.5  !0.2025  !
   print*,'AKSTAR=',AKSTAR
  read(*,*)
   CTE0=cmu*RHOCON*AKSTAR !*.8
   Reh=rhocon*U_MED*(YL/2)/viscon

PRINT*,'cte0=',  CTE0,'AKSTAR=',AKSTAR,'Reh=',Reh
write(161,2022) 'cte0=',  CTE0,'AKSTAR=',AKSTAR,'Reh=',Reh,'U_MED=',U_MED
2022   FORMAT(A6,1PE10.2, A7,1PE10.2, A5,1PE10.2, A6,1PE10.2)
read(*,*)

      
call ugrid
call setup1 

PRINT*,'USAR CAMPOS ANTIGOS DE U,V,AKE,DIS,GAMT ? 1=SIM, 0=NÃO'
READ(*,*) IIC

IF(IIC.EQ.1) THEN

   CALL LE_CAMPOS
   V =0.

ELSE
turb_visc_ratio=100.   !50. !mut/mul=10


!PERFIL DE U ACIMA DO DEGRAU
K=2
HM=0.127/2.
DO J=1,M1
                DO I=1,L1
                           if( (y(j) ).le.YL/2.) then
 if(U_MED.EQ.3.)  then    
  U(i,J,K)= 1.02*U_MED*  ( y(j)/HM)**(0.17)
 elseif(U_MED.EQ.7.5) then     
  U(i,J,K)= 1.00*U_MED*  ( y(j)/HM)**(0.10)
 elseif(U_MED.LE.15.) then   
    U(i,J,K)= 1.02*U_MED*   (y(j)/HM)**(0.11)
 endif
  elseif( (YL-y(j)).le.YL/2.) then

 if(U_MED.EQ.3.) then 
 U(i,J,K)=1.02 *U_MED *( (YL-y(j)) /HM)**(0.17)
 elseif(U_MED.EQ.7.5) then  
 U(i,J,K)=1.00 *U_MED *( (YL-y(j)) /HM)**(0.10)
 elseif(U_MED.EQ.15.) then 
  U(i,J,K)=1.02 *U_MED *( (YL-y(j)) /HM)**(0.11)
 endif
                            else
                                  U(i,J,K)=U_MED
                           endif

             IF ( (J.EQ.1).OR.(J.EQ.M1) )       U(i,J,K)=0.

                ENDDO
 print*,'y(j)=',y(j), 'U(L1,j,2)=',U(L1,j,2) 
                V(I,J,K)=0.0D0
                W(I,J,K)=0.0D0
ENDDO

print*,'y=0.02; u=', 1.0198*U_MED*  ( (0.02 ) /HM)**(0.1724)

print*,'y=1.7795E-2; u=', 1.0198*U_MED*  ( 1.7795E-2 /HM)**(0.1724) 

 DO J=1,M1
   PRINT*, 'J,  U(2,J,2)',  J,  U(2,J,2)
ENDDO

read(*,*)

JF=INT(M1/4)

JM=INT(M1/2)+1
DO J=2,JM
                DO I=1,L1
                     AKE(I,J,K) = AKSTAR !akstar*(5.93d-2*( 0.5*YL/y(jF) )**.5 +3.62D-1 *(1.-y(jF)/(0.5*YL) ))
                     DIS(I,J,K)=   akstar**1.5/(cappa*y(j))  !  akstar**1.5/(cappa*y(jF)) *(2.59d-1*( 0.5*YL/y(jF) )**.5 + 1.34d-1 )
                     gamt(I,J,K)  =  rhocon*akstar* AKE(I,J,K) / DIS(I,J,K)
                 ENDDO
ENDDO

!--------------------------------------------------


JJ=2
DO J =  M2 , JM , -1
    DO I=1,L1
                     AKE(I,J,K) = AKE(I,JJ,K)
                     DIS(I,J,K) = DIS(I,JJ,K)
                     gamt(I,J,K)  =  gamt(I,JJ,K)
    ENDDO
    JJ=JJ+1
ENDDO

PRINT*,'JM=',JM

                 DO I=1,L1
                      AKE(I,1,2) = AKE(I,2,2)   ;      AKE(I,M1,2) = AKE(I,M2,2)
                      DIS(I,1,2) = DIS(I,2,2)   ;      DIS(I,M1,2) = DIS(I,M2,2)
                      gamt(I,1,2) = gamt(I,2,2)   ;    gamt(I,M1,2) = gamt(I,M2,2)
                 ENDDO

ENDIF  

 DO J=1,M1
   PRINT*, J,  AKE(2,J,2),   DIS(2,J,2)  ,    gamt(2,J,2)
ENDDO


READ(*,*)
!CC PARA U
FLOW_OUT=(YL)*U_MED
FLOW_IN=0.0

    DO K=2,N2
        DO J=2,M2
                    FLOWIN=FLOWIN + RHOCON*U(2,J,k)*YCV(J)*ZCV(K)
        ENDDO
    ENDDO

       !CC PARA PARA SEMPRE E PARA TODAS AS NFS
       DO J=1,M1    
            DO I=1,L1
              GAM(I,J,1)=0.D0
              GAM(I,J,N1)=0.D0 
            ENDDO             
        ENDDO

! --------------------------------------------------------------------------
   
RETURN
!*****************FIM: ENTRY-GRID*********************


ENTRY DENSE


RETURN

!*****************ENTRY-BOUND*********************
ENTRY BOUND



   ANANU=DIS(3,3,2)
   ANAN_AKE=AKE(3,3,2)
  IF ( (isnan(ANANU)).or. (isnan(ANAN_AKE)) )then
   LSTOP=.TRUE.
   PRINT*,'iter=',iter, 'K-E IS NAN'
   print*,ANANU, ANAN_AKE
   stop
 ENDIF

RETURN
!*****************FIM: ENTRY-BOUND*********************


ENTRY OUTPUT
IF(MOD(ITER,550).EQ.0) THEN
!IF(  (MAX(ER(5),ER(6)).LT.100.*TOL_K) ) THEN
IF(  (MAX(ER(5),ER(6)).LT.100.*TOL_K).AND.(IU2_L2.le.4) ) THEN
IU2_L2=IU2_L2+1

 PRINT*,'******************PASSOU PERFIL DA SAIDA PARA A ENTRADA !!****************************************'

 DO j=1,M1
   U(2,j,2)= U(L2,j,2)
   GAMT(1,j,2)= GAMT(L2,j,2)
  ENDDO


ENDIF
ENDIF

RETURN

!*****************ENTRY PRINTEND*********************

ENTRY  PRINTEND

!call CALCULA_GAMT


!NA ENTRADA E NA SAIDA
             K=2
                    DO  J=2,M2
                          DIS(1,J,K)=DIS(2,J,K)  !cc periodic 
                          DIS(L1,J,K)=DIS(L2,J,K)  !cc periodic

                          AKE(1,J,K) = AKE(2,J,K)  !cc periodic
                          AKE(L1,J,K)=AKE(L2,J,K)  !cc periodic
                    ENDDO
 !Nas paredes              
              K=2
               DO  i=1,L1
                          DIS(i,1,K)=DIS(i,2,K)  !cc periodic 
                          DIS(i,M1,K)=DIS(i,M2,K)  !cc periodic

                          AKE(i,1,K) = AKE(i,2,K)  !cc periodic
                          AKE(i,M1,K)=AKE(i,M2,K)  !cc periodic
               ENDDO              
               

!/////////////Passando gamt para gam

               DO  i=2,L2
                    DO  J=2,M2
                          gam(i,J,2)=gamt(i,J,2)  !cc periodic 
                    ENDDO
               ENDDO

!/////// PRECISA CORRIGIR GAMT PARA CALCULAR CF NA TECPLOT

!walls
       DO I=1,L1
          J=1
          GAM(I,J,2)=GAMT(I,J,2) 
          
          J=M1
          GAM(I,J,2)=GAMT(I,J,2) 
       ENDDO


!///////////////////////////            
RETURN        
        !FIM DA ORNAMENTAÇÃO 

!*****************ENTRY-GAMSOR*********************
ENTRY GAMSOR


IF(LSOLVE(NF)) THEN
DO K=2,N2
	DO J=2,M2    
		DO I=2,L2     
			CON(I,J,K)=0.D0  
			AP(I,J,K)= 0.D0 
	    ENDDO
	ENDDO   
ENDDO
ENDIF
!**************************
 IF (nf.eq.4) RETURN !NF=4*
!**************************
ick=1
IF ((NF.EQ.1).AND.LSOLVE(1) ) THEN 
        DO K=2,N2   !CALCULAMOS PRIMEIRO GAM EM I=2 PARA REPASSAR PARA I=1    
                DO J=1, M1
                        DO I=1,L1
                              GAM(I,J,K)=GAMT(I,J,K)
                              RHO(I,J,K)=RHOCON  
                        END DO
                END DO
        END DO



 
    ibc=1  !usa formulação que mantem vazão da saida igual a da entrada...
      if(ibc.eq.1) then          
               FLOWINL2=0.D0
                     DO K=2,N2   
                        DO J=2,M2
                            FLOWINL2=FLOWINL2+RHOCON*DMAX1(U(L2,J,K),0.D0)*YCV(J)*ZCV(K)       !DABS(U(L2,J))*YCV(J)
                        ENDDO
                    ENDDO    
                        FATOR=(FLOWIN+1.D-10)/ (FLOWINL2+1.D-20)        !PARA EVITAR DIVISÃO POR ZERO
!                        CONST=(FLOWIN-FLOWINL2)/(M2-1) 
                           !PARA EVITAR DIVISÃO POR ZERO
                             
                   DO K=2,N2
                        DO J=2,M2
                            U(L1,J,K)=U(L2,J,K)*FATOR      !FORMULAÇÃO SEM RECIRCULAÇÃO NA SAIDA
!                            U(L1,J,K)=DMAX1(U(L2,J,K),0.D0)*FATOR    !ELIMINA TERMOS NEGATIVOS, QUE SIGNIFICAM REFLUXO
!                            U(L1,J,K)=U(L2,J,K) + CONST     !USANDO A FORMULAÇÃO QUE PERMITE RECIRCULAÇÃO NA SAIDA
                    ENDDO
                  ENDDO
    else
                   DO K=2,N2
                        DO J=2,M2
                            gam(L1,J,K)=0.d0      !FORMULAÇÃO SEM RECIRCULAÇÃO NA SAIDA
  			    U(L1,J,K)=U(L2,J,K)
                    ENDDO
                  ENDDO
     endif





!no topo
K=2
    j=M2  
 ywall=0.5*ycv(j)  ! 
            DO I=2,L2
                          up=0.5*dabs(U(I,J,K)+U(I+1,J,K) )
if(iter.le.10) then
  utau=cappa*up
ELSE
 utau=AKV(I,2)
endif

!if((i.eq.100).and.(mod(iter,100).eq.0)) print*,'topo iter=',iter,'utau=',utau
CALL  SPALDING !ROOTS
 AKV(I,1)=utau

 AMUT_WALL=rhocon * utau**2. *YWALL / (  up + 1.D-15 )
 YPLUS=RHOCON*utau*ywall/VISCON
 if(YPLUS.lt.CTRANS) then
    AMUT_WALL=VISCON
 elseif(YPLUS.lt.30) then
    AMUT_WALL=VISCON+(-viscon)/(30-CTRANS) * (YPLUS-CTRANS) + AMUT_WALL/(30-CTRANS)*(YPLUS-CTRANS)
 else
   AMUT_WALL=DMAX1(VISCON,AMUT_WALL)
 endif
                           GAM(I,J+1,2)=0.D0
                           GAMT(I,J+1,k)=AMUT_WALL
!                           AP(I,J,2)=- AMUT_WALL / YWALL *1./YCV(J)  !VOLUME/AREA=1./YCV(J)
!if((i.eq.100).and.(mod(iter,100).eq.0)) print*,'topo iter=',iter,'utau=',utau,'MUT=', AMUT_WALL,'y+=', YPLUS
            ENDDO

      DO I=2,L2
         AMUT_WALL= (XCVI(I)*GAMt(I,1,K)+XCVIP(I-1)*GAMt(I-1,1,K))/XCVS(I)
         AP(I,J,2)=- AMUT_WALL / YWALL *1./YCV(J)  !VOLUME/AREA=1./YCV(J)
     ENDDO


!NA BASE -/*******************************************************************

K=2
    j=2  
     ywall=0.5*ycv(j)  ! 
            DO I=2,L2
                          up=0.5*dabs(U(I,J,K)+U(I+1,J,K) )
if(iter.le.10) then
  utau=cappa*up
ELSE
 utau=AKV(I,2)
endif

                          up=0.5*dabs(U(I,J,K)+U(I+1,J,K) )
if((i.eq.L2).and.(mod(iter,50).eq.0))   PRINT*,'utau_0=',utau,'up=',up, 'ul2=',U(l2,2,2)
CALL SPALDING !ROOTS
 AKV(I,2)=utau

 YPLUS=RHOCON*utau*ywall/VISCON
 UPLUS=1./cappa*LOG(ELOG*YPLUS)

 ! AMUT_WALL= VISCON*YPLUS/UPLUS       !rhocon * utau**2. *YWALL / (  up + 1.D-15 )
   AMUT_WALL=rhocon * utau**2. *YWALL / (  up + 1.D-15 )
   if((i.eq.L2).and.(mod(iter,50).eq.0))   PRINT*,'AMUT_WALL, YPLUS',AMUT_WALL, YPLUS ,'UTAU=',UTAU
    if((i.eq.L2).and.(mod(iter,50).eq.0))    print*,' AKV(I,2) , utau', AKV(I,2), utau

 if(YPLUS.lt.CTRANS) then
    AMUT_WALL=VISCON
    UPLUS=YPLUS
 elseif(YPLUS.lt.30) then
    AMUT_WALL=VISCON+(-viscon)/(30-CTRANS) * (YPLUS-CTRANS) + AMUT_WALL/(30-CTRANS)*(YPLUS-CTRANS)
 else
   AMUT_WALL=DMAX1(VISCON,AMUT_WALL)
 endif
                           GAM(I,J-1,2)=0.D0
                           GAMT(I,J-1,k)=AMUT_WALL
if((i.eq.L2).and.(mod(iter,50).eq.0))  print*,'base SAIDA iter=',iter,'utau=',utau,'MUT=', AMUT_WALL,'y+=', YPLUS,'UPLUS',UPLUS
if((i.eq.L2).and.(mod(iter,50).eq.0))  print*,' AKV(I,2) , utau', AKV(I,2), utau
            ENDDO

    DO I=3,L2
         AMUT_WALL= (XCVI(I)*GAMt(I,1,K)+XCVIP(I-1)*GAMt(I-1,1,K))/XCVS(I)
         AP(I,J,2)=- AMUT_WALL / YWALL *1./YCV(J)  !VOLUME/AREA=1./YCV(J)
      !   print*,'(XCVI(I)+XCVIP(I-1))/XCVS(I)= ', (XCVI(I)+XCVIP(I-1))/XCVS(I)
     ENDDO


ENDIF

!read(*,*)
!////////////////////////VELOCIDADE V /////////////////////////////////////        
IF( (NF.EQ.2).AND.LSOLVE(2) ) THEN 

   if(ibc.ne.1) then
!VAI CORRIGIR GAM DEVIDO A CC USANDO EM NF=1 ACIMA
                I=L1
                   DO K=2,N2
                        DO J=2,M2
                           GAM(I,J,K)=GAMT(I,J,K)
                        ENDDO
                  ENDDO 
    endif 


!VAI CORRIGIR GAM  ACIMA e abaixo, devido a nf=1
                   K=2
                        DO i=2,L2
                           j=1
                           GAM(I,J,K)=GAMT(I,J,K)

                           j=M1
                           GAM(I,J,K)=GAMT(I,J,K)
                        ENDDO
    
END IF

!*************************************

IF((NF.EQ.3).AND.LSOLVE(3) )THEN  
!nada a fazer
ENDIF

!/////////////////////////////////////////////////

IF ( (NF.EQ.6).AND.LSOLVE(6) ) THEN  !


K=2
    DO I=2,L2
           DO J=2,M2
             dUdx=( u(i+1,j,k) - u(i,j,k) ) / xcv(i)  !invariáveis
             dVdy=( v(i,j+1,k) - v(i,j,k) ) / ycv(j)  !
!baseado no livro do japones
dds=0.5d0* ( u(i+1,j,k) + u(i,j,k) - u(i+1,j-1,k) - u(i,j-1,k) )/(Y(J) - Y(J-1)) !diferença regressiva
fds=0.5d0* ( u(i+1,j+1,k) + u(i,j+1,k) - u(i+1,j,k) - u(i,j,k) )/(Y(J+1) - Y(J)) !diferença progressiva

!gam na face norte
    AFN=(Y(J+1)-YV(J+1))/YDIF(J+1);
    GMN=( (1.-AFN)/GAMT(I,J,K) + AFN/GAMT(I,J+1,K)    )**-1.
 !gam na face sul
    AFS=(Y(J)-YV(J))/YDIF(J);
    GMS=( (1.-AFS)/GAMT(I,J-1,K) + AFS/GAMT(I,J,K)    )**-1.  
 
   PK=1./(2*GAMT(I,J,K)) * ( (GMN*FDS)**2. + (GMS*DDS)**2. )
  dUdy= (PK/GAMT(I,J,K) )**0.5

!--------------------------------
!em x
dds=0.5d0* ( v(i,j+1,k)   + v(i,j,k) -   v(i-1,j+1,k) - v(i-1,j,k) )/(x(i) - x(i-1)) !diferença regressiva
fds=0.5d0* ( v(i+1,j+1,k) + v(i+1,j,k) - v(i,j+1,k) -   v(i,j,k) )/(  x(i+1) - x(i)) !diferença progressiva

!gam na face norte
    AFE=(X(I+1)-XU(I+1))/XDIF(I+1);
    GME=( (1.-AFE)/GAMT(I,J,K) + AFE/GAMT(I+1,J,K)    )**-1.
 !gam na face sul
    AFW=(X(I)-XU(I))/XDIF(I);
    GMW=( (1.-AFW)/GAMT(I-1,J,K) + AFW/GAMT(I,J,K)    )**-1.  

 ! calculo de dudu
   PK=1./(2*GAMT(I,J,K)) * ( (GME*FDS)**2. + (GMW*DDS)**2. )
  dvdx= (PK/GAMT(I,J,K) )**0.5


!//////////////////                                
             GER2D =2.d0*(dUdx**2.D0 + dVdy**2.D0) +(dVdx + dUdy)**2.D0 !- 2.D0/3.D0*(dUdx + dVdy + dWdz)
!GER2D =2.d0*(dUdx**2.D0 + dVdy**2.D0) +(dVdx + dUdy)**2.D0 - 2.D0/3.D0*(dUdx + dVdy )
            GEN(I,J,k)=GER2D
    ENDDO
  ENDDO

ENDIF
! --------------------------------------------------------------------------
!   ENERGIA CINÉTICA TURBULENTA - K-EQUATION:
IF ((NF.EQ.6).AND.LSOLVE(6) ) THEN
            
!************************* MODELO K-EPSILOM ********************************
              
                DO K=2,N2
                        DO J=1,M1
                                DO I=1,L1
                                RHO(I,J,K)=RHOCON   
                                GAM(I,J,K)=GAMT(I,J,K)/SIG_K
                                ENDDO
                        ENDDO
                ENDDO
            
                  DO K=2,N2
                        DO I=2,L2
                                DO J=2,M2  
                                   !COM O TERMO (K/KSTAR) MULTIPLICANDO
                                   AP(I,J,k)= -    RHOCON**2.D0*cmu*AKE(I,J,k)/(GAMT(I,J,k)+1.D-20)  !ORIGINAL
                                    !SEM O TERMO (K/KSTAR) MULTIPLICANDO
                                 !   AP(I,J,k)= -RHOCON**2.D0*cmu*AKSTAR/(GAMT(I,J,k)+1.D-20)  !darci
 
                                    CON(I,J,k)= GAMT(I,J,k)*GEN(I,J,k)  !+ AKSTAR/(CAPPA*YL/2

                                    !IF( (J.EQ.2) .OR. (J.EQ.M2) ) THEN
                    !                   AP(I,J,k)= 0.  !PARA O MODELO K-E SIMPLIFICADO ELIMINAMOS ESTES TERMOS
                     !                  CON(I,J,k)= 0.  !NOS PRIMEIROS VOLUMES INTERNOS ... pK=RHO*EPS
                                    ! ENDIF
                                    IF( (J.EQ.2)  ) THEN
                                        AP(I,J,k)= -1.D20  !PARA O MODELO K-E SIMPLIFICADO ELIMINAMOS ESTES TERMOS
                                      CON(I,J,k)= 1.D20 *(AKV(I,1)**2. ) !* GAM(I,J,K)/GAMT(I,J-1,K)
                                   !    CON(I,J,k)= 1.D20 *GAMT(I,J-1,K) * DIS(I,J,K) / (RHCON*AKV(I,1)**2. +1.E-10) !
                                    ENDIF

                                   IF( (J.EQ.M2) ) THEN
                                       AP(I,J,k)= -1.D20  !PARA O MODELO K-E SIMPLIFICADO ELIMINAMOS ESTES TERMOS
                                      CON(I,J,k)= 1.D20 *(AKV(I,2)**2. ) !* GAM(I,J,K)/GAMT(I,J+1,K)
                                    !   CON(I,J,k)= 1.D20 *GAMT(I,J-1,K) * DIS(I,J,K) / (RHCON*AKV(I,1)**2. +1.E-10) !
                                    ENDIF

                                ENDDO
                        ENDDO
                  ENDDO
!        Condições de contorno:
!   Na base:
       J=2
            YWALL=YDIF(J)
              DO K=2,N2
                    DO  I=2,L2
                         GAM(I,1,K)=0.D0    !PRECISA DEIXAR,SENAO VIRA EM NAN
                         AKE(I,1,K)=AKE(I,2,K)
              !           AKE(I,2,K)=AKSTAR   !AKE(I,2,K)
 !     con(I,2,K)=1.d20 * (0.4**2. * u(i,j,k)/ydif(j) * gamt(i,j-1,k) ) /rhocon     !AKE(I,2,K)
 !      ap(I,2,K)=-1.d20
                    ENDDO
            ENDDO          
   !  No topo:
                   DO K=2,N2
                        DO  I=2,L2
                            GAM(I,M1,k)=0.D0
                  !          AKE(I,m2,k)= AKSTAR  !AKE(I,m2,k)
                             AKE(I,m1,k)= AKE(I,m2,k)
                        ENDDO
                  ENDDO  
                  

!saida
    IF(LPBC(6)) THEN
!               DO  K=2,N2
!                    DO  J=2,M2
!                          AKE(1,J,K) = AKE(2,J,K)  !cc periodic
!                          AKE(L1,J,K)=AKE(L2,J,K)  !cc periodic
!                    ENDDO
!               ENDDO 
    ELSE 
               DO  K=2,N2
                    DO  J=2,M2
                          GAM(L1,J,K)=0.D0 
                    ENDDO
               ENDDO
    ENDIF
                                            
ENDIF

! --------------------------------------------------------------------------

!   DISSIPAÇÃO DA ENERGIA CINÉTICA TURBULENTA - EPSILON-EQUATION:

IF ((NF.EQ.7).AND.LSOLVE(7) ) THEN

                DO K=2,N2
                        DO J=1,M1
                                DO I=1,L1 
                                     GAM(I,J,K)=GAMT(I,J,K)/SIGED !GAM(I,J,K)-VISCON ==VISC_TURBULENTA
                                ENDDO  !precisamos ter gam em j=1 e j=m1,...
                        ENDDO
                ENDDO



                   DO K=2,N2
                        DO I=2,L2
                                DO J=2,M2
!/sem O TERMO (K/KSTAR) MULTIPLICANDO
   CON(I,J,K)= C1*F1*RHOCON*GEN(I,J,K)*AKE(I,J,K) !original
   AP(I,J,K)= -C2*F2*RHOCON*DIS(I,J,K)/AKSTAR  !darci

!/com O TERMO (K/KSTAR) MULTIPLICANDO
!CON(I,J,K)= C1*RHOCON*cmu*GEN(I,J,K)*AKSTAR !original , sem cmu
!AP(I,J,K)= -C2*F2*RHOCON*DIS(I,J,K)/(AKE(I,J,K)+1.d-20)

                                    IF( (J.EQ.2)  ) THEN
                                        AP(I,J,k)= -1.D20  !PARA O MODELO K-E SIMPLIFICADO ELIMINAMOS ESTES TERMOS
                                      CON(I,J,k)= 1.D20 *AKV(I,1)*AKSTAR / (CAPPA*Y(J) ) !* GAM(I,J,K)/GAMT(I,J-1,K)
                                   !    CON(I,J,k)= 1.D20 *GAMT(I,J-1,K) * DIS(I,J,K) / (RHCON*AKV(I,1)**2. +1.E-10) !
                                    ENDIF

                                   IF( (J.EQ.M2) ) THEN
                                       AP(I,J,k)= -1.D20  !PARA O MODELO K-E SIMPLIFICADO ELIMINAMOS ESTES TERMOS
                                      CON(I,J,k)= 1.D20 *AKV(I,2)*AKSTAR / (CAPPA*(YL-Y(J)) )  !* GAM(I,J,K)/GAMT(I,J+1,K)
                                    !   CON(I,J,k)= 1.D20 *GAMT(I,J-1,K) * DIS(I,J,K) / (RHCON*AKV(I,1)**2. +1.E-10) !
                                    ENDIF

                                ENDDO
                        ENDDO
                 ENDDO             

!            Na base:
                    J=2
               !     YWALL=YDIF(J)
               DO K=2,N2
                    DO I=2,L2                  
                      GAM(I,1,K)=0.D0  !PRECISA DEIXAR,SENAO VIRA EM NAN
                 !     DIS(I,2,k)= AKSTAR**(3/2)/(CAPPA*YDIF(J) )  !DIS(I,2,k)
                      DIS(I,1,k)= DIS(I,2,k)
                ENDDO
               ENDDO

 !           No topo :
               J=M1
                   DO K=2,N2
                        DO  I=2,L2 
                            GAM(I,M1,k)=0.D0
                  !          DIS(I,m2,k)= AKSTAR**(3/2)/(CAPPA*YDIF(J) )    !DIS(I,m2,k)
                            DIS(I,m1,k)= DIS(I,m2,k)
                        ENDDO
                  ENDDO

                  

!saida
    IF(LPBC(7)) THEN
!               DO  K=2,N2
!                    DO  J=2,M2
!                         DIS(1,J,K)=DIS(2,J,K)  !cc periodic 
!                         DIS(L1,J,K)=DIS(L2,J,K)  !cc periodic
!                    ENDDO
!               ENDDO 
    ELSE 
               DO  K=2,N2
                    DO  J=2,M2
                          GAM(L1,J,K)=0.D0  
                    ENDDO
               ENDDO
    ENDIF
ENDIF


!****************************** Equação de lagrange
IF (NF.EQ.8) THEN 
                DO K=2,N2
                        DO J=1,M1
                                DO I=1,L1
                                RHO(I,J,K)=0.0   
                                GAM(I,J,K)=1.0 / AKE(I,J,K)
                                ENDDO
                        ENDDO
                ENDDO

                   K=2
                        DO I=2,L2       
                           F(I,1,K,NF) = AKV(I,1)  !J=2
                           F(I,M1,K,NF) = AKV(I,2)  !J=2
                        ENDDO
                        
                    DO J=1,M1
                                GAM(1,J,K)=0.0
                                GAM(L1,J,K)=0.0
                    ENDDO
                        
ENDIF




RETURN
!********************************************************
    ENTRY CALCULA_GAMT
    
IF (LSOLVE(6)) THEN
K=2                
                  DO J=2,M2
                      DO I=2,L2
                                 GAMTOLD =GAMT(I,J,K)
                                 GAMT(I,J,K)= CTE0*AKE(I,J,K)/(DIS(I,J,K)+1.d-20)
                                 GAMT(I,J,K)=RELAX(9)*GAMT(I,J,K)+(1.D0-RELAX(9))*GAMTOLD 
                                 GAMT(I,J,K)=MAX(viscon ,GAMT(I,J,K))
                            ENDDO
                        ENDDO
                                    !RELAXAÇÃO DA VISCOSIDADE
                                    
!        ACERTO DE GAMT APENAS VALIDO PARA ESTE PROBLEMA DO CUBO. PARA OUTROS CASOS, REVISAR
                   DO K=2,N2
                        DO J=2,M2
                            GAMT(1,J,K)=GAMT(2,J,K)  !cc periodic
                            GAMT(L1,J,K)=GAMT(L2,J,K)  !cc periodic
                        ENDDO
                  ENDDO

 
   ENDIF  !FIM DO SE DA GAMT


RETURN


!**********************
!--------------------------------------------------------------------------    	
ENTRY GRAVA_CAMPOS1D !PARA REPOR A TEMPERATURA EM KELVIM
 CLOSE(120)
 OPEN(120,file='campos.out',STATUS= 'UNKNOWN' )
 REWIND (120)
  I=L2
    K=2
	DO J=1,M1 
            DO I=1,L1  
              WRITE (120,120) U(I,J,K),V(I,J,K) ,AKE(I,J,K),DIS(I,J,K),GAMT(I,J,K) 
            ENDDO
	ENDDO
print*,'imprimiu campos 1D'
120	FORMAT(5E12.5)
 CLOSE(120)
RETURN 
!*****************

ENTRY LE_CAMPOS
 OPEN(120,file='campos.out',STATUS= 'UNKNOWN' )
print*,'LE_CAMPOS1D: L1,M1,N1', L1,M1,N1
REWIND (120)
       K=2
	DO J=1,M1 
            DO I=1,L1   
                READ (120,120) U(I,J,K),V(I,J,K) ,AKE(I,J,K),DIS(I,J,K),GAMT(I,J,K) 
	    ENDDO  
	END DO

	    REWIND (120)
 CLOSE(120)
RETURN
 !************************* 

END !fim da subroutina user




!FIM DA USER. INICIO DA NUCLEO ...
 
 
!***********************************************  
SUBROUTINE DIFLOW 
 !-------------------------------------------------------------------------
IMPLICIT DOUBLE PRECISION (A-H,O-Z)  

COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)
   
COMMON/COEF/FLOW,DIFF,ACOF

 !-------------------------------------------------------------------------
 !POWER LAW
        IF(FLOW.EQ.0.D0) THEN
                ACOF=DIFF
        RETURN
        ENDIF
TEMP=DIFF-DABS(FLOW)*0.1D0
        IF(TEMP.LE.0.D0) THEN
                ACOF=0.D0
        RETURN
        ELSE
                TEMP=TEMP/DIFF
                ACOF=DIFF*TEMP*TEMP*TEMP*TEMP*TEMP  
        ENDIF
END
 !*************************************************************************
SUBROUTINE SOLVE_TDMA_PERIODIC 
 !  ---------------------------------------------------------------------   
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
LOGICAL LBLK
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)  
    ! 
 !-------------------------------------------------------------------------     
COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&
YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

DIMENSION CB(NQ),DB(NQ)
 !-------------------------------------------------------------------------
ISTF=IST-1  
JSTF=JST-1  
KSTF=KST-1

N_TIMES=NTIMES(NF)
 !-------------------------------------------------------------------------

DO NT=1,N_TIMES
        IF(.NOT.LBLK(NF)) GO TO 10    
        PT(JSTF)=0.D0    !CORRECAO EM BLOCO NA DIRECAO J
        QT(JSTF)=0.D0     
DO J=JST,M2    
        BL= 0.D0     
        BLP=0.D0    
        BLM=0.D0    
        BLC=0.D0    
    DO K=KST,N2
        DO I=IST,L2 
        IM=I-1
        IP=I+1
        IF(I.EQ.IST)IM=L2
        IF(I.EQ.L2)IP=IST
          BL=BL+AP(I,J,K)-AIP(I,J,K)-AIM(I,J,K)-AKP(I,J,K)-AKM(I,J,K) 
        BLP=BLP+AJP(I,J,K)
        BLM=BLM+AJM(I,J,K)
        BLC=BLC+CON(I,J,K)+AIP(I,J,K)*F(IP,J,K,NF)+AIM(I,J,K)*F(IM,J,K,NF)+&
            AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)+&
            AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)-AP(I,J,K)*F(I,J,K,NF)
        ENDDO
   ENDDO           
        DENOM=BL-PT(J-1)*BLM    
        IF(DABS(DENOM/(BL+1.D-20)).LT.1.D-10) DENOM=1.D30  
        PT(J)=BLP/(DENOM)   
        QT(J)=(BLC+BLM*QT(J-1))/(DENOM) 
ENDDO
        BL=0.D0     
DO J=M2,2,-1
        BL=BL*PT(J)+QT(J) 
        DO K=KST,N2
         DO I=IST,L2    
          F(I,J,K,NF)=F(I,J,K,NF)+BL
         ENDDO
        ENDDO
ENDDO
 !  -----------------------------------------------------------------------
 !print*,'2' 
        PT(KSTF)=0.D0     
        QT(KSTF)=0.D0     
DO K=KST,N2      !CORRECAO EM BLOCO NA DIRECAO K
        BL= 0.D0     
        BLP=0.D0    
        BLM=0.D0    
        BLC=0.D0    
   DO J=JST,M2
        DO I=IST,L2

        IM=I-1
        IP=I+1
        IF(I.EQ.IST)IM=L2
        IF(I.EQ.L2)IP=IST  
        BL=BL+AP(I,J,K)-AIP(I,J,K)-AIM(I,J,K)-AJP(I,J,K)-AJM(I,J,K) 
        BLP=BLP+AKP(I,J,K)
        BLM=BLM+AKM(I,J,K)
        BLC=BLC+CON(I,J,K)+AIP(I,J,K)*F(IP,J,K,NF)+AIM(I,J,K)*F(IM,J,K,NF)+&
            AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)+&
            AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)-AP(I,J,K)*F(I,J,K,NF)
        ENDDO
   ENDDO   
        DENOM=BL-PT(K-1)*BLM    
        IF(DABS(DENOM/(BL+1.D-20)).LT.1.D-10) DENOM=1.D30  
        PT(K)=BLP/(DENOM)   
        QT(K)=(BLC+BLM*QT(K-1))/(DENOM) 
ENDDO
        BL=0.D0
DO KK=N2,KST,-1
        BL=BL*PT(K)+QT(K) 
        DO  J=JST,M2
           DO  I=IST,L2    
              F(I,J,K,NF)=F(I,J,K,NF)+BL
           ENDDO
       ENDDO
ENDDO

10        CONTINUE  !pula lblock
!PRINT*,'00'
!------------------------------------------------------------------TDMA VARREDURAS

IVARRER=1
IF((IVARRER.EQ.1).and.(L1.GT.3)) THEN
!PRINT*,'1'
DO  K=KST,N2
  DO  J=JST,M2
    DO I=2,L2
   ! DO I=IST,L2
      DB(I)=CON(I,J,K)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)
    ENDDO
	DENOM=AP(2,J,K)
	DB(2)=DB(2)/(DENOM+1.d-30)
	PT(2)=-AIP(L2,J,K)
	QT(2)=-AIM(2,J,K)/(DENOM+1.d-30)
	SUMA=0.D0
	SUMD=0.D0
	DO 110 I=3,L3
!	DO 110 I=IST+1,L3
	IM=I-1
	SUMA=SUMA+PT(IM)*QT(IM)
	SUMD=SUMD+DB(IM)*PT(IM)
	CB(IM)=-AIP(IM,J,K)/(DENOM+1.d-30)
	DENOM=AP(I,J,K)+AIM(I,J,K)*CB(IM)
	DB(I)=(DB(I)+AIM(I,J,K)*DB(IM))/(DENOM+1.D-30)
	PT(I)=-PT(IM)*CB(IM)
	QT(I)=QT(IM)*AIM(I,J,K)/(DENOM+1.d-30)
        110	CONTINUE

   PT(L3)=PT(L3)-AIM(L2,J,K)
   QT(L3)=QT(L3)-AIP(L3,J,K)/(DENOM+1.d-30)
   DENOM=AP(L2,J,K)-SUMA-PT(L3)*QT(L3)
   SUMD=SUMD+DB(L3)*PT(L3)
   DB(L2)=(DB(L2)-SUMD)/(DENOM+1.d-30)
  CB(L3)=0.D0
   DO II=2,L3
!   DO II=IST,L3
     I=L1-II
     DB(I)=DB(I)-CB(I)*DB(I+1)-QT(I)*DB(L2)
   ENDDO
   DO  I=2,L2
!   DO II=IST,L3
     F(I,J,K,NF)=DB(I)
   ENDDO
ENDDO
ENDDO



DO  KK=N3,KST,-1
    DO JJ=M3,JST,-1
        DO  I=2,L2
!         DO  I=IST,L2
        DB(I)=CON(I,J,K)+AJM(I,J,K)*F(I,J-1,K,NF)+AJP(I,J,K)*F(I,J+1,K,NF)+&
              AKM(I,J,K)*F(I,J,K-1,NF)+AKP(I,J,K)*F(I,J,K+1,NF)
        ENDDO
        DENOM=AP(2,J,K)
        DB(2)=DB(2)/(DENOM+1.D-30)    
        PT(2)=-AIP(L2,J,K)
        QT(2)=-AIM(2,J,K)/(DENOM+1.D-30)
        SOMA=0.D0
        SUMD=0.D0
        DO  I=3,L3
 !       DO  I=IST+1,L3
        IM=I-1
        SOMA=SOMA+PT(IM)*QT(IM)
        SUMD=SUMD+DB(IM)*PT(IM)
        CB(IM)=-AIP(IM,J,K)/(DENOM+1.D-30)
        DENOM=AP(I,J,K)+AIM(I,J,K)*CB(IM)
        DB(I)=(DB(I)+AIM(I,J,K)*DB(IM))/(DENOM+1.D-30)
        PT(I)=-PT(IM)*CB(IM)
        QT(I)=QT(IM)*AIM(I,J,K)/(DENOM+1.D-30)
        ENDDO
        
        PT(L3)=PT(L3)-AIM(L2,J,K)
        QT(L3)=QT(L3)-AIP(L3,J,K)/(DENOM+1.D-30)
        DENOM=AP(L2,J,K)-SOMA-PT(L3)*QT(L3)
        SUMD=SUMD+DB(L3)*PT(L3)
        DB(L2)=(DB(L2)-SUMD)/(DENOM+1.D-30)
        CB(L3)=0.D0
        DO  II=2,L3
!         DO  II=IST,L3
        I=L1-II
        DB(I)=DB(I)-CB(I)*DB(I+1)-QT(I)*DB(L2)         
        ENDDO
       
        DO  I=2,L2
 !       DO  I=IST,L2
          F(I,J,K,NF)=DB(I)
       ENDDO

   ENDDO
ENDDO 

ENDIF

!************************************
JVARRER=1       
IF(JVARRER.EQ.1)  THEN !VARREDURA EM J
DO K=KST,N2         ! TDMA VARREDURA  !
   DO I=IST,L2
        IM=I-1
        IP=I+1
        IF(I.EQ.IST)IM=L2
        IF(I.EQ.L2)IP=IST
        PT(JSTF)=0.D0
        QT(JSTF)=F(I,JSTF,K,NF)      
        DO J=JST,M2
        DENOM=AP(I,J,K)-PT(J-1)*AJM(I,J,K)
        PT(J)=AJP(I,J,K)/(DENOM+1.D-30)
        TEMP=CON(I,J,K)+AIP(I,J,K)*F(IP,J,K,NF)+AIM(I,J,K)*F(IM,J,K,NF)+&
             AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)
        QT(J)=(TEMP+AJM(I,J,K)*QT(J-1))/(DENOM+1.D-30) 
        ENDDO       
        DO J=M2,JST,-1
        F(I,J,K,NF)=F(I,J+1,K,NF)*PT(J)+QT(J)
       ENDDO                       
    ENDDO
ENDDO


!**4 j>>

DO K=N3,KST,-1
    DO I=L3,IST,-1
        IM=I-1
        IP=I+1
        IF(I.EQ.IST)IM=L2
        IF(I.EQ.L2)IP=IST
        PT(JSTF)=0.D0
        QT(JSTF)=F(I,JSTF,K,NF)
        DO J=JST,M2
        DENOM=AP(I,J,K)-PT(J-1)*AJM(I,J,K)
        PT(J)=AJP(I,J,K)/(DENOM+1.D-30)
        TEMP=CON(I,J,K)+AIP(I,J,K)*F(IP,J,K,NF)+AIM(I,J,K)*F(IM,J,K,NF)+&
             AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)
        QT(J)=(TEMP+AJM(I,J,K)*QT(J-1))/(DENOM+1.D-30)
        ENDDO
        DO J=M2,JST,-1
           F(I,J,K,NF)=F(I,J+1,K,NF)*PT(J)+QT(J)
       ENDDO
    ENDDO
ENDDO
ENDIF  !FIM DO  JVARRER
!**5 k <<
!print*,'5' 
!-----------------------------------------------------------------------
K_VARRER=0
IF( (K_VARRER.EQ.1).AND.N1.GT.3) THEN
DO J=JST,M2 ! TDMA VARREDURA EM K
        DO I=IST,L2   
                IM=I-1
                IP=I+1
                IF(I.EQ.IST)IM=L2
                IF(I.EQ.L2)IP=IST
                PT(KSTF)=0.D0     
                QT(KSTF)=F(I,J,KSTF,NF)  
                DO K=KST,N2   
                        DENOM=AP(I,J,K)-PT(K-1)*AKM(I,J,K)  
                        PT(K)=AKP(I,J,K)/(DENOM+1.d-30)  
                        TEMP=CON(I,J,K)+AIP(I,J,K)*F(IP,J,K,NF)+AIM(I,J,K)*F(IM,J,K,NF)+&
                             AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)
                        QT(K)=(TEMP+AKM(I,J,K)*QT(K-1))/(DENOM+1.d-30)     
                ENDDO    
                DO K=N2,KST,-1   
                        F(I,J,K,NF)=F(I,J,K+1,NF)*PT(K)+QT(K) 
                ENDDO
        ENDDO
ENDDO    
 !  ---k >>
DO J=M3,JST,-1          ! TDMA VARREDURA EM K
        DO I=L3,IST,-1
        IM=I-1
        IP=I+1
        IF(I.EQ.IST)IM=L2
        IF(I.EQ.L2)IP=IST
        PT(KSTF)=0.D0     
        QT(KSTF)=F(I,J,KSTF,NF)  
                DO K=KST,N2   
                        DENOM=AP(I,J,K)-PT(K-1)*AKM(I,J,K)  
                        PT(K)=AKP(I,J,K)/(DENOM+1.d-30)  
                        TEMP=CON(I,J,K)+AIP(I,J,K)*F(IP,J,K,NF)+AIM(I,J,K)*F(IM,J,K,NF)+&
                             AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)
                        QT(K)=(TEMP+AKM(I,J,K)*QT(K-1))/(DENOM+1.d-30)     
                ENDDO
                
                DO K=N2,KST,-1   
                        F(I,J,K,NF)=F(I,J,K+1,NF)*PT(K)+QT(K)
                ENDDO
        ENDDO
ENDDO      !FIM DAS VARREDURAS DO TDMA
ENDIF !DO KVARRER


ENDDO !FIM DO DO INICIAL PARA O NTIMES



 

RETURN   
  
END   !FIM DA SUBROUTINE SOLVE_TDMA_PERIODIC
 !*************************************************************************

!*************************************************************************
SUBROUTINE SOLVE  
 !  ---------------------------------------------------------------------   
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
LOGICAL LBLK 
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)  ! 
 !-------------------------------------------------------------------------     
COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&
YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

 !-------------------------------------------------------------------------
ISTF=IST-1  
JSTF=JST-1  
KSTF=KST-1
N_TIMES=NTIMES(NF)
 !-------------------------------------------------------------------------

DO NT=1,N_TIMES
	IF(LBLK(NF)) THEN  
		PT(ISTF)=0.D0     
		QT(ISTF)=0.D0     
		DO I=IST,L2  !CORRECAO EM BLOCO NA DIRECAO I
			BL= 0.D0     
			BLP=0.D0    
			BLM=0.D0    
			BLC=0.D0    
			DO K=KST,N2
				DO J=JST,M2   
					BL=BL+AP(I,J,K)   
					IF(J.NE.M2) BL=BL-AJP(I,J,K) 
					IF(J.NE.JST)BL=BL-AJM(I,J,K) 
					IF(K.NE.N2) BL=BL-AKP(I,J,K)  
					IF(K.NE.KST)BL=BL-AKM(I,J,K) 
					BLP=BLP+AIP(I,J,K)
					BLM=BLM+AIM(I,J,K)
			BLC=BLC+CON(I,J,K)+AIP(I,J,K)*F(I+1,J,K,NF)+AIM(I,J,K)*F(I-1,J,K,NF)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*&   
                F(I,J-1,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)-AP(I,J,K)*F(I,J,K,NF)
				ENDDO
			ENDDO  
			DENOM=BL-PT(I-1)*BLM    
			IF(DABS(DENOM/(BL+1.D-20)).LT.1.D-10) DENOM=1.D30  
			PT(I)=BLP/(DENOM+1.d-30)   
			QT(I)=(BLC+BLM*QT(I-1))/(DENOM+1.d-30) 
		ENDDO    
		BL=0.D0     
		DO I=L2,IST,-1  
			BL=BL*PT(I)+QT(I) 
			DO K=KST,N2
				DO J=JST,M2    
  					F(I,J,K,NF)=F(I,J,K,NF)+BL
				ENDDO 
			ENDDO     
		ENDDO
 !-------------------------------------------------------------------------
	PT(JSTF)=0.D0    !CORRECAO EM BLOCO NA DIRECAO J
	QT(JSTF)=0.D0     
		DO J=JST,M2    
			BL= 0.D0     
			BLP=0.D0    
			BLM=0.D0    
			BLC=0.D0    
			DO K=KST,N2
				DO I=IST,L2   
					BL=BL+AP(I,J,K)   
					IF(I.NE.L2) BL=BL-AIP(I,J,K)  
					IF(I.NE.IST)BL=BL-AIM(I,J,K) 
					IF(K.NE.N2) BL=BL-AKP(I,J,K)  
					IF(K.NE.KST)BL=BL-AKM(I,J,K) 
					BLP=BLP+AJP(I,J,K)
					BLM=BLM+AJM(I,J,K)
					BLC=BLC+CON(I,J,K)+AIP(I,J,K)*F(I+1,J,K,NF)+AIM(I,J,K)*F(I-1,J,K,NF)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*&
					F(I,J-1,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)-AP(I,J,K)*F(I,J,K,NF)
				ENDDO  
  			ENDDO    
			DENOM=BL-PT(J-1)*BLM    
			IF(DABS(DENOM/(BL+1.D-20)).LT.1.D-10) DENOM=1.D30  
			PT(J)=BLP/(DENOM+1.d-30)   
			QT(J)=(BLC+BLM*QT(J-1))/(DENOM+1.d-30) 
		ENDDO    
		BL=0.D0     
		DO J=M2,JST,-1  
			BL=BL*PT(J)+QT(J) 
				DO K=KST,N2
					DO I=IST,L2    
						F(I,J,K,NF)=F(I,J,K,NF)+BL
					ENDDO
				ENDDO
		ENDDO
 !  -----------------------------------------------------------------------
		PT(KSTF)=0.D0     
		QT(KSTF)=0.D0     
		DO K=KST,N2      !CORRECAO EM BLOCO NA DIRECAO K
			BL= 0.D0     
			BLP=0.D0    
			BLM=0.D0    
			BLC=0.D0    
			DO J=JST,M2
				DO I=IST,L2   
					BL=BL+AP(I,J,K)   
					IF(I.NE.L2) BL=BL-AIP(I,J,K)  
					IF(I.NE.IST)BL=BL-AIM(I,J,K) 
					IF(J.NE.M2) BL=BL-AJP(I,J,K)  
					IF(J.NE.JST)BL=BL-AJM(I,J,K) 
					BLP=BLP+AKP(I,J,K)
					BLM=BLM+AKM(I,J,K)
					BLC=BLC+CON(I,J,K)+AIP(I,J,K)*F(I+1,J,K,NF)+AIM(I,J,K)*F(I-1,J,K,NF)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*&
					F(I,J-1,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)-AP(I,J,K)*F(I,J,K,NF)
				ENDDO
  			ENDDO    
			DENOM=BL-PT(K-1)*BLM  	  
			IF(DABS(DENOM/(BL+1.D-20)).LT.1.D-10) DENOM=1.D30  
			PT(K)=BLP/(DENOM+1.d-30)   
			QT(K)=(BLC+BLM*QT(K-1))/(DENOM+1.d-30) 
		ENDDO    
		BL=0.D0
		DO K=N2,KST,-1   
			BL=BL*PT(K)+QT(K) 
			DO J=JST,M2
				DO I=IST,L2    
					F(I,J,K,NF)=F(I,J,K,NF)+BL
				ENDDO
			ENDDO
		ENDDO
	ENDIF					 !FIM DA CORRECAO EM BLOCO   
 !  -----------------------------------------------------------------------
	DO K=KST,N2		 !TDMA VARREDURA --->
		DO J=JST,M2    
			PT(ISTF)=0.D0     
			QT(ISTF)=F(ISTF,J,K,NF)  
			DO I=IST,L2    
				DENOM=AP(I,J,K)-PT(I-1)*AIM(I,J,K)  
				PT(I)=AIP(I,J,K)/(DENOM+1.d-30)  
				TEMP=CON(I,J,K)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)
				QT(I)=(TEMP+AIM(I,J,K)*QT(I-1))/(DENOM+1.d-30)     
			ENDDO
			DO I=L2,IST,-1  
				F(I,J,K,NF)=F(I+1,J,K,NF)*PT(I)+QT(I) 
			ENDDO
		ENDDO
	ENDDO    
 !  -----------------------------------------------------------------------
	DO K=N3,KST,-1 ! TDMA VARREDURA <--- 
		DO J=M3,JST,-1
			PT(ISTF)=0.D0     
			QT(ISTF)=F(ISTF,J,K,NF)  
			DO I=IST,L2   
				DENOM=AP(I,J,K)-PT(I-1)*AIM(I,J,K)  
				PT(I)=AIP(I,J,K)/(DENOM+1.d-30)  
				TEMP=CON(I,J,K)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)
				QT(I)=(TEMP+AIM(I,J,K)*QT(I-1))/(DENOM+1.d-30)     
  			ENDDO
			DO I=L2,IST,-1  
				F(I,J,K,NF)=F(I+1,J,K,NF)*PT(I)+QT(I) 
  			ENDDO
		ENDDO
	ENDDO    
 !  -----------------------------------------------------------------------
	DO K=KST,N2		 ! TDMA VARREDURA  Î
		DO I=IST,L2   
			PT(JSTF)=0.D0     
			QT(JSTF)=F(I,JSTF,K,NF)  
			DO J=JST,M2   
				DENOM=AP(I,J,K)-PT(J-1)*AJM(I,J,K)  
				PT(J)=AJP(I,J,K)/(DENOM+1.d-30)  
				TEMP=CON(I,J,K)+AIP(I,J,K)*F(I+1,J,K,NF)+AIM(I,J,K)*F(I-1,J,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)
				QT(J)=(TEMP+AJM(I,J,K)*QT(J-1))/(DENOM+1.d-30)     
  			ENDDO  
			DO J=M2,JST,-1  
				F(I,J,K,NF)=F(I,J+1,K,NF)*PT(J)+QT(J) 
			ENDDO
		ENDDO
	ENDDO    
 !  -----------------------------------------------------------------------
	DO K=N3,KST,-1	 ! TDMA VARREDURA  !
		DO I=L3,IST,-1     !			 V
			PT(JSTF)=0.D0     
			QT(JSTF)=F(I,JSTF,K,NF)  
			DO J=JST,M2   
				DENOM=AP(I,J,K)-PT(J-1)*AJM(I,J,K)  
				PT(J)=AJP(I,J,K)/(DENOM+1.d-30)  
				TEMP=CON(I,J,K)+AIP(I,J,K)*F(I+1,J,K,NF)+AIM(I,J,K)*F(I-1,J,K,NF)+AKP(I,J,K)*F(I,J,K+1,NF)+AKM(I,J,K)*F(I,J,K-1,NF)
				QT(J)=(TEMP+AJM(I,J,K)*QT(J-1))/(DENOM+1.d-30)     
  			ENDDO  
			DO J=M2,JST,-1  
				F(I,J,K,NF)=F(I,J+1,K,NF)*PT(J)+QT(J) 
  			ENDDO
		ENDDO
	ENDDO    
 !  -----------------------------------------------------------------------
	DO J=JST,M2 ! TDMA VARREDURA EM K
		DO I=IST,L2   
			PT(KSTF)=0.D0     
			QT(KSTF)=F(I,J,KSTF,NF)  
			DO K=KST,N2   
				DENOM=AP(I,J,K)-PT(K-1)*AKM(I,J,K)  
				PT(K)=AKP(I,J,K)/(DENOM+1.d-30)  
				TEMP=CON(I,J,K)+AIP(I,J,K)*F(I+1,J,K,NF)+AIM(I,J,K)*F(I-1,J,K,NF)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)
				QT(K)=(TEMP+AKM(I,J,K)*QT(K-1))/(DENOM+1.d-30)     
  			ENDDO    
			DO K=N2,KST,-1   
				F(I,J,K,NF)=F(I,J,K+1,NF)*PT(K)+QT(K) 
  			ENDDO
		ENDDO
	ENDDO    
 !  -----------------------------------------------------------------------
	DO J=M3,JST,-1	  ! TDMA VARREDURA EM K
		DO I=L3,IST,-1
			PT(KSTF)=0.D0     
			QT(KSTF)=F(I,J,KSTF,NF)  
			DO K=KST,N2   
				DENOM=AP(I,J,K)-PT(K-1)*AKM(I,J,K)  
				PT(K)=AKP(I,J,K)/(DENOM+1.d-30)  
				TEMP=CON(I,J,K)+AIP(I,J,K)*F(I+1,J,K,NF)+AIM(I,J,K)*F(I-1,J,K,NF)+AJP(I,J,K)*F(I,J+1,K,NF)+AJM(I,J,K)*F(I,J-1,K,NF)
				QT(K)=(TEMP+AKM(I,J,K)*QT(K-1))/(DENOM+1.d-30)     
  			ENDDO
			DO K=N2,KST,-1   
				F(I,J,K,NF)=F(I,J,K+1,NF)*PT(K)+QT(K)
  			ENDDO
		ENDDO
	ENDDO      !FIM DAS VARREDURAS DO TDMA
ENDDO

 !-------------------------------------------------------------------------    
   
RETURN   
  
END  !FIM DA SUBROUTINA
 !*************************************************************************

SUBROUTINE SETUP1  !NORMAL, NÃO PERIODIC
 !  ---------------------------------------------------------------------   
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
LOGICAL  LSOLVE,LPRINT,LBLK,LSTOP  
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)      !     
 !-------------------------------------------------------------------------     
COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&
YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

    
L2=L1-1     
L3=L2-1     
M2=M1-1     
M3=M2-1     
N2=N1-1
N3=N2-1
X(1)=XU(2)  
DO I=2,L2 
	X(I)=.5D0*(XU(I+1)+XU(I))
ENDDO   
X(L1)=XU(L1)
Y(1)= YV(2)  
DO J=2,M2
	Y(J)=.5D0*(YV(J+1)+YV(J))    
ENDDO
Y(M1)=YV(M1)     
Z(1)= ZW(2)
DO K=2,N2
	Z(K)=.5D0*(ZW(K+1)+ZW(K))
ENDDO
Z(N1)=ZW(N1)
DO I=2,L1
	XDIF(I)=X(I)-X(I-1)     
ENDDO
DO I=2,L2
	XCV(I)=XU(I+1)-XU(I)   
ENDDO
DO I=3,L2
	XCVS(I)=XDIF(I)
ENDDO   
XCVS(3)= XCVS(3)+XDIF(2) 
XCVS(L2)=XCVS(L2)+XDIF(L1)   
DO I=3,L3
	XCVI(I)=.5D0*XCV(I)   
	XCVIP(I)=XCVI(I)  
ENDDO

!original
XCVIP(2)=XCV(2)   
XCVI(L2)=XCV(L2)
 
DO J=2,M1     
	YDIF(J)=Y(J)-Y(J-1)    
ENDDO
DO J=2,M2     
	YCV(J)=YV(J+1)-YV(J)    
ENDDO
DO J=3,M2     
	YCVS(J)=YDIF(J)   
ENDDO
YCVS(3)= YCVS(3)+YDIF(2)
YCVS(M2)=YCVS(M2)+YDIF(M1)   
IF(MODE.EQ.1)THEN
	DO J=1,M1
		R(J)=   1.D0
		RMN(J)= 1.D0
		SX(J)=  1.D0
		SXMN(J)=1.D0
	ENDDO
ELSE
	DO J=2,M1
		R(J)=R(J-1)+YDIF(J)
	ENDDO
	RMN(2)=R(1)
		DO J=3,M2
			RMN(J)=RMN(J-1)+YCV(J-1)
		ENDDO
		RMN(M1)=R(M1)
		DO J=1,M1
			SX(J)=R(J)
			IF(J.NE.1)SXMN(J)=RMN(J)
		ENDDO
ENDIF
DO J=2,M2
	YCVR(J)=R(J)*YCV(J)
ENDDO
DO J=4,M3
	YCVRS(J)=.5D0*(R(J)+R(J-1))*YDIF(J)
ENDDO
YCVRS(3)= .5D0*(R(3)+R(1))*YCVS(3)
YCVRS(M2)=.5D0*(R(M1)+R(M3))*YCVS(M2)
DO J=3,M3
	YCVJ(J)=.5D0*YCV(J)
	YCVJP(J)=YCVJ(J)
ENDDO
!original da nucleo
YCVJP(2)=YCV(2)
YCVJ(M2)=YCV(M2)

DO K=2,N1
	ZDIF(K)=Z(K)-Z(K-1)
ENDDO
DO K=2,N2
	ZCV(K)=ZW(K+1)-ZW(K)
ENDDO
DO K=3,N2
	ZCVS(K)=ZDIF(K)
ENDDO
ZCVS(3)= ZCVS(3)+ZDIF(2)
ZCVS(N2)=ZCVS(N2)+ZDIF(N1)
DO K=3,N3
	ZCVK(K)=.5D0*ZCV(K)
	ZCVKP(K)=ZCVK(K)
ENDDO
!original da nucleo
ZCVKP(2)=ZCV(2)
ZCVK(N2)=ZCV(N2)

DO I=3,L2     
	FX(I)=.5D0*XCV(I-1)/XDIF(I) 
	FXM(I)=1.D0-FX(I) 
ENDDO
FX(2)=  0.D0  
FXM(2)= 1.D0
FX(L1)= 1.D0
FXM(L1)=0.D0     
DO J=3,M2   
	FY(J)=.5D0*YCV(J-1)/YDIF(J)  
	FYM(J)=1.D0-FY(J)     
ENDDO
FY(2)=  0.D0 
FYM(2)= 1.D0
FY(M1)= 1.D0
FYM(M1)=0.D0
DO K=3,N2
	FZ(K)=.5D0*ZCV(K-1)/ZDIF(K)
	FZM(K)=1.D0-FZ(K)
ENDDO
FZ(2)=  0.D0
FZM(2)= 1.D0
FZ(N1)= 1.D0
FZM(N1)=0.D0

!DO K=1,N1   !INICIALIZACAO DO CON,AP,U,V,W,RHO,PC AND P 
!	DO J=1,M1
!		DO I=1,L1
!			CON(I,J,K)=0.D0   
!			AP(I,J,K)= 0.D0     
!		ENDDO
!	ENDDO
!ENDDO    

RETURN     
END  

!***************************
SUBROUTINE SETUP1_PERIODIC  
 !  ---------------------------------------------------------------------   
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
LOGICAL  LSOLVE,LPRINT,LBLK,LSTOP  
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)      !    
 !-------------------------------------------------------------------------     

COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&

YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

 !  -----------------------------------------------------------------------
    
L2=L1-1     
L3=L2-1     
M2=M1-1     
M3=M2-1     
N2=N1-1
N3=N2-1
X(1)=XU(2)-0.5D0*(XU(L1)-XU(L2))  
DO I=2,L2 
        X(I)=.5D0*(XU(I+1)+XU(I))
ENDDO   
X(L1)=XU(L1)+0.5D0*(XU(3)-XU(2))
Y(1)= YV(2)  
DO J=2,M2
        Y(J)=.5D0*(YV(J+1)+YV(J))    
ENDDO
Y(M1)=YV(M1)     
Z(1)= ZW(2)
DO K=2,N2
        Z(K)=.5D0*(ZW(K+1)+ZW(K))
ENDDO
Z(N1)=ZW(N1)
DO I=2,L1
        XDIF(I)=X(I)-X(I-1)     
ENDDO
DO I=2,L2
        XCV(I)=XU(I+1)-XU(I)   
ENDDO
XCV(1)=XCV(L2)
XCV(L1)=XCV(2)


DO I=2,L2
        XCVS(I)=XDIF(I)
ENDDO   
!XCVS(3)= XCVS(3)+XDIF(2) 
!XCVS(L2)=XCVS(L2)+XDIF(L1)   
DO I=2,L2
        XCVI(I)=.5D0*XCV(I)   
        XCVIP(I)=XCVI(I)  
ENDDO
XCVIP(1)=XCV(1)
XCVI(L1)=XCV(L1)
!original
!XCVIP(2)=XCV(2)   
!XCVI(L2)=XCV(L2)
DO J=2,M1     
        YDIF(J)=Y(J)-Y(J-1)    
ENDDO
DO J=2,M2     
        YCV(J)=YV(J+1)-YV(J)    
ENDDO
DO J=3,M2     
        YCVS(J)=YDIF(J)   
ENDDO
YCVS(3)= YCVS(3)+YDIF(2)
YCVS(M2)=YCVS(M2)+YDIF(M1)   
IF(MODE.EQ.1)THEN
        DO J=1,M1
                R(J)=   1.D0
                RMN(J)= 1.D0
                SX(J)=  1.D0
                SXMN(J)=1.D0
        ENDDO
ELSE
        DO J=2,M1
                R(J)=R(J-1)+YDIF(J)
        ENDDO
        RMN(2)=R(1)
                DO J=3,M2
                        RMN(J)=RMN(J-1)+YCV(J-1)
                ENDDO
                RMN(M1)=R(M1)
                DO J=1,M1
                        SX(J)=R(J)
                        IF(J.NE.1)SXMN(J)=RMN(J)
                ENDDO
ENDIF
DO J=2,M2
        YCVR(J)=R(J)*YCV(J)
ENDDO
DO J=4,M3
        YCVRS(J)=.5D0*(R(J)+R(J-1))*YDIF(J)
ENDDO
YCVRS(3)= .5D0*(R(3)+R(1))*YCVS(3)
YCVRS(M2)=.5D0*(R(M1)+R(M3))*YCVS(M2)
DO J=3,M3
        YCVJ(J)=.5D0*YCV(J)
        YCVJP(J)=YCVJ(J)
ENDDO
!original da nucleo
YCVJP(2)=YCV(2)
YCVJ(M2)=YCV(M2)

DO K=2,N1
        ZDIF(K)=Z(K)-Z(K-1)
ENDDO
DO K=2,N2
        ZCV(K)=ZW(K+1)-ZW(K)
ENDDO
DO K=3,N2
        ZCVS(K)=ZDIF(K)
ENDDO
ZCVS(3)= ZCVS(3)+ZDIF(2)
ZCVS(N2)=ZCVS(N2)+ZDIF(N1)
DO K=3,N3
        ZCVK(K)=.5D0*ZCV(K)
        ZCVKP(K)=ZCVK(K)
ENDDO
!original da nucleo
ZCVKP(2)=ZCV(2)
ZCVK(N2)=ZCV(N2)

DO I=2,L2     
        FX(I)=.5D0*XCV(I-1)/XDIF(I) 
        FXM(I)=1.D0-FX(I) 
ENDDO

   
DO J=3,M2   
        FY(J)=.5D0*YCV(J-1)/YDIF(J)  
        FYM(J)=1.D0-FY(J)     
ENDDO
FY(2)=  0.D0 
FYM(2)= 1.D0
FY(M1)= 1.D0
FYM(M1)=0.D0
DO K=3,N2
        FZ(K)=.5D0*ZCV(K-1)/ZDIF(K)
        FZM(K)=1.D0-FZ(K)
ENDDO
FZ(2)=  0.D0
FZM(2)= 1.D0
FZ(N1)= 1.D0
FZM(N1)=0.D0

   
RETURN 
END 
 !  -----------------------------------------------------------------------










SUBROUTINE SETUP  
 !  ---------------------------------------------------------------------   
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
LOGICAL  LSOLVE,LPRINT,LBLK,LSTOP,LPBC  
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)      !    
 !-------------------------------------------------------------------------     

COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&
YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

COMMON/PBC/LPBC(10)

COMMON/AR4/TOL,TOL_T,TOL_K,TOL_E,TOL_C
COMMON/CNTL/LSTOP 
COMMON/SORC/SMAX,SSUM   
COMMON/COEF/FLOW,DIFF,ACOF
COMMON/CONVERG_NF/ER_NF(10),ER(10)
!usado para mudar difusividade para C
COMMON /PROP_REF/ G,VISCON,CP_AR,COND_AR,  SIG_K,SIGED
COMMON /CONC/xdeg,ydeg,ixdeg,ixdeg2,jydeg,ixp,jyp,ixp2,i1,i4,i6,i10,iuref,juref


DIMENSION U(NI,NJ,NK),V(NI,NJ,NK),W(NI,NJ,NK),PC(NI,NJ,NK)
DIMENSION T(NI,NJ,NK),AKE(NI,NJ,NK),C(NI,NJ,NK),DIS(NI,NJ,NK)  !ESTA ULTIMA PARA ANALISE DO ERRO !

DIMENSION RT(6) !,ER_NF(10) !VETORES UTILIZADOS PARA CALCULAR O RESIDUO COMO CRITÉRIO DE CONVERGENCIA

DIMENSION  GAMT(NI,NJ,NK), F0(NI,NJ,NK)
EQUIVALENCE(F(1,1,1,1),U(1,1,1)),(F(1,1,1,2),V(1,1,1)),&
(F(1,1,1,3),W(1,1,1)),(F(1,1,1,4),PC(1,1,1))
EQUIVALENCE (F(1,1,1,5),T(1,1,1)),(F(1,1,1,6),AKE(1,1,1)),&
 (F(1,1,1,7),DIS(1,1,1)),(F(1,1,1,8),C(1,1,1)),&
 (F(1,1,1,9),GAMT(1,1,1))
 !----------------------------------------------------------------------
1 FORMAT(//15X,'COMPUTACAO EM COORDENADAS RETANGULARES')
2 FORMAT(//15X,'COMPUTACAO EM COORDENADAS CILINDRICAS')
3 FORMAT(14X,40(1H*),//)
 !  -----------------------------------------------------------------------

 !  -----------------------------------------------------------------------
ENTRY SETUP2     
 ! COEFICIENTES PARA A EQUACAO DE U -----------------------------------------

 ! COEFICIENTES PARA A EQUACAO DE U -----------------------------------------
98  NF=1 


IF(LSOLVE(NF)) THEN
!************////////
!IF (LPBC(6)) CALL SETUP1  !SÓ CHAMA SE O K-EPSILON FOR RESOLVIDO COM PERIODIC BOUNDARY CONDITION
        IF(LPBC(NF) ) CALL SETUP1_PERIODIC  !VALERÁ PARA NF=7 TAMBÉM
        IF(  (.NOT.LPBC(NF))   ) CALL SETUP1 !se resolveu nf=1, ja chamou-se setup1


IF(LPBC(NF) ) THEN  !VAI USAR PERIODIC 
        IST=2  !MODIFICADO PARA USAR TDMA CIRCULAR     
        JST=2
        KST=2
        CALL GAMSOR
        REL=1.D0-RELAX(NF)     
        DO 102 K=2,N2
        DO 102 I=2,L2  !MODIFICADO PARA USAR TDMA CIRCULAR     
        IM=I-1 !MODIFICADO PARA USAR TDMA CIRCULAR     
        IF(I.EQ.2)IM=L2  !MODIFICADO PARA USAR TDMA CIRCULAR     
        FL= XCVI(I)*ZCV(K)*V(I,2,K)*RHO(I,1,K)    
        FLM=XCVIP(IM)*ZCV(K)*V(IM,2,K)*RHO(IM,1,K)  
        FLOW=R(1)*(FL+FLM)
        DIFF=R(1)*(XCVI(I)*GAM(I,1,K)+XCVIP(IM)*GAM(IM,1,K))*ZCV(K)/YDIF(2)
        CALL DIFLOW 
102        AJM(I,2,K)=ACOF+DMAX1(0.D0,FLOW)

        DO 108 J=2,M2
        DO 108 I=2,L2    !MODIFICADO PARA USAR TDMA CIRCULAR     
        IM=I-1  !MODIFICADO PARA USAR TDMA CIRCULAR     
        IF(I.EQ.2)IM=L2  !MODIFICADO PARA USAR TDMA CIRCULAR     
        FL= XCVI(I)*YCVR(J)*W(I,J,2)*RHO(I,J,1)
        FLM=XCVIP(IM)*YCVR(J)*W(IM,J,2)*RHO(IM,J,1)
        FLOW=FL+FLM
        DIFF=(XCVI(I)*GAM(I,J,1)+XCVIP(IM)*GAM(IM,J,1))* YCVR(J)/ZDIF(2)
        CALL DIFLOW
108        AKM(I,J,2)=ACOF+DMAX1(0.D0,FLOW)

        DO 103 K=2,N2
        DO 103 J=2,M2   
        DO 103 I=2,L2  !MODIFICADO PARA USAR TDMA CIRCULAR
        IM=I-1  !MODIFICADO PARA USAR TDMA CIRCULAR
        IP=I+1  !MODIFICADO PARA USAR TDMA CIRCULAR
        IF(I.EQ.2)IM=L2  !MODIFICADO PARA USAR TDMA CIRCULAR
         IF(I.EQ.L2)IP=2   !MODIFICADO PARA USAR TDMA CIRCULAR
        FL= U(I,J,K)*(FX(I)*RHO(I,J,K)+FXM(I)*RHO(IM,J,K))    !MODIFICADO PARA USAR TDMA CIRCULAR
        FLP=U(IP,J,K)*(FX(IP)*RHO(IP,J,K)+FXM(IP)*RHO(I,J,K)) !MODIFICADO PARA USAR TDMA CIRCULAR
        FLOW=YCV(J)*ZCV(K)*0.5D0*(FL+FLP)    !MODIFICADO PARA USAR TDMA CIRCULAR
        DIFF=YCV(J)*ZCV(K)*GAM(I,J,K)/(XCV(I)*SX(J))    !MODIFICADO PARA USAR TDMA CIRCULAR
        CALL DIFLOW
        AIM(IP,J,K)=ACOF+DMAX1(0.D0,FLOW)                
        AIP(I,J,K)=AIM(IP,J,K)-FLOW
        IF(J.EQ.M2) GO TO 106
        FL=XCVI(I)*ZCV(K)*V(I,J+1,K)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))
        FLM=XCVIP(IM)*ZCV(K)*V(IM,J+1,K)*(FY(J+1)*RHO(IM,J+1,K)+FYM(J+1)*RHO(IM,J,K))
        GM=GAM(I,J,K)*GAM(I,J+1,K)/(YCV(J)*GAM(I,J+1,K)+YCV(J+1)*GAM(I,J,K)+1.D-30)*XCVI(I)*ZCV(K)
        GMM=GAM(IM,J,K)*GAM(IM,J+1,K)/(YCV(J)*GAM(IM,J+1,K)+YCV(J+1)*GAM(IM,J,K)+1.D-30)*XCVIP(IM)*ZCV(K)   
        DIFF=RMN(J+1)*2.D0*(GM+GMM)  
        GO TO 107
106        FL=XCVI(I)*ZCV(K)*V(I,M1,K)*RHO(I,M1,K)  
        FLM=XCVIP(IM)*ZCV(K)*V(IM,M1,K)*RHO(IM,M1,K)  
        DIFF=R(M1)*(XCVI(I)*GAM(I,M1,K)+XCVIP(I-1)*GAM(IM,M1,K))*ZCV(K)/YDIF(M1)
107        FLOW=RMN(J+1)*(FL+FLM)
        CALL DIFLOW     
        AJM(I,J+1,K)=ACOF+DMAX1(0.D0,FLOW)
        AJP(I,J,K)=  AJM(I,J+1,K)-FLOW
        IF(K.EQ.N2) GO TO 110
        FL=XCVI(I)*YCV(J)*W(I,J,K+1)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
        FLM=XCVIP(IM)*YCV(J)*W(IM,J,K+1)*(FZ(K+1)*RHO(IM,J,K+1)+FZM(K+1)*RHO(IM,J,K))
        GM=GAM(I,J,K)*GAM(I,J,K+1)/(ZCV(K+1)*GAM(I,J,K)+ZCV(K)*GAM(I,J,K+1)+1.D-30)*XCVI(I)*YCV(J)
        GMM=GAM(IM,J,K)*GAM(IM,J,K+1)/(ZCV(K+1)*GAM(IM,J,K)+ZCV(K)*GAM(IM,J,K+1)+1.D-30)*XCVIP(IM)*YCV(J)
        DIFF=2.D0*(GM+GMM)*R(J)
        GO TO 109
110        FL= XCVI(I)*YCV(J)*W(I,J,N1)*RHO(I,J,N1)
        FLM=XCVIP(IM)*YCV(J)*W(IM,J,N1)*RHO(IM,J,N1)
        DIFF=(XCVI(I)*GAM(I,J,N1)+XCVIP(IM)*GAM(IM,J,N1))*YCVR(J)/ZDIF(N1)
109     FLOW=R(J)*(FL+FLM)
        CALL DIFLOW
        AKM(I,J,K+1)=ACOF+DMAX1(0.0D0,FLOW)
        AKP(I,J,K)=  AKM(I,J,K+1)-FLOW
        IF(MODE.EQ.1) GO TO 140
!para mode=2
APU1=-(FX(I)*RHO(I,J,K)*.5D0*(V(I,J,K)+V(I,J+1,K))+ FXM(I)*RHO(I-1,J,K)*.5D0*(V(I-1,J,K)+V(I-1,J+1,K)))/R(J)
APU2=-(FX(I)*GAM(I,J,K)+FXM(I)*GAM(I-1,J,K))/R(J)**2
CONU1=(FX(I)*GAM(I,J,K)+FXM(I)*GAM(I-1,J,K))*(V(I,J,K)+V(I,J+1,K)-V(I-1,J,K)-V(I-1,J+1,K))/(XDIF(I)*R(J)**2)
CON(I,J,K)=CON(I,J,K)+CONU1
AP(I,J,K)= AP(I,J,K)+APU1+APU2

140        VOL=YCVR(J)*XCVS(I)*ZCV(K)   

!PRINT*,'RHO(I,J,K)*XCVI(I)+RHO(IM,J,K)*XCVIP(IM)',RHO(I,J,K)*XCVI(I)+RHO(IM,J,K)*XCVIP(IM),RHO(I,J,K),XCVI(I),RHO(IM,J,K),XCVIP(IM)
!PRINT*,'XCVS(I)*DT',XCVS(I),DT,XCVS(I)*DT


        APT=(RHO(I,J,K)*XCVI(I)+RHO(IM,J,K)*XCVIP(IM))/(XCVS(I)*DT) !PROBLEMA AQUI 
!        PRINT*,'ANTES AP(I,J,K)=',AP(I,J,K),'APT=',APT,I,J,K  
        AP(I,J,K)= AP(I,J,K)-APT 
!        PRINT*,'DEPOIS AP(I,J,K)=',AP(I,J,K),'APT=',APT,I,J,K
        CON(I,J,K)=CON(I,J,K)+APT*U(I,J,K)    !PARA O PERMANENTE     
 !       CON(I,J,K)=CON(I,J,K)+APT*U0(I,J,K)           !P/ TRANSIENTE
        
103 CONTINUE
        DO 133 K=2,N2
        DO 133 J=2,M2
        DO 133 I=2,L2
        IM=I-1
        IP=I+1
        IF(I.EQ.2)IM=L2
        IF(I.EQ.L2)IP=2

        VOL=YCVR(J)*XCVS(I)*ZCV(K)   
        AP(I,J,K)=(-AP(I,J,K)*VOL+AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+ AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K))/RELAX(NF)
        CON(I,J,K)=CON(I,J,K)*VOL+REL*AP(I,J,K)*U(I,J,K)
        DU(I,J,K)= VOL/(XDIF(I)*SX(J)) 
        CON(I,J,K)=CON(I,J,K)+DU(I,J,K)*(P(IM,J,K)-P(I,J,K)) 
        DU(I,J,K)= DU(I,J,K)/AP(I,J,K)

133 CONTINUE
        CALL SOLVE_TDMA_PERIODIC 


ELSE !VAI RESOLVER SEM PERIODIC
!***********/////////
	IST=3     
	JST=2
	KST=2
	CALL GAMSOR
	REL=1.D0-RELAX(NF)     
	DO K=2,N2
		DO I=3,L2     
			FL= XCVI(I)*ZCV(K)*V(I,2,K)*RHO(I,1,K)    
			FLM=XCVIP(I-1)*ZCV(K)*V(I-1,2,K)*RHO(I-1,1,K)  
			FLOW=R(1)*(FL+FLM)
			DIFF=R(1)*(XCVI(I)*GAM(I,1,K)+XCVIP(I-1)*GAM(I-1,1,K))*ZCV(K)/YDIF(2)
			CALL DIFLOW 
			AJM(I,2,K)=ACOF+DMAX1(0.D0,FLOW)
		ENDDO
	ENDDO

	DO J=2,M2
		DO I=3,L2
			FL= XCVI(I)*YCVR(J)*W(I,J,2)*RHO(I,J,1)
			FLM=XCVIP(I-1)*YCVR(J)*W(I-1,J,2)*RHO(I-1,J,1)
			FLOW=FL+FLM
			DIFF=(XCVI(I)*GAM(I,J,1)+XCVIP(I-1)*GAM(I-1,J,1))* YCVR(J)/ZDIF(2)
			CALL DIFLOW
			AKM(I,J,2)=ACOF+DMAX1(0.D0,FLOW)
		ENDDO
	ENDDO
	DO K=2,N2
		 DO J=2,M2    
			FLOW=YCV(J)*ZCV(K)*U(2,J,K)*RHO(1,J,K)    
			DIFF=YCV(J)*ZCV(K)*GAM(1,J,K)/(XCV(2)*SX(J))    
			CALL DIFLOW
			AIM(3,J,K)=ACOF+DMAX1(0.D0,FLOW)
					
			DO I=3,L2    
				IF(I.NE.L2) THEN  
					FL= U(I,J,K)*(FX(I)*RHO(I,J,K)+FXM(I)*RHO(I-1,J,K))    
					FLP=U(I+1,J,K)*(FX(I+1)*RHO(I+1,J,K)+FXM(I+1)*RHO(I,J,K)) 
					FLOW=YCV(J)*ZCV(K)*.5D0*(FL+FLP)  
					DIFF=YCV(J)*ZCV(K)*GAM(I,J,K)/(XCV(I)*SX(J))   
				ELSE
					FLOW=YCV(J)*ZCV(K)*U(L1,J,K)*RHO(L1,J,K)  
					DIFF=YCV(J)*ZCV(K)*GAM(L1,J,K)/(XCV(L2)*SX(J)) 
				ENDIF
				CALL DIFLOW 
				AIM(I+1,J,K)=ACOF+DMAX1(0.D0,FLOW) 
				AIP(I,J,K)=  AIM(I+1,J,K)-FLOW 			
				
				IF(J.NE.M2) THEN  
					FL=XCVI(I)*ZCV(K)*V(I,J+1,K)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))
					FLM=XCVIP(I-1)*ZCV(K)*V(I-1,J+1,K)*(FY(J+1)*RHO(I-1,J+1,K)+FYM(J+1)*RHO(I-1,J,K))
					GM=GAM(I,J,K)*GAM(I,J+1,K)/(YCV(J)*GAM(I,J+1,K)+YCV(J+1)*GAM(I,J,K)+1.D-30)*XCVI(I)*ZCV(K)
					GMM=GAM(I-1,J,K)*GAM(I-1,J+1,K)/(YCV(J)*GAM(I-1,J+1,K)+YCV(J+1)*GAM(I-1,J,K)+1.D-30)*XCVIP(I-1)*ZCV(K)   
					DIFF=RMN(J+1)*2.D0*(GM+GMM)  
				ELSE  
					FL= XCVI(I)*ZCV(K)*V(I,M1,K)*RHO(I,M1,K)  
					FLM=XCVIP(I-1)*ZCV(K)*V(I-1,M1,K)*RHO(I-1,M1,K) 
					DIFF=R(M1)*(XCVI(I)*GAM(I,M1,K)+XCVIP(I-1)*GAM(I-1,M1,K))*ZCV(K)/YDIF(M1)
				ENDIF   
				FLOW=RMN(J+1)*(FL+FLM)
				CALL DIFLOW     
				AJM(I,J+1,K)=ACOF+DMAX1(0.D0,FLOW)
				AJP(I,J,K)=  AJM(I,J+1,K)-FLOW
			     
				IF(K.NE.N2) THEN
					FL=XCVI(I)*YCV(J)*W(I,J,K+1)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
					FLM=XCVIP(I-1)*YCV(J)*W(I-1,J,K+1)*(FZ(K+1)*RHO(I-1,J,K+1)+FZM(K+1)*RHO(I-1,J,K))
					GM=GAM(I,J,K)*GAM(I,J,K+1)/(ZCV(K+1)*GAM(I,J,K)+ZCV(K)*GAM(I,J,K+1)+1.D-30)*XCVI(I)*YCV(J)
					GMM=GAM(I-1,J,K)*GAM(I-1,J,K+1)/(ZCV(K+1)*GAM(I-1,J,K)+ZCV(K)*GAM(I-1,J,K+1)+1.D-30)*XCVIP(I-1)*YCV(J)
					DIFF=2.D0*(GM+GMM)*R(J)
				ELSE
					FL= XCVI(I)*YCV(J)*W(I,J,N1)*RHO(I,J,N1)
					FLM=XCVIP(I-1)*YCV(J)*W(I-1,J,N1)*RHO(I-1,J,N1)
					DIFF=(XCVI(I)*GAM(I,J,N1)+XCVIP(I-1)*GAM(I-1,J,N1))*YCVR(J)/ZDIF(N1)
				ENDIF
				FLOW=R(J)*(FL+FLM)
				CALL DIFLOW
				AKM(I,J,K+1)=ACOF+DMAX1(0.0D0,FLOW)
				AKP(I,J,K)=  AKM(I,J,K+1)-FLOW
				VOL=YCVR(J)*XCVS(I)*ZCV(K)   
				APT=(RHO(I,J,K)*XCVI(I)+RHO(I-1,J,K)*XCVIP(I-1))/(XCVS(I)*DT)    
				AP(I,J,K)= AP(I,J,K)-APT 
				CON(I,J,K)=CON(I,J,K)+APT*U(I,J,K)    !PARA O PERMANENTE     
!				CON(I,J,K)=CON(I,J,K)+APT*U0(I,J,K)	   !P/ TRANSIENTE
				AP(I,J,K)=(-AP(I,J,K)*VOL+AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+ AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K))/RELAX(NF)
				CON(I,J,K)=CON(I,J,K)*VOL+REL*AP(I,J,K)*U(I,J,K)
				DU(I,J,K)= VOL/(XDIF(I)*SX(J)) 
				CON(I,J,K)=CON(I,J,K)+DU(I,J,K)*(P(I-1,J,K)-P(I,J,K)) 
!				DU(I,J,K)= DU(I,J,K)/AP(I,J,K)  !SIMPLE
  DU(I,J,K)=DU(I,J,K)/(AP(I,J,K)-AIM(I,J,K)-AIP(I,J,K)-&
 	                        AJM(I,J,K)-AJP(I,J,K)-AKM(I,J,K)-AKP(I,J,K))  !SIMPLEC
       
			ENDDO
		ENDDO
	ENDDO
 CALL  SOLVE 
ENDIF

ENDIF




 ! COEFICIENTES PARA A EQUACAO DE V -----------------------------------------
NF=2  
IF(LSOLVE(NF)) THEN  


IF(LPBC(NF) ) THEN  !VAI USAR PERIODIC 

        NF=2  
        IF(.NOT.LSOLVE(NF)) GO TO 200    
        IST=2     
        JST=3
        KST=2
        CALL GAMSOR
        REL=1.D0-RELAX(NF)     
        DO 202 K=2,N2
        DO 202 I=2,L2    
        AREA=R(1)*XCV(I)*ZCV(K)
        FLOW=AREA*V(I,2,K)*RHO(I,1,K)
        DIFF=AREA*GAM(I,1,K)/YCV(2)
        CALL DIFLOW   
202         AJM(I,3,K)=ACOF+DMAX1(0.D0,FLOW)
        DO 208 J=3,M2
        DO 208 I=2,L2
        FL= XCV(I)*YCVJ(J)*W(I,J,2)*RHO(I,J,1)
        FLM=XCV(I)*YCVJP(J-1)*W(I,J-1,2)*RHO(I,J-1,1)
        FLOW=RMN(J)*(FL+FLM)
        DIFF=(YCVJ(J)*GAM(I,J,1)+YCVJP(J-1)*GAM(I,J-1,1))*XCV(I)*SXMN(J)/ZDIF(2)
        CALL DIFLOW
208        AKM(I,J,2)=ACOF+DMAX1(0.D0,FLOW)
        DO 203 K=2,N2
        DO 203 J=3,M2    
        DO 203 I=2,L2
        IP=I+1
        IF(I.EQ.L2)IP=IST
        FL=YCVJ(J)*ZCV(K)*U(IP,J,K)*(FX(IP)*RHO(IP,J,K)+FXM(IP)*RHO(I,J,K))
        FLM=YCVJP(J-1)*ZCV(K)*U(IP,J-1,K)*(FX(IP)*RHO(IP,J-1,K)+FXM(IP)*RHO(I,J-1,K))
        GM=GAM(I,J,K)*GAM(IP,J,K)/(XCV(I)*GAM(IP,J,K)+XCV(IP)*GAM(I,J,K)+1.D-30)*YCVJ(J)*ZCV(K)
        GMM=GAM(I,J-1,K)*GAM(IP,J-1,K)/(XCV(I)*GAM(IP,J-1,K)+XCV(IP)*GAM(I,J-1,K)+1.D-30)*YCVJP(J-1)*ZCV(K)
        DIFF=2.D0*(GM+GMM)/SXMN(J)  
        FLOW=FL+FLM
        CALL DIFLOW
        AIM(IP,J,K)=ACOF+DMAX1(0.D0,FLOW)
        AIP(I,J,K)=  AIM(IP,J,K)-FLOW 
        IF(J.EQ.M2) GO TO 206
        AREA=R(J)*XCV(I)*ZCV(K) 
        FL= V(I,J,K)*(FY(J)*RHO(I,J,K)+FYM(J)*RHO(I,J-1,K))*RMN(J)  
        FLP=V(I,J+1,K)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))*RMN(J+1)
        FLOW=.5D0*(FL+FLP)*XCV(I)*ZCV(K) 
        DIFF=AREA*GAM(I,J,K)/YCV(J)  
        GO TO 207
206        AREA=R(M1)*XCV(I)*ZCV(K)
        FLOW=AREA*V(I,M1,K)*RHO(I,M1,K)    
        DIFF=AREA*GAM(I,M1,K)/YCV(M2)
207        CALL DIFLOW
        AJM(I,J+1,K)=ACOF+DMAX1(0.D0,FLOW)
        AJP(I,J,K)=  AJM(I,J+1,K)-FLOW 
        IF(K.EQ.N2)GO TO 210
        FL=XCV(I)*YCVJ(J)*W(I,J,K+1)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
        FLM=XCV(I)*YCVJP(J-1)*W(I,J-1,K+1)*(FZ(K+1)*RHO(I,J-1,K+1)+FZM(K+1)*RHO(I,J-1,K))
        GM=GAM(I,J,K)*GAM(I,J,K+1)/(ZCV(K)*GAM(I,J,K+1)+ZCV(K+1)*GAM(I,J,K)+1.D-30)*XCV(I)*YCVJ(J)
        GMM=GAM(I,J-1,K)*GAM(I,J-1,K+1)/(ZCV(K)*GAM(I,J-1,K+1)+ZCV(K+1)*GAM(I,J-1,K)+1.D-30)*XCV(I)*YCVJP(J-1)
        DIFF=2.D0*(GM+GMM)*RMN(J)
        GO TO 209
210        FL= XCV(I)*YCVJ(J)*W(I,J,N1)*RHO(I,J,N1)*R(J)
        FLM=XCV(I)*YCVJP(J-1)*W(I,J-1,N1)*RHO(I,J-1,N1)*R(J-1)
        DIFF=(YCVJ(J)*GAM(I,J,N1)+YCVJP(J-1)*GAM(I,J-1,N1))*XCV(I)*RMN(J)/ZDIF(N1)
209        FLOW=RMN(J)*(FL+FLM)
        CALL DIFLOW
        AKM(I,J,K+1)=ACOF+DMAX1(0.D0,FLOW)
        AKP(I,J,K)=  AKM(I,J,K+1)-FLOW
        IF(MODE.EQ.1) GO TO 220
!MODE=2
CONV1=(RHO(I,J,K)*FY(J)+RHO(I,J-1,K)*FYM(J))*(.25D0*(U(I+1,J,K)+U(I+1,J-1,K)+U(I,J,K)+U(I,J-1,K)))**2/RMN(J)
CONV2=-2.D0*(FY(J)*GAM(I,J,K)*(U(I+1,J,K)-U(I,J,K))+FYM(J)*GAM(I,J-1,K)*(U(I+1,J-1,K)-U(I,J-1,K)))/(XCV(I)*RMN(J)**2)
APV1=-(FY(J)*GAM(I,J,K)+FYM(J)*GAM(I,J-1,K))/RMN(J)**2
CON(I,J,K)=CON(I,J,K)+CONV1+CONV2
AP(I,J,K)= AP(I,J,K)+APV1

220        VOL=YCVRS(J)*XCV(I)*ZCV(K)  

!VOL=YCVRS(J)*XCV(I)*ZCV(K)    
APT=(YCVJ(J)*RHO(I,J,K)+YCVJP(J-1)*RHO(I,J-1,K))/(YCVS(J)*DT)
AP(I,J,K)= AP(I,J,K)-APT 

  
        SXT=SX(J)
        IF(J.EQ.M2) SXT=SX(M1)
        SXB=SX(J-1)
        IF(J.EQ.3) SXB=SX(1)
        APT=(YCVJ(J)*RHO(I,J,K)*0.5D0*(SXT+SXMN(J))+&  
           YCVJP(J-1)*RHO(I,J-1,K)*0.5D0*(SXB+SXMN(J))  )/(YCVS(J)*DT)

!        AP(I,J,K)= AP(I,J,K)-APT 
        CON(I,J,K)=CON(I,J,K)+APT*V(I,J,K)  !para o permanente
!        CON(I,J,K)=CON(I,J,K)+APT*V0(I,J,K)  !para o transiente
203         CONTINUE
        DO 233 K=2,N2
        DO 233 J=3,M2
        DO 233 I=2,L2
        VOL=YCVRS(J)*XCV(I)*ZCV(K)    
        AP(I,J,K)=(-AP(I,J,K)*VOL+AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K))/RELAX(NF)
        CON(I,J,K)=CON(I,J,K)*VOL+REL*AP(I,J,K)*V(I,J,K)
        DV(I,J,K)= VOL/YDIF(J)   
        CON(I,J,K)=CON(I,J,K)+DV(I,J,K)*(P(I,J-1,K)-P(I,J,K)) 
        DV(I,J,K)= DV(I,J,K)/AP(I,J,K)
         ! DV(I,J,K)=DV(I,J,K)/(AP(I,J,K)-AIM(I,J,K)-AIP(I,J,K)
         !        &        -AJM(I,J,K)-AJP(I,J,K)-AKM(I,J,K)-AKP(I,J,K))  !SIMPLEC

233 CONTINUE
        CALL SOLVE_TDMA_PERIODIC  
200        CONTINUE


!NÃO PERIODIC
ELSE  !VAI RESOLVER SEM USAR PERIODIC ...
   
	IST=2     
	JST=3
	KST=2

	CALL GAMSOR
	REL=1.D0-RELAX(NF)     
	DO K=2,N2
		DO I=2,L2    
			AREA=R(1)*XCV(I)*ZCV(K)
			FLOW=AREA*V(I,2,K)*RHO(I,1,K)
			DIFF=AREA*GAM(I,1,K)/YCV(2)
			CALL DIFLOW   
			AJM(I,3,K)=ACOF+DMAX1(0.D0,FLOW)
		ENDDO
	ENDDO
	DO J=3,M2
		DO I=2,L2
			FL= XCV(I)*YCVJ(J)*W(I,J,2)*RHO(I,J,1)
			FLM=XCV(I)*YCVJP(J-1)*W(I,J-1,2)*RHO(I,J-1,1)
			FLOW=RMN(J)*(FL+FLM)
			DIFF=(YCVJ(J)*GAM(I,J,1)+YCVJP(J-1)*GAM(I,J-1,1))*XCV(I)*SXMN(J)/ZDIF(2)
			CALL DIFLOW
			AKM(I,J,2)=ACOF+DMAX1(0.D0,FLOW)
		ENDDO
	ENDDO
	DO K=2,N2
		DO J=3,M2    
			FL= YCVJ(J)*ZCV(K)*U(2,J,K)*RHO(1,J,K)    
			FLM=YCVJP(J-1)*ZCV(K)*U(2,J-1,K)*RHO(1,J-1,K)   
			FLOW=FL+FLM    
			DIFF=(YCVJ(J)*GAM(1,J,K)+YCVJP(J-1)*GAM(1,J-1,K))*ZCV(K)/(XDIF(2)*SXMN(J))
			CALL DIFLOW     
			AIM(2,J,K)=ACOF+DMAX1(0.D0,FLOW)
			DO I=2,L2   
				IF(I.NE.L2) THEN 
					FL=YCVJ(J)*ZCV(K)*U(I+1,J,K)*(FX(I+1)*RHO(I+1,J,K)+FXM(I+1)*RHO(I,J,K))
					FLM=YCVJP(J-1)*ZCV(K)*U(I+1,J-1,K)*(FX(I+1)*RHO(I+1,J-1,K)+FXM(I+1)*RHO(I,J-1,K))
					GM=GAM(I,J,K)*GAM(I+1,J,K)/(XCV(I)*GAM(I+1,J,K)+XCV(I+1)*GAM(I,J,K)+1.D-30)*YCVJ(J)*ZCV(K)
					GMM=GAM(I,J-1,K)*GAM(I+1,J-1,K)/(XCV(I)*GAM(I+1,J-1,K)+XCV(I+1)*GAM(I,J-1,K)+1.D-30)*YCVJP(J-1)*ZCV(K)
					DIFF=2.D0*(GM+GMM)/SXMN(J)  
				ELSE  
					FL= YCVJ(J)*ZCV(K)*U(L1,J,K)*RHO(L1,J,K)  
					FLM=YCVJP(J-1)*ZCV(K)*U(L1,J-1,K)*RHO(L1,J-1,K)
					DIFF=(YCVJ(J)*GAM(L1,J,K)+YCVJP(J-1)*GAM(L1,J-1,K))*ZCV(K)/(XDIF(L1)*SXMN(J))
				ENDIF
				FLOW=FL+FLM
				CALL DIFLOW 
				AIM(I+1,J,K)=ACOF+DMAX1(0.D0,FLOW)
				AIP(I,J,K)=  AIM(I+1,J,K)-FLOW 
				IF(J.NE.M2) THEN  
					AREA=R(J)*XCV(I)*ZCV(K) 
					FL= V(I,J,K)*(FY(J)*RHO(I,J,K)+FYM(J)*RHO(I,J-1,K))*RMN(J)  
					FLP=V(I,J+1,K)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))*RMN(J+1)
					FLOW=.5D0*(FL+FLP)*XCV(I)*ZCV(K) 
					DIFF=AREA*GAM(I,J,K)/YCV(J)  
				ELSE  
					AREA=R(M1)*XCV(I)*ZCV(K)
					FLOW=AREA*V(I,M1,K)*RHO(I,M1,K)    
					DIFF=AREA*GAM(I,M1,K)/YCV(M2)
				ENDIF
				CALL DIFLOW
				AJM(I,J+1,K)=ACOF+DMAX1(0.D0,FLOW)
				AJP(I,J,K)=  AJM(I,J+1,K)-FLOW 
				IF(K.NE.N2)THEN
					FL=XCV(I)*YCVJ(J)*W(I,J,K+1)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
					FLM=XCV(I)*YCVJP(J-1)*W(I,J-1,K+1)*(FZ(K+1)*RHO(I,J-1,K+1)+FZM(K+1)*RHO(I,J-1,K))
					GM=GAM(I,J,K)*GAM(I,J,K+1)/(ZCV(K)*GAM(I,J,K+1)+ZCV(K+1)*GAM(I,J,K)+1.D-30)*XCV(I)*YCVJ(J)
					GMM=GAM(I,J-1,K)*GAM(I,J-1,K+1)/(ZCV(K)*GAM(I,J-1,K+1)+ZCV(K+1)*GAM(I,J-1,K)+1.D-30)*XCV(I)*YCVJP(J-1)
					DIFF=2.D0*(GM+GMM)*RMN(J)
				ELSE
					FL= XCV(I)*YCVJ(J)*W(I,J,N1)*RHO(I,J,N1)*R(J)
					FLM=XCV(I)*YCVJP(J-1)*W(I,J-1,N1)*RHO(I,J-1,N1)*R(J-1)
					DIFF=(YCVJ(J)*GAM(I,J,N1)+YCVJP(J-1)*GAM(I,J-1,N1))*XCV(I)*RMN(J)/ZDIF(N1)
				ENDIF
				FLOW=RMN(J)*(FL+FLM)
				CALL DIFLOW
				AKM(I,J,K+1)=ACOF+DMAX1(0.D0,FLOW)
				AKP(I,J,K)=  AKM(I,J,K+1)-FLOW
				VOL=YCVRS(J)*XCV(I)*ZCV(K)    
				APT=(YCVJ(J)*RHO(I,J,K)+YCVJP(J-1)*RHO(I,J-1,K))/(YCVS(J)*DT)
				AP(I,J,K)= AP(I,J,K)-APT 
				CON(I,J,K)=CON(I,J,K)+APT*V(I,J,K)
				!CON(I,J,K)=CON(I,J,K)+APT*V0(I,J,K)
				AP(I,J,K)=(-AP(I,J,K)*VOL+AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K))/RELAX(NF)
				CON(I,J,K)=CON(I,J,K)*VOL+REL*AP(I,J,K)*V(I,J,K)
				DV(I,J,K)= VOL/YDIF(J)   
				CON(I,J,K)=CON(I,J,K)+DV(I,J,K)*(P(I,J-1,K)-P(I,J,K)) 
	!			DV(I,J,K)= DV(I,J,K)/AP(I,J,K)  !SIMPLE
	  DV(I,J,K)=DV(I,J,K)/(AP(I,J,K)-AIM(I,J,K)-AIP(I,J,K)-AJM(I,J,K)-AJP(I,J,K)-AKM(I,J,K)-AKP(I,J,K))  !SIMPLEC	 
			ENDDO
		ENDDO
	ENDDO 
		  
 CALL  SOLVE 
ENDIF

ENDIF




 ! COEFICIENTES PARA A EQUACAO DE W -----------------------------------------
 NF=3
IF(LSOLVE(NF))THEN
		IST=2
		JST=2
		KST=3
		CALL GAMSOR
		REL=1.D0-RELAX(NF)
		DO K=3,N2
			DO I=2,L2
				FL= ZCVK(K)*XCV(I)*V(I,2,K)*RHO(I,1,K)
				FLM=ZCVKP(K-1)*XCV(I)*V(I,2,K-1)*RHO(I,1,K-1)
				FLOW=R(1)*(FL+FLM)
			DIFF=(ZCVK(K)*GAM(I,1,K)+ZCVKP(K-1)*GAM(I,1,K-1))*XCV(I)* R(1)/YDIF(2)
				CALL DIFLOW
  AJM(I,2,K)=ACOF+DMAX1(0.D0,FLOW)
			ENDDO
		ENDDO
		DO J=2,M2
			DO I=2,L2
				FLOW=XCV(I)*YCVR(J)*W(I,J,2)*RHO(I,J,1)
				DIFF=GAM(I,J,1)*XCV(I)*YCVR(J)/ZCV(2)
				CALL DIFLOW
				AKM(I,J,3)=ACOF+DMAX1(0.D0,FLOW)
			ENDDO
		ENDDO
		DO K=3,N2
			DO J=2,M2
				FL= ZCVK(K)*YCV(J)*U(2,J,K)*RHO(1,J,K)
				FLM=ZCVKP(K-1)*YCV(J)*U(2,J,K-1)*RHO(1,J,K-1)
				FLOW=FL+FLM
			DIFF=(ZCVK(K)*GAM(1,J,K)+ZCVKP(K-1)*GAM(1,J,K-1))*YCV(J)/(XDIF(2)*SX(J))
				CALL DIFLOW
				AIM(2,J,K)=ACOF+DMAX1(0.D0,FLOW)
				DO I=2,L2
				 IF(I.NE.L2)THEN
			 FL=ZCVK(K)*YCV(J)*U(I+1,J,K)*(FX(I+1)*RHO(I+1,J,K)+FXM(I+1)*RHO(I,J,K))
			 FLM=ZCVKP(K-1)*YCV(J)*U(I+1,J,K-1)*(FX(I+1)*RHO(I+1,J,K-1)+FXM(I+1)*RHO(I,J,K-1))
	 GM=GAM(I,J,K)*GAM(I+1,J,K)/(XCV(I)*GAM(I+1,J,K)+XCV(I+1)*GAM(I,J,K)+1.D-30)*ZCVK(K)*YCV(J)
		 GMM=GAM(I,J,K-1)*GAM(I+1,J,K-1)/(XCV(I)*GAM(I+1,J,K-1)+XCV(I+1)*GAM(I,J,K-1)+1.D-30)*ZCVKP(K-1)*YCV(J)
			 DIFF=2.D0*(GM+GMM)/SX(J)
				 ELSE
  	 FL=  ZCVK(K)*YCV(J)*U(L1,J,K)*RHO(L1,J,K)
			 FLM= ZCVKP(K-1)*YCV(J)*U(L1,J,K-1)*RHO(L1,J,K-1)
		 DIFF=(ZCVK(K)*GAM(L1,J,K)+ZCVKP(K-1)*GAM(L1,J,K-1))*YCV(J)/(XDIF(L1)*SX(J))
				 ENDIF
   FLOW=FL+FLM
				 CALL DIFLOW
				 AIM(I+1,J,K)=ACOF+DMAX1(0.D0,FLOW)
				 AIP(I,J,K)=AIM(I+1,J,K)-FLOW
				 IF(J.NE.M2)THEN
				 FL=ZCVK(K)*XCV(I)*V(I,J+1,K)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))
			 FLM=ZCVKP(K-1)*XCV(I)*V(I,J+1,K-1)*(FY(J+1)*RHO(I,J+1,K-1)+FYM(J+1)*RHO(I,J,K-1))
	 GM=GAM(I,J,K)*GAM(I,J+1,K)/(YCV(J)*GAM(I,J+1,K)+YCV(J+1)*GAM(I,J,K)+1.D-30)*ZCVK(K)*XCV(I)
		 GMM=GAM(I,J,K-1)*GAM(I,J+1,K-1)/(YCV(J)*GAM(I,J+1,K-1)+YCV(J+1)*GAM(I,J,K-1)+1.D-30)*ZCVKP(K-1)*XCV(I)
			 DIFF=2.D0*(GM+GMM)*RMN(J+1)
				 ELSE
  	 FL=  ZCVK(K)*XCV(I)*V(I,M1,K)*RHO(I,M1,K)
			 FLM= ZCVKP(K-1)*XCV(I)*V(I,M1,K-1)*RHO(I,M1,K-1)
		 DIFF=(ZCVK(K)*GAM(I,M1,K)+ZCVKP(K-1)*GAM(I,M1,K-1))*XCV(I)*RMN(M1)/YDIF(M1)
				 ENDIF
   FLOW=RMN(J+1)*(FL+FLM)
				 CALL DIFLOW
				 AJM(I,J+1,K)=ACOF+DMAX1(0.D0,FLOW)
				 AJP(I,J,K)=  AJM(I,J+1,K)-FLOW
				 IF(K.NE.N2)THEN
				 FL= W(I,J,K)*(FZ(K)*RHO(I,J,K)+FZM(K)*RHO(I,J,K-1))
	 FLP=W(I,J,K+1)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
			 FLOW=XCV(I)*YCVR(J)*.5D0*(FL+FLP)
			 DIFF=XCV(I)*YCVR(J)*GAM(I,J,K)/ZCV(K)
				 ELSE
     FLOW=XCV(I)*YCVR(J)*W(I,J,N1)*RHO(I,J,N1)
			 DIFF=XCV(I)*YCVR(J)*GAM(I,J,N1)/ZCV(N2)
     ENDIF
   CALL DIFLOW
				 AKM(I,J,K+1)=ACOF+DMAX1(0.D0,FLOW)
				 AKP(I,J,K)=  AKM(I,J,K+1)-FLOW
				 VOL=YCVR(J)*XCV(I)*ZCVS(K)
				 APT=(RHO(I,J,K)*ZCVK(K)+RHO(I,J,K-1)*ZCVKP(K-1))/(ZCVS(K)*DT)
				 AP(I,J,K)= AP(I,J,K)-APT
 				 CON(I,J,K)=CON(I,J,K)+APT*W(I,J,K)
! 				CON(I,J,K)=CON(I,J,K)+APT*W0(I,J,K)
		 AP(I,J,K)=(-AP(I,J,K)*VOL+AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K))/RELAX(NF)
				 CON(I,J,K)=CON(I,J,K)*VOL+REL*AP(I,J,K)*W(I,J,K)
				 DW(I,J,K)= VOL/ZDIF(K)
				 CON(I,J,K)=CON(I,J,K)+DW(I,J,K)*(P(I,J,K-1)-P(I,J,K))		 
!				 DW(I,J,K)= DW(I,J,K)/AP(I,J,K) !SIMPLE
  DW(I,J,K)=DW(I,J,K)/(AP(I,J,K)-AIM(I,J,K)-AIP(I,J,K)-AJM(I,J,K)-AJP(I,J,K)-AKM(I,J,K)-AKP(I,J,K))  !SIMPLEC

			     
			     
		ENDDO
	ENDDO
ENDDO

 IF(LPBC(NF)) CALL  SOLVE_TDMA_PERIODIC 
 IF(.NOT.LPBC(NF)) CALL  SOLVE 


ENDIF

			     

 
  
 ! COEFICIENTES PARA A EQUACAO DA CORRECAO DA PRESSAO -----------------------
NF=4  

IF(LPBC(NF)) THEN
IF(.NOT.LSOLVE(NF)) GO TO 500  
        IST=2
        JST=2     
        KST=2
        CALL GAMSOR
        SMAX=0.D0  
        SSUM=0.D0 
        SMAXNOR=0.D0 
        DO 410 K=2,N2
        DO 410 J=2,M2    
        DO 410 I=2,L2   
        VOL=YCVR(J)*XCV(I)*ZCV(K)      !busca na gansor algum termo...
410        CON(I,J,K)=CON(I,J,K)*VOL      !CON foram ZERADO NA SOLVE...

        DO 402 K=2,N2
        DO 402 I=2,L2    
        ARHO=R(1)*XCV(I)*ZCV(K)*RHO(I,1,K) 
        CON(I,2,K)=CON(I,2,K)+ARHO*V(I,2,K) 
402        AJM(I,2,K)=0.D0  

        DO 408 I=2,L2
        DO 408 J=2,M2
        ARHO=XCV(I)*YCVR(J)*RHO(I,J,1)
        CON(I,J,2)=CON(I,J,2)+ARHO*W(I,J,2)
408        AKM(I,J,2)=0.D0

        DO 403 K=2,N2
        DO 403 J=2,M2 
        DO 403 I=2,L2  
        IM=I-1
        IP=I+1
        IF(I.EQ.2)IM=L2
        IF(I.EQ.L2)IP=IST
        ARHO=YCV(J)*ZCV(K)*(FX(IP)*RHO(IP,J,K)+FXM(IM)*RHO(I,J,K))   
        FLOW=ARHO*U(IP,J,K)   
        CON(I,J,K)=  CON(I,J,K)-FLOW   
        CON(IP,J,K)=CON(IP,J,K)+FLOW     
        AIP(I,J,K)=  ARHO*DU(IP,J,K)  
        AIM(IP,J,K)=AIP(I,J,K)     
        IF(J.EQ.M2) GO TO 406
        ARHO=ZCV(K)*XCV(I)*RMN(J+1)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))
        FLOW=ARHO*V(I,J+1,K)   
        CON(I,J,K)=  CON(I,J,K)-FLOW   
        CON(I,J+1,K)=CON(I,J+1,K)+FLOW     
        AJP(I,J,K)=  ARHO*DV(I,J+1,K)  
        AJM(I,J+1,K)=AJP(I,J,K)     
        GO TO         407  
406          ARHO=ZCV(K)*XCV(I)*RMN(M1)*RHO(I,M1,K)   
        CON(I,J,K)=CON(I,J,K)-ARHO*V(I,M1,K)
        AJP(I,J,K)=0.D0
407         IF(K.EQ.N2) GO TO 409
        ARHO=YCVR(J)*XCV(I)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
        FLOW=ARHO*W(I,J,K+1)
        CON(I,J,K)=  CON(I,J,K)-FLOW
        CON(I,J,K+1)=CON(I,J,K+1)+FLOW
        AKP(I,J,K)=  ARHO*DW(I,J,K+1)
        AKM(I,J,K+1)=AKP(I,J,K)
        GO TO         411
409         ARHO=YCVR(J)*XCV(I)*RHO(I,J,N1)
        CON(I,J,K)=CON(I,J,K)-ARHO*W(I,J,N1)
        AKP(I,J,K)=0.D0
411         CONTINUE
403         CONTINUE
        
DO 433 K=2,N2
DO 433 J=2,M2 
DO 433 I=2,L2 
        AP(I,J,K)= AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K)
        PC(I,J,K)=0.D0  
        SMAX=DMAX1(SMAX,DABS(CON(I,J,K)))
        SSUM=SSUM+CON(I,J,K)
433        CONTINUE
        CALL SOLVE_TDMA_PERIODIC
DO 501 K=2,N2                 !CORRECAO DA PRESSAO E VELOCIDADES
DO 501 J=2,M2    
DO 501 I=2,L2  
        IM=I-1
        IF(I.EQ.2)IM=L2  
        P(I,J,K)=P(I,J,K)+PC(I,J,K)*RELAX(NP)    
        U(I,J,K)=U(I,J,K)+DU(I,J,K)*(PC(IM,J,K)-PC(I,J,K))   
        IF(J.NE.2) V(I,J,K)=V(I,J,K)+DV(I,J,K)*(PC(I,J-1,K)-PC(I,J,K))   
        IF(K.NE.2) W(I,J,K)=W(I,J,K)+DW(I,J,K)*(PC(I,J,K-1)-PC(I,J,K))    
501        CONTINUE 
  
500        CONTINUE 
 



!VAI RESOLVER SEM USAR PERIODIC
ELSE 
   
IF(LSOLVE(NF))THEN
		IST=2
		JST=2     
		KST=2
		CALL GAMSOR
		SMAX=0.D0  
		SSUM=0.D0 
		SMAXNOR=0.D0 
		DO K=2,N2
			DO J=2,M2    
				DO I=2,L2   
					VOL=YCVR(J)*XCV(I)*ZCV(K)      !busca na gansor algum termo...
					CON(I,J,K)=CON(I,J,K)*VOL      !CON foram ZERADO NA SOLVE...
				ENDDO
			ENDDO
		ENDDO
		DO K=2,N2
			DO I=2,L2    
				ARHO=R(1)*XCV(I)*ZCV(K)*RHO(I,1,K) 
				CON(I,2,K)=CON(I,2,K)+ARHO*V(I,2,K) 
				AJM(I,2,K)=0.D0  
			ENDDO
		ENDDO
		DO I=2,L2
			DO J=2,M2
				ARHO=XCV(I)*YCVR(J)*RHO(I,J,1)
				CON(I,J,2)=CON(I,J,2)+ARHO*W(I,J,2)
				AKM(I,J,2)=0.D0
			ENDDO
		ENDDO
		DO K=2,N2
		 DO J=2,M2  
		ARHO=YCV(J)*ZCV(K)*RHO(1,J,K) 
		CON(2,J,K)=CON(2,J,K)+ARHO*U(2,J,K) 
		AIM(2,J,K)=0.D0  
			 DO I=2,L2     
		IF(I.NE.L2) THEN 
					ARHO=YCV(J)*ZCV(K)*(FX(I+1)*RHO(I+1,J,K)+FXM(I+1)*RHO(I,J,K))     
					FLOW=ARHO*U(I+1,J,K)   
					CON(I,J,K)=  CON(I,J,K)-FLOW   
					CON(I+1,J,K)=CON(I+1,J,K)+FLOW     
					AIP(I,J,K)=  ARHO*DU(I+1,J,K)  
					AIM(I+1,J,K)=AIP(I,J,K)  						   
		ELSE  
  	ARHO=YCV(J)*ZCV(K)*RHO(L1,J,K)     
					CON(I,J,K)=CON(I,J,K)-ARHO*U(L1,J,K)     
					AIP(I,J,K)=0.D0 
				ENDIF
  	  IF(J.NE.M2) THEN  
					ARHO=ZCV(K)*XCV(I)*RMN(J+1)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))
					FLOW=ARHO*V(I,J+1,K)   
					CON(I,J,K)=  CON(I,J,K)-FLOW   
					CON(I,J+1,K)=CON(I,J+1,K)+FLOW     
					AJP(I,J,K)=  ARHO*DV(I,J+1,K)  
					AJM(I,J+1,K)=AJP(I,J,K)     
		ELSE  
  	ARHO=ZCV(K)*XCV(I)*RMN(M1)*RHO(I,M1,K)   
					CON(I,J,K)=CON(I,J,K)-ARHO*V(I,M1,K)
					AJP(I,J,K)=0.D0
				ENDIF  
  	  IF(K.NE.N2) THEN
					ARHO=YCVR(J)*XCV(I)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
					FLOW=ARHO*W(I,J,K+1)
					CON(I,J,K)=  CON(I,J,K)-FLOW
					CON(I,J,K+1)=CON(I,J,K+1)+FLOW
					AKP(I,J,K)=  ARHO*DW(I,J,K+1)
					AKM(I,J,K+1)=AKP(I,J,K)
		ELSE
  	ARHO=YCVR(J)*XCV(I)*RHO(I,J,N1)
					CON(I,J,K)=CON(I,J,K)-ARHO*W(I,J,N1)
					AKP(I,J,K)=0.D0
    ENDIF
  	  AP(I,J,K)= AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K)
		PC(I,J,K)=0.D0  
		   
		SMAX=DMAX1(SMAX,DABS(CON(I,J,K)))	  
		SSUM=SSUM+CON(I,J,K)

          ENDDO
	ENDDO    
  ENDDO 

 !-----------------------------------------------------------------------

 CALL  SOLVE 


		DO K=2,N2		 !CORRECAO DA PRESSAO E VELOCIDADES
		 DO J=2,M2    
			DO I=2,L2    
				P(I,J,K)=P(I,J,K)+PC(I,J,K)*RELAX(NP)    
				IF(I.NE.2) U(I,J,K)=U(I,J,K)+DU(I,J,K)*(PC(I-1,J,K)-PC(I,J,K))   
				IF(J.NE.2) V(I,J,K)=V(I,J,K)+DV(I,J,K)*(PC(I,J-1,K)-PC(I,J,K))   
				IF(K.NE.2) W(I,J,K)=W(I,J,K)+DW(I,J,K)*(PC(I,J,K-1)-PC(I,J,K))    
			ENDDO
		 ENDDO
		ENDDO 

ENDIF  
 SSUM=ABS(SSUM) 
ENDIF



 ! COEFICIENTES PARA OUTRAS EQUACOES ----------------------------------------
IST=2 
JST=2
KST=2

!DO 600 N=5,8 !NFMAX
DO  N=5,8 !NFMAX
        NF=N
  IF(LSOLVE(NF)) THEN 

 F0(2:L2,2:M2,2)=F(2:L2,2:M2,2,NF)  !PARA AVALIAR ERRO RELATIVO

        IF(LPBC(NF)) THEN   !SE NÃO FOR PERIODIC, SAI DAQUI
        CALL SETUP1_PERIODIC  !ACERTA OS COEFICIENTES, CASO NF ANTERIOR FOR NÃO PERIODIC


        CALL GAMSOR
        REL=1.D0-RELAX(NF)     
        DO 602 K=2,N2
        DO 602 I=2,L2   
        AREA=ZCV(K)*XCV(I)*R(1)
        FLOW=AREA*V(I,2,K)*RHO(I,1,K)
        DIFF=AREA*GAM(I,1,K)/YDIF(2)
        CALL DIFLOW
602        AJM(I,2,K)=ACOF+DMAX1(0.D0,FLOW) 

        DO 608 J=2,M2
        DO 608 I=2,L2
        AREA=YCVR(J)*XCV(I)
        FLOW=AREA*W(I,J,2)*RHO(I,J,1)
        DIFF=AREA*GAM(I,J,1)/ZDIF(2)
        CALL DIFLOW
608        AKM(I,J,2)=ACOF+DMAX1(0.D0,FLOW)


        DO  K=2,N2
        DO  J=2,M2   
        DO  I=2,L2   
        IP=I+1
        IF(I.EQ.L2)IP=IST        
        AREA=YCV(J)*ZCV(K)
        FLOW=AREA*U(IP,J,K)*(FX(IP)*RHO(IP,J,K)+FXM(IP)*RHO(I,J,K))  
        DIFF=AREA*2.D0*GAM(I,J,K)*GAM(IP,J,K)/((XCV(I)*GAM(IP,J,K)+XCV(IP)*GAM(I,J,K)+1.D-30)*SX(J))
        CALL DIFLOW   
        AIM(IP,J,K)=ACOF+DMAX1(0.D0,FLOW)
        AIP(I,J,K)=  AIM(IP,J,K)-FLOW
        AREA=ZCV(K)*XCV(I)*RMN(J+1)
        IF(J.EQ.M2) GO TO 606  
        FLOW=AREA*V(I,J+1,K)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))  
        DIFF=AREA*2.D0*GAM(I,J,K)*GAM(I,J+1,K)/(YCV(J)*GAM(I,J+1,K)+YCV(J+1)*GAM(I,J,K)+1.D-30)
        GO TO 607  
606        FLOW=AREA*V(I,M1,K)*RHO(I,M1,K)  
        DIFF=AREA*GAM(I,M1,K)/YDIF(M1)     
607        CALL DIFLOW
        AJM(I,J+1,K)=ACOF+DMAX1(0.D0,FLOW)
        AJP(I,J,K)=  AJM(I,J+1,K)-FLOW 
        AREA=XCV(I)*YCVR(J)
        IF(K.EQ.N2) GO TO 609
        FLOW=AREA*W(I,J,K+1)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
        DIFF=AREA*2.D0*GAM(I,J,K)*GAM(I,J,K+1)/(ZCV(K)*GAM(I,J,K+1)+ZCV(K+1)*GAM(I,J,K)+1.D-30)
        GO TO 610
609        FLOW=AREA*W(I,J,N1)*RHO(I,J,N1)
        DIFF=AREA*GAM(I,J,N1)/ZDIF(N1)
610        CALL DIFLOW
        AKM(I,J,K+1)=ACOF+DMAX1(0.D0,FLOW)
        AKP(I,J,K)=  AKM(I,J,K+1)-FLOW
        VOL=YCVR(J)*XCV(I)*ZCV(K)    
        APT=RHO(I,J,K)/DT   

        AP(I,J,K)= AP(I,J,K)-APT 
         CON(I,J,K)=CON(I,J,K)+APT*F(I,J,K,NF) 

ENDDO
ENDDO
ENDDO



DO  K=2,N2
DO  J=2,M2   
DO  I=2,L2 
        VOL=YCVR(J)*XCV(I)*ZCV(K)                                 
        AP(I,J,K)=(-AP(I,J,K)*VOL+AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K))/RELAX(NF)
        CON(I,J,K)=CON(I,J,K)*VOL+REL*AP(I,J,K)*F(I,J,K,NF) 
 
                                    
                ENDDO
        ENDDO
ENDDO

    CALL SOLVE_TDMA_PERIODIC

 ENDIF !FIM DO IF DO LPBC(NF)
!------------------------------------------------------------------

 IF(.NOT.LPBC(NF)) THEN   !SE NÃO FOR PERIODIC, SAI DAQUI
        CALL SETUP1 !COEFICIENTES PARA NÃO PERIODIC

		CALL GAMSOR
		REL=1.D0-RELAX(NF)     
		DO K=2,N2
			DO I=2,L2   
				AREA=ZCV(K)*XCV(I)*R(1)
				FLOW=AREA*V(I,2,K)*RHO(I,1,K)
				DIFF=AREA*GAM(I,1,K)/YDIF(2)
				CALL DIFLOW
				AJM(I,2,K)=ACOF+DMAX1(0.D0,FLOW) 
			ENDDO
		ENDDO
		DO J=2,M2
			DO I=2,L2
				AREA=YCVR(J)*XCV(I)
				FLOW=AREA*W(I,J,2)*RHO(I,J,1)
				DIFF=AREA*GAM(I,J,1)/ZDIF(2)
!EM Z	1
!IF(NF.EQ.8) DIFF=FATORGAMTZ* AREA*GAM(I,J,1)/ZDIF(2)
!IF(NF.EQ.8) DIFF=0.d0   
				CALL DIFLOW
				AKM(I,J,2)=ACOF+DMAX1(0.D0,FLOW)
			ENDDO
		ENDDO
		DO K=2,N2
			DO J=2,M2   
				FLOW=YCV(J)*ZCV(K)*U(2,J,K)*RHO(1,J,K)    
				DIFF=YCV(J)*ZCV(K)*GAM(1,J,K)/(XDIF(2)*SX(J))    
				CALL DIFLOW    
				AIM(2,J,K)=ACOF+DMAX1(0.D0,FLOW)

				DO I=2,L2    
					IF(I.NE.L2) THEN  
						AREA=YCV(J)*ZCV(K)
						FLOW=AREA*U(I+1,J,K)*(FX(I+1)*RHO(I+1,J,K)+FXM(I+1)*RHO(I,J,K))  
				DIFF=AREA*2.D0*GAM(I,J,K)*GAM(I+1,J,K)/((XCV(I)*GAM(I+1,J,K)+XCV(I+1)*GAM(I,J,K)+1.D-30)*SX(J))

					ELSE
						FLOW=YCV(J)*ZCV(K)*U(L1,J,K)*RHO(L1,J,K) 
						DIFF=YCV(J)*ZCV(K)*GAM(L1,J,K)/(XDIF(L1)*SX(J)) 
  
					ENDIF
  						CALL DIFLOW     
						AIM(I+1,J,K)=ACOF+DMAX1(0.D0,FLOW)
						AIP(I,J,K)=  AIM(I+1,J,K)-FLOW
						AREA=ZCV(K)*XCV(I)*RMN(J+1)
				     
					IF(J.NE.M2) THEN  
						FLOW=AREA*V(I,J+1,K)*(FY(J+1)*RHO(I,J+1,K)+FYM(J+1)*RHO(I,J,K))  
						DIFF=AREA*2.D0*GAM(I,J,K)*GAM(I,J+1,K)/(YCV(J)*GAM(I,J+1,K)+YCV(J+1)*GAM(I,J,K)+1.D-30)
                                       ELSE  
						FLOW=AREA*V(I,M1,K)*RHO(I,M1,K)  
						DIFF=AREA*GAM(I,M1,K)/YDIF(M1)    
					ENDIF
  					CALL DIFLOW
					AJM(I,J+1,K)=ACOF+DMAX1(0.D0,FLOW)
					AJP(I,J,K)=  AJM(I,J+1,K)-FLOW 

					AREA=XCV(I)*YCVR(J)
					IF(K.NE.N2) THEN
						FLOW=AREA*W(I,J,K+1)*(FZ(K+1)*RHO(I,J,K+1)+FZM(K+1)*RHO(I,J,K))
						DIFF=AREA*2.D0*GAM(I,J,K)*GAM(I,J,K+1)/(ZCV(K)*GAM(I,J,K+1)+ZCV(K+1)*GAM(I,J,K)+1.D-30)
!EM Z	2					
!IF(NF.EQ.8) DIFF=FATORGAMTZ*  AREA*2.D0*(VISCON/SCH)/(ZCV(K)+ZCV(K+1)+1.D-30)   
!IF(NF.EQ.8) DIFF=0.d0
					ELSE
						FLOW=AREA*W(I,J,N1)*RHO(I,J,N1)
						DIFF=AREA*GAM(I,J,N1)/ZDIF(N1)
!EM Z	3	
!IF(NF.EQ.8) DIFF=FATORGAMTZ* AREA*(VISCON/SCH)/ZDIF(N1)   
!IF(NF.EQ.8) DIFF=0.d0
					ENDIF
  					CALL DIFLOW
					AKM(I,J,K+1)=ACOF+DMAX1(0.D0,FLOW)
					AKP(I,J,K)=  AKM(I,J,K+1)-FLOW

					VOL=YCVR(J)*XCV(I)*ZCV(K)    
					APT=RHO(I,J,K)/DT    
					AP(I,J,K)= AP(I,J,K)-APT 
					
!					IF(N.EQ.5)THEN     !PARA O TRANSIENTE
!						CON(I,J,K)=CON(I,J,K)+APT*T0(I,J,K) 
!					ELSE   
						CON(I,J,K)=CON(I,J,K)+APT*F(I,J,K,NF) 
! 					END IF
				
				AP(I,J,K)=(-AP(I,J,K)*VOL+AIP(I,J,K)+AIM(I,J,K)+AJP(I,J,K)+AJM(I,J,K)+AKP(I,J,K)+AKM(I,J,K))/RELAX(NF)
						CON(I,J,K)=CON(I,J,K)*VOL+REL*AP(I,J,K)*F(I,J,K,NF)			

		ENDDO
	ENDDO
ENDDO


CALL  SOLVE 

ENDIF !!FIM DO IF DA LPBC(NF)


!**************************
!ERRO RELATIVO

AMAX_F=MAXVAL(ABS(F(2:L2,2:M2,2,NF)))
EA=MAXVAL(ABS( F(2:L2,2:M2,2,NF)-F0(2:L2,2:M2,2) ) )
ER(NF)=EA/AMAX_F
   
111 FORMAT(A6,I6,A4,I2,A18,1PE10.2)

!---------------------------------------------- 
!***************************************************************************

ENDIF !FIM DO IF DA LSOLVE

END DO   !FIM DO LOOP DAS NF 



731 FORMAT(1X,'Variables = SSUM,SMAX,ER(6),ER(7),ER(8)')
732 FORMAT(1P5E8.2)

            
 IF( ((SSUM.LT.TOL).AND.(ER(6).LT.TOL_K).AND.(ER(7).LT.TOL_E))) THEN
           PRINT*,"PROGRAMA TERMINOU CÁLCULOS E PRECISAO REQUERIDA EM ",ITER," ITERAÇOES" 
                 LSTOP=.TRUE.
 ENDIF

!   
IF(MOD(ITER,250).EQ.0) THEN
  PRINT*,'ITER= ',ITER
  print*,'gam(I10,2,2)=',gam(I10,2,2),' GAM(I10,4,2)=',GAM(I10,4,2)
  IF(LSOLVE(6)) WRITE(*,2017) "SSUM=",SSUM," SMAX=",SMAX," ER(6)=",ER(6)," ER(7)=",ER(7) 
ENDIF


2017   FORMAT(A10,1PE10.2, A10,1PE10.2, A10,1PE10.2, A10,1PE10.2)
2018   FORMAT(A10,1PE10.2)

!-------------------------------------------------------------------------


!-------------------------------------------------------------------------
!IF((SSUM.LE.TOL).AND.(ERROT.GT.TOL_T)) THEN
!PRINT*,'ATINGIU A CONVERGENCIA ANTES DO NUMERO MAXIMO DE ITERAÇÕES'
!        LSTOP=.TRUE.  
!ENDIF        


IF(ITER.GE.LAST) THEN 
        LSTOP=.TRUE.  
        PRINT*,"PROGRAMA TERMINOU CÁLCULOS MAS NAO ATINGIU A PRECISAO REQUERIDA" 
        
        WRITE(*, *)"ITER: ", ITER
        WRITE(*, *)"Tempo simulado: ", LAST*DT,"SEG"
      write(161,2023) 'NUMERO DE ITERACOES=', ITER
END IF
2023   FORMAT(A20,I6)
TIME=TIME+DT    
ITER=ITER+1

RETURN  
END
 !************************************************************************

SUBROUTINE SUPPLY
 !  ---------------------------------------------------------------------   
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)      !   
LOGICAL LPRINT 
 !-------------------------------------------------------------------------     
COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&
YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)
COMMON /CONC/xdeg,ydeg,ixdeg,ixdeg2,jydeg,ixp,jyp,ixp2,i1,i4,i6,i10,iuref,juref
COMMON/CONST_MOD/U_MED, RUG_SOLO,A_INTENSITY

DIMENSION U(NI,NJ,NK),V(NI,NJ,NK),W(NI,NJ,NK),PC(NI,NJ,NK) 
DIMENSION ZM(NK) !VETOR TEMPORARIO
EQUIVALENCE(F(1,1,1,1),U(1,1,1)),(F(1,1,1,2),V(1,1,1)),(F(1,1,1,3),W(1,1,1)),(F(1,1,1,4),PC(1,1,1))
 !        EQUIVALENCE (F(1,1,1,5),T(1,1,1))
 !----------------------------------------------------------------------
   10 FORMAT(26(1H*),3X,A10,3X,26(1H*))   
   20 FORMAT(1X,4H I =,I6,6I9)     
   30 FORMAT(1X,1HJ)   
   40 FORMAT(1X,I2,3X,7(1PE9.2))   
   50 FORMAT(1X,1H )  
   51 FORMAT(1X,'I =',2X,7(I4,5X)) 
   52 FORMAT(1X,'X =',7(1PE9.2))   
   54 FORMAT(1X,'J =',2X,7(I4,5X)) 
   55 FORMAT(1X,'Y =',7(1PE9.2))   
   56 FORMAT(1X,'K =',2X,7(I4,5X))
   57 FORMAT(1X,'Z =',7(1PE9.2))
   58 FORMAT(26X,4H K =,I6,6I9)
 !-------------------------------------------------------------------------
ENTRY UGRID
!WRITE(*,*)'IMPRIMIR MALHA? 1=SIM, 0=NA0'
!READ(*,*)IMPRIMIR

XU(2)=0.D0
 EMDX=1.4D0
   DO I=3,L1
 	     XU(I)=(XL)*(DFLOAT(I-2)/DFLOAT(L1-2))**EMDX
   ENDDO


!////////////////////

irefy=1
inserir=0
YV(2)=0.D0                  !ver linha 3778

if(irefy.eq.0) then
DY=YL/DFLOAT(M1-2)   
DO J=3,M1     
     YV(J)=YV(J-1)+DY 
ENDDO

else
!EMDY=1.8D0
!  DO J=3,M1
!	     YV(J)=YL*(DFLOAT(J-2)/DFLOAT(M1-2))**EMDY
!             if(yv(j).le.ydeg) jydeg=j
!             if((yv(j)-ydeg).le.0.5*(YL-ydeg)) juref=j
!  ENDDO


 DO 106 J=3,M1 
      beta1=1.6
      psi=(J-2)/FLOAT(M1-2)
      YV(J)=(YL)/2.*(1.-tanh(beta1*(1.-2*psi))/tanh(beta1))
  106 CONTINUE 
endif 

  DO J=2,M2	
        PRINT*,'j=',j,'YV(J)=',YV(J),'YDIF=YV(J+1)-YV(J)=',YV(J+1)-YV(J)
  ENDDO
!************************************

ZW(2)=0.D0
!malha uniforme
IF(N1.EQ.3) THEN 
		KC=2 ! pARA O CASO 2D
               ZW(3)=ZL
ELSE
!!!!!PARA O CASO 3D
DZ=ZL/DFLOAT(N1-2)
DO K=3,N1
        ZW(K)=ZW(K-1)+DZ
ENDDO

!***************************
!malha NÃO-uniforme em Z
!***************************

!NV=N1-2

!NV2=NV/2
!EMDZ=2.0   			!digite fator de refinamento
!DO  K=1,NV2
!	zi=(DFLOAT(K)/DFLOAT(NV2))**emdz
!  ZM(K)=tan(zi)/tan(1.D0) 	
!ENDDO                        
!Z(1)=-1.D0
!DO K=1,NV2
!	KK=(NV2)-K +1
!	z(K)=-ZM(KK)
!ENDDO
!z(NV2+1)=0.D0
!DO K=1,NV2
!	z(K+NV2+1)=ZM(K)
!ENDDO

!inserir=1
!IF(INSERIR.EQ.1) THEN
! ZL1=(ZL-0.04502D0)
! DO K=1,NV+1
!  ZW(K+1)=0.5d0*(z(K) +1.D0)*ZL1
! ENDDO
!***************************

!K_MESH=0             !não faz sentido se n1=3
!Z_MEIO=(ZL/2.D0)
!print*,'Z_MEIO=',Z_MEIO
!read(*,*)
!	DO K=3,N1
!	   IF ((ZW(K).GE.Z_MEIO).AND.(K_MESH.EQ.0)) THEN 
!             DO KK=N1, K,-1
!                ZW(KK+1)= ZW(KK)+0.04502D0
!             ENDDO  
!        		KC=K
!            K_MESH=1
!          ENDIF
!        ENDDO
!         N1=N1+1 
!ENDIF
ENDIF      



print*,'valores de l1,m1,n1 apos inserir fonte',L1,M1,N1


RETURN 
 !-------------------------------------------------------------------------
ENTRY PRINT
PRINT*, 'ENTROU NA PRINT'
!IF(LPRINT(NP)) THEN  
!Linhas de corrente para o caso 2d
      IF(N1.eq.3) THEN
		F(2,2,2,3)=0.D0	 ! CALCULO DA FUNCAO DE CORRENTE
		DO I=2,L1
		 IF(I.NE.2)F(I,2,2,3)=F(I-1,2,2,3)-RHO(I-1,1,2)*V(I-1,2,2)*R(1)*XCV(I-1)
		 DO J=3,M1
				RHOM=FX(I)*RHO(I,J-1,2)+FXM(I)*RHO(I-1,J-1,2)
   				F(I,J,2,3)=F(I,J-1,2,3)+RHOM*U(I,J-1,2)*YCV(J-1)
		 ENDDO
		ENDDO
      ENDIF
   
 ! CONSTROI AS PRESSOES NAS FRONTEIRAS POR EXTRAPOLACAO ---------------------
                DO K=2,N2
                        DO J=2,M2   
                                P(1,J,K)= (P(2,J,K)*XCVS(3)-P(3,J,K)*XDIF(2))/XDIF(3)
                                P(L1,J,K)=(P(L2,J,K)*XCVS(L2)-P(L3,J,K)*XDIF(L1))/XDIF(L2)
                        ENDDO
                ENDDO
                DO K=2,N2
                        DO I=2,L2    
                                P(I,1,K)= (P(I,2,K)*YCVS(3)-P(I,3,K)*YDIF(2))/YDIF(3)
                                P(I,M1,K)=(P(I,M2,K)*YCVS(M2)-P(I,M3,K)*YDIF(M1))/YDIF(M2)
                               !  P(I,1,K)= P(I,M2,K)
                        ENDDO
                ENDDO
                DO J=2,M2
                        DO I=2,L2
                                P(I,J,1)= (P(I,J,2)*ZCVS(3)-P(I,J,3)*ZDIF(2))/ZDIF(3)
                                P(I,J,N1)=(P(I,J,N2)*ZCVS(N2)-P(I,J,N3)*ZDIF(N1))/ZDIF(N2)
                        ENDDO
                ENDDO

         !        DO I=2,L2
         !               PRINT*,'1 - P(I,2,2)=', P(I,2,2)
         !       ENDDO

                P(1,1,1)=   P(2,1,1)+P(1,2,1)+P(1,1,2)-P(2,2,2)
                P(L1,1,1)=  P(L2,1,1)+P(L1,2,1)+P(L1,1,2)-P(L2,2,2)
                P(1,M1,1)=  P(2,M1,1)+P(1,M2,1)+P(1,M1,2)-P(2,M2,2)
                P(L1,M1,1)= P(L2,M1,1)+P(L1,M2,1)+P(L1,M1,2)-P(L2,M2,2)
                P(1,1,N1)=  P(1,1,N2)+P(1,2,N1)+P(2,1,N1)-P(2,2,N2)
                P(L1,1,N1)= P(L1,1,N2)+P(L1,2,N1)+P(L2,1,N1)-P(L2,2,N2)
                P(1,M1,N1)= P(1,M2,N1)+P(1,M1,N2)+P(2,M1,N1)-P(2,M2,N2)
                P(L1,M1,N1)=P(L1,M2,N1)+P(L1,M1,N2)+P(L2,M1,N1)-P(L2,M2,N2)

                print*,'antesP(L2,INT(m2/2),2) =', P(L2,INT(m2/2),2)


   PREF= P(L2,INT(m2/2),2)

          PRINT*,'PREF=',PREF
               k=2
                        DO J=1,M1   
                                DO I=1,L1    
                                if(PREF.lt.0)    P(I,J,K)=P(I,J,K)+abs(PREF)
                                if(PREF.gt.0)    P(I,J,K)=P(I,J,K)-abs(PREF)
                                ENDDO
                        ENDDO


                                print*,'depois P(L2,INT(m2/2),2) =', P(L2,INT(m2/2),2)
  !              DO I=2,L2
  !                      PRINT*,'1 - P(I,2,2)=', P(I,2,2)
  !              ENDDO

 !       ENDIF
 !-------------------------------------------------------------------------     

RETURN     
END 
 !*************************************************************************
recursive SUBROUTINE TECPLOT
 !  ---------------------------------------------------------------------   
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
PARAMETER (NI=1601,NJ=401,NK=5,NQ=1601)        !  
LOGICAL  LSOLVE,LPRINT,LBLK,LSTOP,LPBC  
 !-------------------------------------------------------------------------     
COMMON/AR1/F(NI,NJ,NK,10),P(NI,NJ,NK),RHO(NI,NJ,NK),GAM(NI,NJ,NK),CON(NI,NJ,NK),AIP(NI,NJ,NK),&
AIM(NI,NJ,NK),AJP(NI,NJ,NK),AJM(NI,NJ,NK),AKP(NI,NJ,NK),AKM(NI,NJ,NK),AP(NI,NJ,NK),X(NQ),XU(NQ),&
XDIF(NQ),XCV(NQ),XCVS(NQ),Y(NQ),YV(NQ),YDIF(NQ),YCV(NQ),YCVS(NQ),Z(NQ),ZW(NQ),ZDIF(NQ),ZCV(NQ),&
ZCVS(NQ),XCVI(NQ),XCVIP(NQ),YCVJ(NQ),YCVJP(NQ),ZCVK(NQ),ZCVKP(NQ),R(NQ),RMN(NQ),YCVR(NQ),&
YCVRS(NQ),SX(NQ),SXMN(NQ)
COMMON/AR2/DU(NI,NJ,NK),DV(NI,NJ,NK),DW(NI,NJ,NK),&
FX(NQ),FXM(NQ),FY(NQ),FYM(NQ),FZ(NQ),FZM(NQ),PT(NQ),QT(NQ)
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)

COMMON/CNTL/LSTOP
COMMON/SORC/SMAX,SSUM
COMMON/COEF/FLOW,DIFF,ACOF
COMMON/BC/FLOWIN
COMMON/AR4/TOL,TOL_T,TOL_K,TOL_E,TOL_C

COMMON /PROP_REF/G,VISCON,CP_AR,COND_AR,  SIG_K,SIGED

COMMON/CONSTKE/C1,C2,CMU,CMU4,CAPPA,ELOG,F1,F2,CD,CTRANS,USTAR,C3,WSTAR,CTE0,AKSTAR,ERROK,ERROC,PWR,PWR_C

COMMON/CONST_MOD/U_MED, RUG_SOLO,A_INTENSITY
COMMON/CONST_MOD2/ fac0, turb_visc_ratio,ICK
COMMON /CONC/xdeg,ydeg,ixdeg,ixdeg2,jydeg,ixp,jyp,ixp2,i1,i4,i6,i10,iuref,juref

COMMON/cte_roots/utau,up,ywall , utau_0

COMMON/PBC/LPBC(10) !PERIODIC BOUNDARY CONDITION: TRUE OR FALSE
COMMON/CONVERG_NF/ER_NF(10),ER(10)
COMMON/CLONAR_OUTPUT_INPUT/  IU2_L2

DIMENSION U(NI,NJ,NK),V(NI,NJ,NK),W(NI,NJ,NK),PC(NI,NJ,NK)
DIMENSION T(NI,NJ,NK)
DIMENSION y3(30),y75(30), y15(30), u3(30), u75(30), u15(30)
  REAL, DIMENSION(30) ::   UINTERP
  INTEGER:: NPTS
  REAL:: MSE
EQUIVALENCE(F(1,1,1,1),U(1,1,1)),(F(1,1,1,2),V(1,1,1)),(F(1,1,1,3),W(1,1,1)),(F(1,1,1,4),PC(1,1,1))
DIMENSION  C(NI,NJ,NK),AKE(NI,NJ,NK),DIS(NI,NJ,NK),GAMT(NI,NJ,NK)
EQUIVALENCE (F(1,1,1,5),T(1,1,1)),(F(1,1,1,6),AKE(1,1,1)),&
 (F(1,1,1,7),DIS(1,1,1)),(F(1,1,1,8),C(1,1,1)),&
 (F(1,1,1,9),GAMT(1,1,1))

DIMENSION UC(NI,NJ,NK),VC(NI,NJ,NK),WC(NI,NJ,NK)


!DATA ( y3(I), I=1,7 ) / 0.002631,  0.004480,  0.0066897,  0.00958,  0.014766,  0.019789,  0.0246576 /
!DATA ( y3(I), I=8,15 ) /0.02967609, 0.03477133, 0.03978783, 0.044731305, 0.049897665, 0.05491607, 0.05985383,	0.0635/ 
!DATA ( u3(I),I=1,10 ) / 1.64313, 1.98969, 2.07513, 2.2398, 2.40294, 2.52993, 2.62803, 2.69706, 2.77329, 2.82057	/
!DATA ( u3(I),I=11,15 ) /2.90415,	2.92236, 2.99139, 2.99526, 3/


DATA ( y3(I), I=1,7 ) / 0.00041816655, 0.00048011715, 0.0005821807, 0.00067371595, 0.00067371595 ,0.00077438885, 0.0008828024/
DATA ( y3(I), I=8,14 ) / 0.00096798765, 0.00109188885, 0.0011693271, 0.00137841355, 0.00149456775, 0.001889506, 0.002413 /
DATA ( y3(I), I=15,23 ) / 0.0043815, 0.0065590801, 0.009398, 0.0145415, 0.0194945, 0.024511, 0.0294005, 0.034544, 0.039497/	
DATA ( y3(I), I=24,28 ) / 0.0445135, 0.04953, 0.05461, 0.059563, 0.0635/

DATA ( u3(I),I=1,10 ) / 0.318777, 0.355419, 0.465342, 0.582594, 0.604578, 0.729159, 0.817098, 0.875724, 0.959997, 1.055265 /
DATA ( u3(I),I=11,20 ) / 1.154196, 1.209159, 1.392366,  1.661352, 1.984062, 2.08122, 2.235057, 2.402388, 2.527887, 2.617527 /
 DATA ( u3(I),I=21,28 ) /  2.701194, 2.76693 , 2.832669, 2.916333, 2.928285, 3, 3, 3/
!---------------------------------

DATA ( y75(I),I=1,7 ) /0.00013164185, 0.00016261715, 0.0001858518, 0.0002090801, 0.0002787777, 0.0003407283, 0.0004336542/
DATA ( y75(I),I=8,15 ) /0.00064274065, 0.0009525, 0.00123901835, 0.0015410307, 0.0020521295, 0.002413, 0.0043815, 0.00655133945/
DATA ( y75(I),I=16,25 ) / 0.0094615, 0.0145415,	0.0194945, 0.024511, 0.0294005, 0.034544, 0.039497, 0.044577, 0.04953, 0.05461/
DATA ( y75(I),I=26,27 ) / 0.059563, 0.0635 /

DATA ( u75(I),I=1,10 ) /0.64122, 0.787785, 0.9984675, 1.2366375, 1.483965, 1.7954175, 2.3175525, 3.032055, 3.774045, 4.0763325/
DATA ( u75(I),I=11,20 ) /4.415265, 4.64427, 4.855575, 5.3187225, 5.6519025, 5.97609, 6.3495975, 6.603585, 6.887445, 6.947205/
DATA ( u75(I),I=21,27 ) /7.1563725, 7.2161325, 7.3505925, 7.4551725, 7.5, 7.5, 7.5  /

!---------------------------------
DATA ( y15(I),I=1,8 ) /0.00006969125, 0.0000929259, 0.0001239012, 0.0001471295, 0.0001781048, 0.0002168271, 0.0002710307 ,0.0003175/	
DATA ( y15(I),I=9,15 ) /0.00042591355, 0.000627253, 0.00092151835, 0.0012312777, 0.0015178024, 0.00203664185 ,0.002413	/
DATA ( y15(I),I=16,22 )/0.00431165, 0.00655908518, 0.0094615, 0.014478, 0.0194945, 0.0245745, 0.029337/	
DATA ( y15(I),I=23,29 )/0.0344805, 0.039497, 0.044577, 0.04953, 0.05461, 0.059563, 0.0635/

DATA ( u15(I),I=1,10 ) /1.68549, 1.996935, 2.528235, 2.949615, 3.68244, 4.451895, 5.20305, 5.82594, 6.83358, 7.804575/
DATA ( u15(I),I=11,19 ) /8.77557, 9.28854, 9.599985, 10.00305, 10.24899, 10.996005, 11.70687, 12.250995, 12.878475/
DATA ( u15(I),I=20,29 ) /13.32669, 13.86453, 14.223105, 14.521905, 14.581665, 14.701185,	14.910345, 15, 15, 15/

         
 !----------------------------------------------------------------------
 !        Z=1      ! SOMENTE PARA ROTACIONAR NO TECPLOT
 !----------------------------------------------------------------------
ENTRY GERMAL   ! GERacao da MALha para receber os campos no tecplot
        TT=1
                WRITE(159,*)'Variables = X[m], Z[m],TT'
                WRITE(159,40) L2,N2
                WRITE(160,30)
                WRITE(160,40) M2,N2
   30                FORMAT(1X,'Variables = Y[m], Z[m],TT')
   40                FORMAT(1X,'Zone T = "Zone-One", I=',I3', J=',I3,' ,  F=Point')
DO K=2,N1              
        DO I=2,L1
                        WRITE(159,50) XU(I),ZW(K),TT
        ENDDO                
ENDDO

DO K=2,N1               
        DO J=2,M1
                        WRITE(160,50) YV(J),ZW(K),TT
        ENDDO                
ENDDO

        RETURN

 !  --------------------------------------------------------------------
 !  --------------------------------------------------------------------
   49 FORMAT(2E20.5,1X,E20.7)
   50 FORMAT(2E20.5,1X,F10.5)
   51                FORMAT(1X,'Variables = X[m], Y[m],W[m/s]')
   70                FORMAT(1X,'Variables = X[m], Y[m], Z[m], T[ºC]')
   90                FORMAT(3F10.6,1P1E15.5)
   71                FORMAT(1X,'Variables = X[m], Y[m], U[m/s], V[m/s]')
   74                FORMAT(1X,'Variables = X[m], Z[m], U[m/s], W[m/s]')
   75                FORMAT(1X,'Variables = Y[m], Z[m], V[m/s], W[m/s]')           
   72                FORMAT(1X,'Variables = X[m], Y[m], Z[m], T[ºC] ')
   73                FORMAT(1X,'Variables = X[m], Y[m], Z[m], U[m/s], V[m/s],  W[m/s] ')
   80     FORMAT(1X,'Zone T = "Zone-One", I=',I4,' J=',I4,'   F=Point')
   82     FORMAT(1X,'Zone T = "Zone-One", I=',I4,' J=',I4,'K=',I4' F=Point')
!   83     FORMAT(1X,'Zone T=  'h=',F4.2,'m', I=',I3,', J=',I3,'F=Point')    !para gerar graficos 3d com indicação da altura da zona

  170                FORMAT(3F10.6,1P3E15.4)
  171                FORMAT(1X,F10.6,1X,F10.6,1P2E15.4)
  172                FORMAT(1X,F10.6,1X,F10.6,1P2E15.4,1X,2E15.4)
 1722                FORMAT(1X,F10.6,1X,F10.6,1P2E15.4,1X,2E15.4)
  173                FORMAT(1X,3E15.5,1X,4E15.5)
  174                FORMAT(1X,3E15.5,1X,8E15.5)
  175                FORMAT(1X,3E15.5,1X,4E15.5)


 
  !  --------------------------------------------------------------------
ENTRY TECVEL_2D   ! TECplot campo de  VELocidades 
 !  -- VELOCIADE U ----
DO K=1,N1
        DO J=1,M1
                 UC(1,J,K)=U(2,J,K)                  
                DO I=2,L2
                 UC(I,J,K)=(U(I,J,K)+U(I+1,J,K))/2.D0
                ENDDO
                 UC(L1,J,K)=U(L1,J,K)
        ENDDO
ENDDO
 !  -- VELOCIADE V ----
DO K=1,N1
        DO I=1,L1
                VC(I,1,K)=V(I,2,K)  
                DO J=2,M2
                    VC(I,J,K)=(V(I,J,K)+V(I,J+1,K))/2.D0
                ENDDO
                VC(I,M1,K)=V(I,M1,K) 
        ENDDO
ENDDO

 !  -- VELOCIADE W ----

DO I=1,L1
        DO J=1,M1
                WC(I,1,K)=W(I,2,K)   !
                DO K=2,N2
                            WC(I,J,K)=(W(I,J,K)+W(I,J,K+1))/2.D0
                ENDDO
                WC(I,J,N1)=W(I,J,N1) 
        ENDDO
ENDDO


  176                FORMAT(1X,2E15.5,1X,6E15.5)
WRITE(19,*)'Variables = X[m], Y[m],U[m/s],V[m/s], AKE,DIS,GAMT,NF=8'
WRITE (19,80) L1,M1    
   
   K=2

P(1,1,2)=P(2,2,2)
P(L1,1,2)=P(L2,2,2)
P(1,M1,2)=P(2,M2,2)
P(L1,M1,2)=P(L2,M2,2)


   DO J=1,M1
        DO I=1,L1 
             XX=x(i)
             yy=y(j)
             UUC=UC(I,J,K)
             vvC=VC(I,J,K)
             ECT=AKE(I,J,K)
             DEC=DIS(I,J,K)
             VT=GAMT(I,J,K)  
            WRITE(19,176) XX,YY,UUC,VVC,ECT,DEC,VT,F(I,J,K,8)
        ENDDO
  ENDDO

  print*,'depois na plot  P(2,2,2).=', P(2,2,2)

        WRITE(121,238)
        WRITE(121,41)  M2-2+1

        WRITE(131,238)
        WRITE(131,42)  M2-2+1
        
!       WRITE(139,240)   
        WRITE(139,*) 'Variables = "y", "k_ini","k_meio","k_fim" '     
        WRITE(139,43)  M2-2+1


!       WRITE(140,240)   
        WRITE(140,*) 'Variables = "y", "eps_ini","eps_meio","eps_fim" '     
        WRITE(140,43)  M2-2+1

        
!       WRITE(141,248)   
        WRITE(141,*) 'Variables = "y", "mut_0","mut_meio","mut_M2" '
        WRITE(141,43) M2-2+1

        iuref=10; juref=int((jydeg+M2)/2);

        DO J=2,M2
               u1=u(I1,J,2)/u(iuref,juref,2)
               u4=u(I4,J,2)/u(iuref,juref,2)
               u6=u(I6,J,2)/u(iuref,juref,2)
               u10=u(I10,J,2)/u(iuref,juref,2)
            WRITE(121,236) Y(J)/ydeg,u1,u4,u6,u10    
            WRITE(131,236) Y(J), u(I1,J,2),u(I4,J,2), u(I6,J,2),u(I10,J,2)    
 !           WRITE(141,236) Y(J), gamt(2,J,2),gamt(L2-10,J,2), U(2,J,2), U(L2-10,J,2)   

!            WRITE(142,236) Y(J), gam(I1,J,2),gam(I4,J,2), gam(I6,J,2), gam(I10,J,2)   
!            WRITE(140,236) Y(J), ake(2,J,2),dis(2,J,2), ake(L2-10,J,2), dis(L2-10,J,2)  
            
           WRITE(139,235) Y(J), ake(1,J,2), ake(L1/2,J,2), ake(L1-5,J,2)   
           WRITE(140,235) Y(J), dis(1,J,2), dis(L1/2,J,2), dis(L1-5,J,2)
        ENDDO

        DO j=2,M2
                   WRITE(141,235) Y(J), gamt(2,J,2), gamt(INT(L1/2),J,2), gamt(L2,J,2)
        ENDDO
print*,'iuref=',iuref,' juref=',juref,'i10=',i10,'xu(i10)=',xu(i10)
print*,'u(iuref,juref,2)=',u(iuref,juref,2)
!antes do degrau
        WRITE(142,249)
        WRITE(142,43) M1 
        DO J=1,M1  
            WRITE(142,236) Y(J), gam(2,J,2),gam(10,J,2), gam(20,J,2), gam(L2,J,2)           
        ENDDO


!skin coeficient
        WRITE(122,338)
  !      WRITE(122,52) L2-(ixdeg+1) +1 ! L2-2 +1  
        WRITE(122,52)  L2-2 +1 -1 !menos um (1) porque eliminamos um ponto de singularidade em i=ixdeg 
        umax=MAXVAL(F(2:L2,2:M2,2,1))
        din_press=rhocon*(u(iuref,juref,2)**2.)/2.
!        din_press_max=(rhocon*umax**2.)/2.
 !       DO i=ixdeg+1,l2
        DO i=2,L2
        K=2
        GAM_0=GAMT(I,1,2)
        TAU=GAM_0*0.5*(U(I,2,2)+U(I+1,2,2))/YDIF(2) !pois u(j=1)=0
               SKIN_COEF=TAU/din_press
               REx=rhocon* 0.5*(U(I,2,2)+U(I+1,2,2)) * x(i) / viscon
               WRITE(122,133) REx ,SKIN_COEF
        ENDDO

!dados experimentais
!        WRITE(122,339)
!        WRITE(122,53) L2-2 +1 -1
!        DO i=2,L2
!               REx=rhocon* 0.5*(U(I,2,2)+U(I+1,2,2)) * x(i) / viscon
              !cf(1)=0.0592*REx**(-1./5.)  !para REx < 1.d8
             ! cf(1)=0.455/(log(0.06*REx))**2.
!             cf(1)=0.027*(REx)**(-1./7.)
 ! https://www.me.psu.edu/cimbala/me320web_Spring_2015/pdf/Flat_plate_turbulent_BL.pdf
 !              WRITE(122,133) REx , cf(1)
 !       ENDDO


!yplus 
        WRITE(123,338)
        WRITE(123,52)    L2-2 +1 -1 !menos um (1) porque eliminamos um ponto de singularidade em i=ixdeg
k=2
j=2
YWALL=ydif(2)
        DO i=2,L2
                          up=0.5*dabs(U(I,J,K)+U(I+1,J,K) )
                          utau=0.41*up
                          up=0.5*dabs(U(I,J,K)+U(I+1,J,K) )
CALL SPALDING !  ROOTS
!PRINT*,'I=',I,'UTAU=',UTAU
 AMUT_WALL=rhocon * utau**2. *YWALL / (  up + 1.D-15 )
 YPLUS=RHOCON*utau*ywall/VISCON
 if(YPLUS.lt.CTRANS) then
    AMUT_WALL=VISCON
 else
   AMUT_WALL=DMAX1(VISCON,AMUT_WALL)
 endif
      WRITE(123,133) X(I) ,YPLUS
        ENDDO

!********************************************************************************************
 ! Y+ VERSUS U+
 I=L2-1 ; J=2  ; K=2
        WRITE(150,340)
        WRITE(150,52)  INT(M1/2)-2 +1  ! !menos um (1) porque eliminamos um ponto de singularidade em i=ixdeg
   YWALL=y(j)
   up=0.5*dabs(U(I,J,K)+U(I+1,J,K) )
   utau=0.41*up
   CALL  SPALDING ! ROOTS  !valor de utau, para todos os


  DO J=2,INT(M1/2)
   YPLUS=(RHOCON*utau*Y(J) )/VISCON
       IF(YPLUS.LT.CTRANS) THEN
          UPLUS=YPLUS
       ELSE
          UPLUS=U(L2,J,2)/UTAU
       ENDIF

       YWALL=y(j)
       up=U(I,J,K)
       utau=0.41*up
       CALL  SPALDING !ROOTS
       YPLUS=(RHOCON*utau*Y(J) )/VISCON

       IF(YPLUS.LT.CTRANS) THEN
          UPLUS2=YPLUS
       ELSE
           UPLUS2=2.5*LOG(elog*YPLUS)
       ENDIF
        WRITE(150,136) YPLUS ,UPLUS, UPLUS2
  !      PRINT*,'na printend J=',J,'Y(J)=',Y(J),' UTAU=',UTAU,'Y+',YPLUS,'UPLUS',UPLUS
  ENDDO
!******************* y+ versus u+ teórico ***********************



!*******************Tensão de cisalhamento * calculada na FACE NORTE DOS VOLUMES
341       FORMAT(1X,'Variables = "y(m)", "tau (kg/(ms))" ,  "FDS"  ')
 ! Y+ VERSUS U+
 I=L2-2 ;  K=2
        WRITE(151,341)
        WRITE(151,52)  INT(M1/2) -2 +1  ! !menos um (1) porque eliminamos um ponto de singularidade em i=ixdeg
     YWALL=y(j)
      
  DO J=2,INT(M1/2) !iremos calcular nas faces yv(j), por isso o j vai de 2 até M1

  if(j.eq.2) then  ! j=2 está na parede!!!  yv(2)=0
      ! dudy=utau/(cappa*y(j+1))
      dds= 0.5d0* ( u(i+1,j,k) + u(i,j,k)  )/Ydif(J)
      tau=gamt(i,j-1,k)*dds
      WRITE(151,136) YV(J)  ,  tau  ,  dds                               !( gamt(i,j,k)) * dUdy
  else  
   AFE=(Y(J)-YV(J))/YDIF(J);
    GMM=( (1.-AFE)/GAMt(I,J-1,K) + AFE/GAMt(I,J,K)    )**-1.  
    fds=0.5d0* ( u(i+1,j,k) + u(i,j,k) - u(i+1,j-1,k) - u(i,j-1,k) )/(Y(J) - Y(J-1)) !diferença progressiva
    tau=  GMM*fds 
           WRITE(151,136) YV(J)  ,  tau  ,  FDS                               !( gamt(i,j,k)) * dUdy
  endif

  ENDDO
  

   ! Y+ VERSUS U+  na parede oposta, calculada na FACE NORTE DOS VOLUMES 
 I=L2-1 ; ; K=2
        WRITE(151,341)
        WRITE(151,52)  M1 - INT(M1/2) +1  ! !menos um (1) porque eliminamos um ponto de singularidade em i=ixdeg
  DO J=M1, INT(M1/2) , -1 
  if(j.eq.M1) then ! j=M1 está na parede superior, yv(m1)=YL
      ! dudy=utau/(cappa*y(j+1))
      FDS= 0.5d0* ( -u(i+1,j-1,k) - u(i,j-1,k)  )/Ydif(J)
      tau=gamt(i,M1,k)*FDS
             WRITE(151,136) YV(M1) ,  tau  ,  fds
  else 
   AFE=(Y(J)-YV(J))/YDIF(J);
    GMM=( (1.-AFE)/GAMt(I,J-1,K) + AFE/GAMt(I,J,K)    )**-1.  
    fds=0.5d0* ( u(i+1,j,k) + u(i,j,k) - u(i+1,j-1,k) - u(i,j-1,k) )/(Y(J) - Y(J-1)) !diferença progressiva
    tau=  GMM*fds   
           WRITE(151,136) YV(J) ,  tau  ,  fds

    ENDIF                               !( gamt(i,j,k)) * dUdy


  ENDDO
  

  
 !MEDIDA DO TAMANHO DOS DADOS
   ! medida do tamanho dos vetores dos dados
             IF(U_MED.EQ.3.)  THEN
                     NPTS=28  !NUMERO DE DADOS EXPERIMENTAIS
            ELSEIF (U_MED.EQ.7.5)  THEN 
                      NPTS=27
            ELSEIF (U_MED.EQ.15.)  THEN         
                      NPTS=29
           ENDIF

  !Interpolação
 DO K=1,NPTS
     DO J=1,M1
 IF(U_MED.EQ.3)  THEN
       if (y(j).GT.Y3(K)) THEN
          UINTERP(K)= U(L1/2,J-1,2) + (U(L1/2,J,2)-U(L1/2,J-1,2))/(Y(J)-Y(J-1)) * (Y3(K)-Y(J-1)) 
           go to 111
       endif
  ENDIF
  
   IF(U_MED.EQ.7.5)  THEN
       if (y(j).GT.Y75(K)) THEN
          UINTERP(K)= U(L1/2,J-1,2) + (U(L1/2,J,2)-U(L1/2,J-1,2))/(Y(J)-Y(J-1)) * (Y75(K)-Y(J-1)) 
           go to 111
       endif
  ENDIF
  
   IF(U_MED.EQ.15)  THEN
       if (y(j).GT.Y15(K)) THEN
          UINTERP(K)= U(L1/2,J-1,2) + (U(L1/2,J,2)-U(L1/2,J-1,2))/(Y(J)-Y(J-1)) * (Y15(K)-Y(J-1)) 
           go to 111
       endif
  ENDIF
  
     ENDDO
111  ENDDO

   MSE=0
   DO K=1,NPTS
           IF(U_MED.EQ.3.)  THEN
                     MSE=MSE + (U3(K) - UINTERP(K) ) **2. 
            ELSEIF (U_MED.EQ.7.5)  THEN 
                      MSE=MSE + (U75(K) - UINTERP(K) ) **2. 
            ELSEIF (U_MED.EQ.15.)  THEN         
                      MSE=MSE +  (U15(K) - UINTERP(K) ) **2.
           ENDIF 
   ENDDO
   
   MSE=(MSE) / DBLE(NPTS)  !dividimos pelo numero de pontos
   
   print*,'MSE=',MSE  
   write(161,2023) 'MSE=',  MSE
 
2023   FORMAT(A6,F10.5)
!*************************************************************
239       FORMAT(1X,'Variables = "y-num", "U-inicio","U-meio","U-fim" ') 
       WRITE(29,239)
        WRITE(29,41) M1 
        DO J=1,M1
            WRITE(29,235) Y(J), U(2,J,2),U(L1/2,J,2), U(L1-5,J,2)
        ENDDO
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
232       FORMAT(1X,'Variables = "y", "u-EXP", "U_INTERP" ') 
       WRITE(28,232)
        WRITE(28,41) NPTS
        DO K=1,NPTS
           IF(U_MED.eq.3.)  THEN
                    WRITE(28,235) Y3(K), U3(K), UINTERP(K)
            ELSEIF (U_MED.eq.7.5)  THEN 
                  WRITE(28,235) Y75(K), U75(K), UINTERP(K)
            ELSEIF  (U_MED.eq.15.)  THEN        
                    WRITE(28,235) Y15(K), U15(K), UINTERP(K)
           ENDIF
        ENDDO


132 FORMAT(1F15.5)
133        FORMAT(1F15.5,1P1E15.5)
136        FORMAT(1F15.5,1P2E15.5)
137        FORMAT(1F15.5,1P5E15.5)
236        FORMAT(1F15.5,1P4E15.5)
235        FORMAT(1F15.5,1P3E15.5)
238        FORMAT(1X,'Variables = "y", "u1","u4","u6","u10" ') 
248        FORMAT(1X,'Variables = "y", "mut2","mutL2","U2","UL2" ') 
249        FORMAT(1X,'Variables = "y", "mut2","mut10","mut20","mutL2" ') 
240        FORMAT(1X,'Variables = "y", "k2","eps2","kL2-10","epsL2" ') 
338        FORMAT(1X,'Variables = "X", "CF" ')
339        FORMAT(1X,'Variables = "X", "Cf_exp" ')
340       FORMAT(1X,'Variables = y+", "u+" , "u+(LW)"  ')
41    FORMAT(1X,'Zone T="u/uref", I=',I4, ' F=Point') 
42    FORMAT(1X,'Zone T="u", I=',I4, ' F=Point') 	
43    FORMAT(1X,'Zone T="gamt", I=',I4, ' F=Point') 
52    FORMAT(1X,'Zone T="Cf-num.", I=',I4, ' F=Point') 	
53    FORMAT(1X,'Zone T="Cf-exp.", I=',I4, ' F=Point') 
54    FORMAT(1X,'Zone T="yplus.", I=',I4, ' F=Point') 	

!normalizados com o volume 
RETURN


!***************************
ENTRY ORNAMENTA_KE   ! TECplot campo de  VELocidades 
             DO K=2,N2 
                    DO J=2,M2
                       AKE(1,J,K)= AKE(2,J,K) 
                        DIS(1,J,K)= DIS(2,J,K) 
                        
                        
                        AKE(L1,J,K)= AKE(L2,J,K) 
                        DIS(L1,J,K)= DIS(L2,J,K) 
                    ENDDO
             ENDDO!***************************

RETURN 
!********************************

ENTRY ORNAMENTA   ! TECplot campo de  VELocidades 
             
!NAS LATERAIS EM Z
             DO J=1, M1  
                		DO I=1,L1
                		U(I,J,N1)=U(I,J,N2)                		
                		U(I,J,1)=U(I,J,2)
                		
                		V(I,J,N1)=V(I,J,N2)                		
                		V(I,J,1)=V(I,J,2)
                		
                         T(I,J,1)=T(I,J,2)
                         AKE(I,J,1)=AKE(I,J,2)
                         DIS(I,J,1)=DIS(I,J,2)
                         C(I,J,1)=C(I,J,2)
                         
                         T(I,J,N1)=T(I,J,N2)
                         AKE(I,J,N1)=AKE(I,J,N2)
                         DIS(I,J,N1)=DIS(I,J,N2)
                         C(I,J,N1)=C(I,J,N2)

                    ENDDO
            ENDDO
            
!NAS LATERAIS EM X
        DO K=1,N1   !CALCULAMOS PRIMEIRO GAM EM I=2 PARA REPASSAR PARA I=1    
                DO J=1, M1
                       
                    T(L1,J,K)=T(L2,J,K)
   !                 T(1,J,K)=T(2,J,K)
                    C(L1,J,K)=C(L2,J,K)
                    
!DEVIDO A IMPREMENTAÇÃO DO SOLVER PERIODIC TDMA                    
                    AKE(L1,J,K)=AKE(L2,J,K)
 !                   AKE(1,J,K)=AKE(2,J,K)
                    
                    DIS(L1,J,K)=DIS(L2,J,K)
!                    DIS(1,J,K)=DIS(2,J,K)
                   

                END DO
        END DO
!EM CIMA  e em baixo, para alguns,  
         DO I=1, L1  
                		DO K=1,N1
                		
                         AKE(I,M1,K)=AKE(I,M2,K)
                         DIS(I,M1,K)= DIS(I,M2,K)
                         AKE(I,1,K)=AKE(I,2,K)
                         DIS(I,1,K)= DIS(I,2,K)
                         
                         C(I,M1,K)= C(I,M2,K)
                         C(I,1,K)= C(I,2,K)
                         W(I,M1,K)= W(I,M2,K)
                    ENDDO
            ENDDO




!linhas 
        DO I=2,L2                             
                T(I,M1,1)= T(I,M2,2)                  
                T(I,M1,N1)= T(I,M2,N2) 

                T(I,1,1)= T(I,2,2)  !PLANO DE SIMETRIA                 
                T(I,1,N1)= T(I,2,N2)  !PLANO DE SIMETRIA                          
        ENDDO

        DO K=2,N2                              
                T(1,M1,K)= T(2,M2,K)  !ornamentação                                 
                T(L1,M1,K)= T(L2,M2,K) !ornamentação  

                T(1,1,K)= T(2,2,K)  !PLANO DE SIMETRIA                                 
                T(L1,1,K)= T(L2,2,K)  !PLANO DE SIMETRIA                                 
        ENDDO

        DO J=2,M2
                T(1,J,1)= T(2,J,2)  !PLANO DE SIMETRIA                                 
                T(L1,J,1)= T(L2,J,2)  !PLANO DE SIMETRIA

                T(1,J,N1)= T(2,J,N2)  !PLANO DE SIMETRIA                                 
                T(L1,J,N1)= T(L2,J,N2)  !PLANO DE SIMETRIA                                 
        ENDDO

!OS OITO VERTICES DA MALHA
                T(1,M1,1)= T(2,M2,2)  !PLANO DE SIMETRIA                                 
                T(L1,M1,1)= T(L2,M2,2)  !PLANO DE SIMETRIA
                T(L1,M1,N1)= T(L2,M2,N2)  !PLANO DE SIMETRIA                                 
                T(1,M1,N1)= T(2,M2,N2)  !PLANO DE SIMETRIA
                T(1,1,1)= T(2,2,2)  !PLANO DE SIMETRIA                                 
                T(L1,1,1)= T(L2,2,2)  !PLANO DE SIMETRIA
                T(L1,1,N1)= T(L2,2,N2)  !PLANO DE SIMETRIA                                 
                T(1,1,N1)= T(2,2,N2)  !PLANO DE SIMETRIA


RETURN        

END
!***************************************************************************


!SUBROUTINE DIA_E_HORA
!USE PORTLIB
 !If today's date is October 6, 1995, the following
 !code prints "06-Oct-95"
!CHARACTER(9) TODAY
!        INTEGER IKI
!REAL(4) I, TA(2)   
!INTEGER(4) int_time
!character*8 char_time

!CALL DATE(TODAY)                                                 !
!        IKI=IKI+1                                                                  !
!        IF(IKI.EQ.1) THEN                                         !                                                                                         !  
!                WRITE(1,*)'PROGRAMA INICIOU CALCULOS EM !'                  !
!                WRITE(*,*)'PROGRAMA INICIOU CALCULOS EM !'         !
!        ELSE                                                                          !  DATA
!                WRITE(1,*)'PROGRAMA TERMINOU CALCULOS EM !'    !        
                
!                I = DTIME(TA)
!                Imin=I*60.d0
!                write(*,*) 'Programa rodou durante ', Imin, 'minutos.'
!                write(1,*) 'Programa rodou durante ', Imin, 'minutos.'
!        TH=I/3600.
!write(*,*)"ou ",TH, "Horas, ou ", TH/24., "dias"
!write(1,*)"ou ",TH, "Horas, ou ", TH/24., "dias"
!        END IF  !
!PRINT *, 'DATA:',TODAY !
!        WRITE(1, *) 'DATA:',TODAY                 ! ! ! ! ! ! ! ! ! ! ! ! !         
!int_time = TIME()                                          !
!call TIME(char_time)                                                 !
!        print *,  'HORA: ', char_time                                  !        HORA
!        WRITE(1, *)'HORA: ', char_time !                                                                                  !        

!         END
 !---------------------------------------------------------------------
BLOCK DATA
IMPLICIT DOUBLE PRECISION (A-H,O-Z)
LOGICAL  LSOLVE,LPRINT,LBLK,LSTOP   
COMMON/INDX/ TITLE(13),RELAX(13),TIME,DT,XL,YL,ZL,RHOCON,NF,NFMAX,NP,NRHO,NGAM,L1,L2,L3,M1,M2,&
M3,N1,N2,N3,IST,JST,KST,ITER,LAST,IPREF,JPREF,KPREF,MODE,NTIMES(10),LSOLVE(10),&
LPRINT(13),LBLK(10)
COMMON/CNTL/LSTOP 
 !-------------------------------------------------------------------------
DATA NFMAX,NP,NRHO,NGAM/10,11,12,13/         ! VALORES DEFAULT
DATA LSTOP,LSOLVE,LPRINT/24*.FALSE./
DATA LBLK/10*.TRUE./
DATA MODE,LAST,TIME,ITER/1,5,0.D0,0/
DATA RELAX,NTIMES/13*1.D0,10*1/    
DATA DT,IPREF,JPREF,KPREF,RHOCON/1.D30,3*1,1.D0/

END



