
#include <stdio.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <conio.h>

#include "newlib.h"
#include "matrix_4.h"
#include "mlap.h"

#pragma warning (disable: 4996)
//#pragma warning (disable: LNK4229)

#define ESCape 0x1b

void VVOD ( void );
void F_df(int q);
void DROITE(void);
void D_N_PER( void );
void ZERO( double **j,double **J);
void CONVERG( void);
void MATR_( void);
void MATR_S( void);
void C_sqrt(double x,double y, double *u,double *v);
void C_exp(double x,double y, double *u,double *v);
void C_sh(double x,double y, double *u,double *v);
void C_ch(double x,double y, double *u,double *v);
void C_sh_ch(double x,double y, double *us,double *vs, double *uc,double *vc);
void Cn_sh_ch(double rg_,double ig_,double z,double h, double *us,double *vs, double *uc,double *vc);
void EXTERN(double ****E, double ****H);
void sq_compl(double x,double y,double *u,double *v);
void SH_CTH(double x,double y,double *us,double *vs,double *uc,double *vc);
void sin_cos_C(double x,double y,double *us,double *vs,double *uc,double *vc);
void sin_C(double x,double y,double *us,double *vs);
void sinh_C(double x,double y,double *us,double *vs);
void cosh_C(double x,double y,double *us,double *vs);
void CONST(int N_d,int i,double Ro, double *te,double *qu,double *fi1,double *fi3,double *del,double *S1,double *S3);
double Max(double x, double y);
double Ag(double x, int ri);
double Au(double x, int ri);
double Cu(double x, int ri);
void DIAGON( void);
void DIAGON_2( void);
void NOMER( void);
void E_extern ( double *kx_,double *ky_,double *kz_  );
void Ancillary( void);
void INT(int N_d,int h,int m, double kap_r, double kap_i, double **S, double **C, double *s, double *c);
void RECURS(int N_d,int i,double **rte,double **ite,double **rqu,double **iqu, double *rG1,double *iG1, double *rG3,double *iG3);
void BASIS( double alf, double bet1);//new
void ZERO_B(void);//new
void FM1( void);
void AM1( void );
void FM2( void);
void AM2( void );
void FM3( void);
void AM3( void );
void FM5( void);
void AM5( void );
void FM6( void);
void AM6( void );
void FM0( void);
void AM0( void );
void DIAGON_N( void);
void mbess_( int i, int ns, int n, double *x, double nu, double **j );

int *m_t,*m_b,ms,M,AM[4],graf1,graf2,d_n,Nv,MS[2],MS_,MS1,NS,N_corn,DN,Pol,M_z,M_fi,M_r,AM_z[4],AM_fi[4],AM_r[4],
	N_g,AN_g[4],****No_bas,**No,mfi1[2],mfi2[2],M_[4],e,SIM_r,*N_r,Mz,*is,is_in,*N_l,Nsl,N_hol,bur_v,PA,
	
	N_La,**N_lin,*MR,M_r_1, Ekv,Nreg,M_bas,fin,N_fig;

double k,k2,ky,kz,kx,AF[4],f,Pi_2,Pi,TET,ATET[4],AFI[4],teta,fi,FI,FI_r,E0[3][4],H0[3][4],****E,****H,****Ep,****Hp,
	   Z0,**ASI_,**ASR_,Ce[3],t_,DE1[3],DEN1[3],*n_,*k_,*H_,n_in,k_in,EPS_r_in,EPS_i_in,t_r,tet0,
	   *h_,*h_b,*EPS_r,*EPS_i,dx,dy,k0,cotet,sitet,cofi,sifi,TET_r,rX[5],iX[5],FI_r_,
		*R_c2,***g_r,***g_i,*k2_r,*k2_i,*k_r,*k_i,SQ_05,Z0_,lam,a_in,b_in,H_s,
		kx,ky,kz,pi2,h,Ex,Ey,Ez,Ro,*I_s,*I_c,*I_s_i,*I_c_i,
		Ex_0,Ey_0,Ez_0,Hx_0,Hy_0,Hz_0,
		*Zm,*hm,*hm1,*dm,*rg_,*ig_,**Gm1,**Sh,**Ch,***U,***V,***Wu,***Wv,**Vd, ****D_t,****D_b,
		 **A_t_l, **B_t_l,**A_b_l, **B_b_l,**EPS_l_r, **EPS_l_i,**n_l, **k_l,
		
		
		**r_l,*fi_0,***Y1,***A_k,**al_,**bl_,**XC,**YC,**C_alb,**S_alb;

scomplex **Alap,**Blap;


FILE *in,*out,*out1,*out2,*in1;
char inf[8], outf[8], out1f[8], out2f[8], in1f[8];
clock_t str,start;
void tim ( clock_t str );

