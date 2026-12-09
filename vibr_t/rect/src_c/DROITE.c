
#include "VIBRr.h"

void DROITE(void)//внешнее поле exp(i(kx*x+ky*y+kz*z)).Амплитуда падающей волны 1 В / м external field is exp (i (kx * x + ky * y + kz * z)). The amplitude of the incident wave is 1 V / m

{ // calc. Integral{Ee*V(mfi,mr,mz)}dV for external field Ee multiplied by Base function over elliptic cylinder volume.
	// the integral is taken analytically. External field is a plane wave "zero"-harmonic.
	// result is in Blap i.e. right side of the equation system;
	// Blap is 2D array {illumIndex, runIndexOver [(X,Y,Z)l,m,n] }
	// Blap can be 1D because we solved the system for a single illumination direction
	double n1,u,v,u1,v1,x,y,z,yy,sz[3],cz[3],sh[3],ch[3],A[3],B[3],**S,**CC,xc,yc,kap_r[21],kap_i[21],co,si;//new
	int N_d,i,mf,n,m,mr,mz,mz_,nl,mb,		n_hol;

	S = ( double**)amat_2d( 1,2, 0,ms+1, sizeof( double) );
	CC = ( double**)amat_2d( 1,2, 0,ms+1, sizeof( double) );

		
	for ( mz=1; mz <= ms; mz++ )
	{
		N_d = N_r[mz];
		xc =  k2_r[N_d] - ky * ky - kx * kx;
		yc =  k2_i[N_d];
		C_sqrt(xc,yc,&kap_r[N_d],&kap_i[N_d]);

		x = (Zm[mz] - h_b[N_d]) * kap_r[N_d];
		y = (Zm[mz] - h_b[N_d]) * kap_i[N_d];
		sin_cos_C(x,y, &u,&v, &u1,&v1);
		S[1][mz] = u;
		S[2][mz] = v;
		CC[1][mz] = u1;
		CC[2][mz] = v1;
	}

	BASIS(kx,ky);//вычисление Rnp calculate

	for ( Pol=0; Pol <= 1; Pol++ )
	{
		for ( i=1; i <= 2 + Pol; i++ )
		{
			for ( nl=1; nl <= N_La; nl++ )
			for ( mf=1; mf <= M_y; mf++ )
			{
				n = mf - 1;
				n1 = (double)n;		
			
				for ( mz=1; mz <= ms; mz++ )//new
				{
					n_hol = N_r[mz]-1;

					for ( mr=1; mr <= MR[n_hol]; mr++ )//new
					{
						N_d = N_r[mz];

						if (Pol)
						{
							A[1] = -Ep[N_d][1][i][3];
							A[2] = -Ep[N_d][2][i][3];
							B[1] = -Ep[N_d][1][i][4];
							B[2] = -Ep[N_d][2][i][4];
						}
						else
						{
							A[1] = -E[N_d][1][i][3];
							A[2] = -E[N_d][2][i][3];
							B[1] = -E[N_d][1][i][4];
							B[2] = -E[N_d][2][i][4];
							
						}
										
					
						INT(N_d,0,mz, kap_r[N_d], kap_i[N_d], S, CC, sz, cz);

						mz_ = m_t[N_d] - (mz - m_b[N_d]);
				//		if (N_d != N_r[mz_])
				//			printf ("\n OSHIBKA 4\n");
					
						INT(N_d,0,mz_, kap_r[N_d], kap_i[N_d], S, CC, sh, ch);
					
						
						//yy = R_c2[mz][mf][mr];

						mb = No_bas[mz][nl][mr][mf];
						yy = R_c2[mb];

						if (Pol)
						{
							if (i == 3)
							{
								mult(A[1],A[2], sz[1],sz[2], &u,&v);
								mult(B[1],B[2], sh[1],sh[2], &u1,&v1);
								u += u1;
								v += v1;
							}
							else
							{
								mult(A[1],A[2], cz[1],cz[2], &u,&v);
								mult(B[1],B[2], ch[1],ch[2], &u1,&v1);
								u -= u1;
								v -= v1;
							}
							if (i == 3)
							{
								z = u;
								u = -v;
								v = z;
							}
						}//Pol
						else
						{
								mult(A[1],A[2], sz[1],sz[2], &u,&v);
								mult(B[1],B[2], sh[1],sh[2], &u1,&v1);
								u += u1;
								v += v1;
						}
						
						//m = No[i][mz][mr][mf];
						m = No[i][mb];
							
						if (N_La > 1)
						{
							si = kx * XC[n_hol][nl] + ky * YC[n_hol][nl];
							co = cos(si);
							si = sin(si);
							mult(u,v, co,si, &u,&v);
						}

						Blap[Pol][m].real = yy * u;
						Blap[Pol][m].imag = yy * v;
					
					}//mr
				}//mz
			}//mf
		}//i
	}//P
	fmat_2d( (void**)S, 1,2, 0, sizeof( double) );
	fmat_2d( (void**)CC, 1,2, 0, sizeof( double) );
}/* DROITE */

