
#include "VIBRr.h"


void DIAGON( void)//Диагональные элементы.   Аналитическое  интегрирование.
{
	int N_d,n,i,mz1,mz,mf,mr,mr1,m,m1,mb,mt,
		n_hol,mb_,mb1,nl;
	double x,y,z,z1,z2,u_,v_;
	double **u,**v;
	u = ( double**)amat_2d(1,N_hol +1,1,N_La, sizeof( double) );
	v = ( double**)amat_2d(1,N_hol+1,1,N_La, sizeof( double) );

	//_______________________________________________________________________
	z2 = -dx * dy / (8.0 * Pi * Pi);//???????????????????????????

	for ( n=1; n <= N_hol; n++ )
		for ( m=1;m <= N_l[n]; m++ )
		{
			N_d = n + 1;
			divide(z2,0.0, EPS_l_r[n][m] - EPS_r[N_d],EPS_l_i[n][m] - EPS_i[N_d], &x,&y);
			mult(x,y, EPS_r[N_d],EPS_i[N_d], &u[N_d][m],&v[N_d][m]);
		}

	
	for ( mf=1; mf <= M_y; mf++ )
	{
		for ( mz=1; mz <= M_z; mz++ )//new
		{
			N_d = N_r[mz];//Номер слоя, в котором расположена точка Zm[m1]

			n_hol = N_d - 1;

			mb = m_b[N_d];
			mt = m_t[N_d];
				
			
			for ( mr=1; mr <= MR[n_hol]; mr++ )//new
			for ( nl=1; nl <= N_La; nl++ )
			//for ( mr1=1; mr1 <= M_x; mr1++ )
			{
				mr1 = mr;
				
				for ( mz1=1; mz1 <= M_z; mz1++ )
				{
					if (N_d != N_r[mz1])
						continue;

					if (mz1 == mz)
						z1 = (mz == mt) ? hm[mz] / 3.0 
											: (mz == mb) ? hm[mz+1] / 3.0
														: (hm[mz] + hm[mz+1]) / 3.0;
						
					else
						z1 =  (mz1 == mz + 1) ? hm[mz+1] / 6.0
								    		    : (mz1 == mz - 1) ? hm[mz] / 6.0 : 0.0;
					if (z1 < 0.00001)
						continue;
						
					z1 /= al_[mz1][nl] * bl_[mz1][nl];
					
					z = 1.0 / ( (-0.5 + mf) * (-0.5 + mr) );//NORMA
					
					u_ = u[N_d][1] * z;
					v_ = v[N_d][1] * z;
				
					mb_ = No_bas[mz][nl][mr][mf];
					mb1 = No_bas[mz1][nl][mr][mf];

					for ( i=1; i <= 3; i++ )
					{
						m = No[i][mb_];
						m1 = No[i][mb1];
							
						Alap[m][m1].real = u_ * z1;
						Alap[m][m1].imag = v_ * z1;
						
					}//i
						
				}//mz1
					
			}//mz
		}//mr
	}//mf
	fmat_2d( (void**)u, 1,N_hol+1, 1, sizeof( double) );
	fmat_2d( (void**)v, 1,N_hol+1, 1, sizeof( double) );	
}//void DIAGON( void)

