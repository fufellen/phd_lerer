
#include "VIBRr.h"


void BASIS( double alf, double bet) //вычисление Rnp calculate
{  
	double **J_n,**J_ny,x[1],y[1],u;
	int n_hol,mz,mf,mr,nl,mb;
	
	J_ny = ( double**)amat_2d( 0,M_y-1,0,0, sizeof( double) );
	J_n = ( double**)amat_2d(0, M_x-1,0,0, sizeof( double) );
		
	for ( nl=1; nl <= N_La; nl++ )
	for ( mz=1; mz <= ms; mz++ )
	{
		n_hol = N_r[mz] - 1;
				
		x[0] = al_[mz][nl] * alf;
		y[0] = bl_[mz][nl] * bet;
		
		mbess_( -1,  M_x-1, 0, x, 0.5, J_n );
		mbess_( -1,  M_y-1, 0, y, 0.5, J_ny );

		for ( mf=1; mf <= M_y; mf++ )
		{
			u = J_ny[mf-1][0];
		
			for ( mr=1; mr <= M_x; mr++ )
			{
				mb = No_bas[mz][nl][mr][mf];
				R_c2[mb] = u * J_n[mr-1][0];
			}
			

		}//mf
	
	}//mz

	fmat_2d( (void**)J_ny, 0,M_y-1, 0, sizeof( double) );
	fmat_2d( (void**)J_n,0,M_x-1,0,  sizeof( double) );
	

}//Basis