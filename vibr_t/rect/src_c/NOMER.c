
#include "VIBRr.h"


void NOMER( void) //new
{ // maping of 4 indices[(Ex,Ey,Ez),l,m,n] of base function in eq.(2) of presentation into 1 index that becomes index of unknown in 
	int i,mz,mf,mr,m,nl,mb;
	
	for ( m = 0,mz=1; mz <= M_z; mz++ )
		for (  mr=1; mr <= M_x; mr++ )
			for ( mf=1; mf <= M_y; mf++ ) 
				for ( nl=1; nl <= N_La; nl++ )
				{ 
					No_bas[mz][nl][mr][mf] = m;
					m++;
				}//mz

	for ( m = 0,mz=1; mz <= M_z; mz++ )
		for (  mr=1; mr <= M_x; mr++ )
			for ( mf=1; mf <= M_y; mf++ ) 
				for ( nl=1; nl <= N_La; nl++ )
				{
					mb = No_bas[mz][nl][mr][mf];
					for ( i=1; i <= 3; i++ )
					{
						No[i][mb] = m;
						m++;
					}
				}

				
}//NOMER