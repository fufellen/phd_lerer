
#include "VIBRr.h"

double y_el(double x, double a, double b);
double x_bat(double y, double a, double b, double c, double z);

void VVOD_ellipse ( void )
{
	int n,m;
	double A_t[200],B_t[200],A_b[200],B_b[200],n_[200],k_[200];

	printf ( "\n\n  Ellipse");
	fprintf ( out,"\n\n  Ellipse");

	/**/
	for (  bum = 0, N_La=0, n=1; n <= N_hol; n++ )
	{
		fSkipComment( in );
		fscanf (in,"%d",&is_l[n][1]);
		bum += abs(is_l[n][1]);
		
		//внешние размеры неоднородности
		//A_t[n], B_t[n] - оси эллипса на верхней границе n-го отверстия (нумерация отверстий сверху вниз)
		//A_b[n], B_b[n] - оси эллипса на нижней  границе n-го отверстия 
		
		if (is_l[n][1] <= 0)
		{
			fSkipComment( in );
			//new
			fscanf (in,"%lf %lf %lf %lf %lf %lf",&A_t[n],&B_t[n],&A_b[n],&B_b[n],&n_[n], &k_[n]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		}
		else
		{
			fSkipComment( in );
			//new
			fscanf (in,"%lf %lf %lf %lf",&A_t[n],&B_t[n],&A_b[n],&B_b[n]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		}

		printf ( "\n\n  n=%2d A_t[n]=%6.3lf B_t[n]=%6.3lf A_b[n]=%6.3lf B_b[n]=%6.3lf \n",n,A_t[n],B_t[n],A_b[n],B_b[n]);
		fprintf ( out,"\n\n  n=%2d A_t[n]=%6.3lf B_t[n]=%6.3lf A_b[n]=%6.3lf B_b[n]=%6.3lf \n",n,A_t[n],B_t[n],A_b[n],B_b[n]);
		
		if (N_La < N_l[n])
			N_La = N_l[n];
		//new end

	}//n

	

	for ( n=1; n <= N_hol; n++ )
	{
		/**/for ( m=2;m <= N_l[n]; m++ )
			is_l[n][m] = is_l[n][1];

		if (is_l[n][1] <= 0)
		{
			for ( m=1;m <= N_l[n]; m++ )
			{
				n_l[n][m] = n_[n];
				k_l[n][m] = k_[n];
				if (!is_l[n][1])
				{
					EPS_l_r[n][m] = n_l[n][m] * n_l[n][m] - k_l[n][m] * k_l[n][m];
					EPS_l_i[n][m] =  - 2.0 * n_l[n][m] * k_l[n][m];
				}
			}
		}//!is_l[n][1]
		

		if (A_t[n] >= B_t[n])
		{
			for ( m=1;m <= N_l[n]; m++ )
			{
				YC[n][m] = 0.0;
				
				h = A_t[n] / N_l[n];
				XC[n][m] = -0.5 *  A_t[n] + (-0.5 + m) * h;

				A_t_l[n][m] = h;
				B_t_l[n][m] = y_el(XC[n][m],A_t[n],B_t[n]);

				A_b_l[n][m] = A_b[n] / N_l[n];
				B_b_l[n][m] = y_el(XC[n][m],A_b[n],B_b[n]);
			}//m

		}//A_t[n] >= B_t[n]
		else
		{
			for ( m=1;m <= N_l[n]; m++ )
			{
				XC[n][m] = 0.0;
				
				h = B_t[n] / N_l[n];
				YC[n][m] = -0.5 *  B_t[n] + (-0.5 + m) * h;

				B_t_l[n][m] = h;
				A_t_l[n][m] = y_el(YC[n][m],B_t[n],A_t[n]);

				B_b_l[n][m] = B_b[n] / N_l[n];
				A_b_l[n][m] = y_el(YC[n][m],B_b[n],A_b[n]);
			}//m
		}//A_t[n] < B_t[n]

		/*
			for ( m=1;m <= N_l[n]; m++ )
			{
				EPS_l_r[n][m] = n_l[n][m] * n_l[n][m] - k_l[n][m] * k_l[n][m];
				EPS_l_i[n][m] =  - 2.0 * n_l[n][m] * k_l[n][m];
			}//m

			*/
	
	}//n

}//VVOD_ellipse

void VVOD_butterfly ( void )
{
	int n,m,m1, v,n_r;
	double A_t[200],C_t[200],B_t[200],A_b[200],C_b[200],B_b[200],n_[200],k_[200],Z_t[200],Z_b[200];

	fSkipComment( in );
	fscanf (in,"%d",&v);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	if (v)
	{
		printf ( "\n\n  Vertical butterfly");
		fprintf ( out,"\n\n  Vertical butterfly");
	}
	else
	{
		printf ( "\n\n  Horizontal butterfly");
		fprintf ( out,"\n\n  Horizontal butterfly");
	}

	for ( bum = 0, N_La=0, n=1; n <= N_hol; n++ )
	{
		fSkipComment( in );
		fscanf (in,"%d",&is_l[n][1]);
		bum += is_l[n][1];
		/*
		Бабочка - 2 симметричные трапеции. 
		v = 1 - вертикальная бабочка (основания трапеции параллельны оси )
		v = 0 - горизонтальная бабочка (основания трапеции параллельны оси )
		Для вертикальная бабочка
		/A_t[n], С_t[n] , B_t[n], Z_t[n] - верхнее, нижнее осннования , высота трапеции,  половина зазора между трапециями
		на верхней границе n-го отверстия (нумерация отверстий сверху вниз)
		A_b[n], С_b[n], B_b[n], Z_b[n]  - верхнее, нижнее осннования , высота трапеции,  половина зазора между трапециями
		на нижней  границе n-го отверстия 
		
		*/

		if (!is_l[n][1])
		{
		fSkipComment( in );
		fscanf (in,"%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
			&A_t[n],&C_t[n],&B_t[n],&Z_t[n],&A_b[n],&C_b[n],&B_b[n],&Z_b[n],&n_[n], &k_[n]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		}
		else
		{
		fSkipComment( in );
		fscanf (in,"%lf %lf %lf %lf %lf %lf %lf %lf",
			&A_t[n],&C_t[n],&B_t[n],&Z_t[n],&A_b[n],&C_b[n],&B_b[n],&Z_b[n]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		}
		if (N_La < N_l[n])
			N_La = N_l[n];
		//new end

		printf ( "\n\n  n=%2d A_t[n]=%6.3lf C_t[n]=%6.3lf B_t[n]=%6.3lf Z_t[n]=%6.3lf\n       A_b[n]=%6.3lf C_b[n]=%6.3lf B_b[n]=%6.3lf Z_b[n]=%6.3lf \n",
			n,A_t[n],C_t[n],B_t[n],Z_t[n],A_b[n],C_b[n],B_b[n],Z_b[n]);
		fprintf ( out,"\n\n  n=%2d A_t[n]=%6.3lf C_t[n]=%6.3lf B_t[n]=%6.3lf Z_t[n]=%6.3lf\n       A_b[n]=%6.3lf C_b[n]=%6.3lf B_b[n]=%6.3lf Z_b[n]=%6.3lf \n",
			n,A_t[n],C_t[n],B_t[n],Z_t[n],A_b[n],C_b[n],B_b[n],Z_b[n]);
	}//n

	n_r = (int)(Nreg * 0.5 + 0.001);
	//n_r = Nreg;

	for ( n=1; n <= N_hol; n++ )
	{
		for ( m=2;m <= N_l[n]; m++ )
			is_l[n][m] = is_l[n][1];

		if (!is_l[n][1])
		{
			for ( m=1;m <= N_l[n]; m++ )
			{
				n_l[n][m] = n_[n];
				k_l[n][m] = k_[n];
				
				EPS_l_r[n][m] = n_l[n][m] * n_l[n][m] - k_l[n][m] * k_l[n][m];
				EPS_l_i[n][m] =  - 2.0 * n_l[n][m] * k_l[n][m];
		
			}//m
		}//!is_l[n][1]

		if (!v)
		{
			for ( m=1;m <= n_r; m++ )
			{
				m1 = m + n_r;
				
				YC[n][m] = YC[n][m1] = 0.0;
				
				h = B_t[n] / n_r;
				XC[n][m] = Z_t[n] + (-0.5 + m) * h;
				XC[n][m1] = -XC[n][m];

				A_t_l[n][m1] = A_t_l[n][m] = h;
				B_t_l[n][m1] = B_t_l[n][m] = x_bat(XC[n][m], A_t[n], B_t[n], C_t[n], Z_t[n]);

				A_b_l[n][m1] = A_b_l[n][m] = B_b[n] / n_r;
				B_b_l[n][m1] = B_b_l[n][m] = x_bat(XC[n][m], A_b[n], B_b[n], C_b[n], Z_b[n]);
			}//m

		}//!v
		else
		{
			for ( m=1;m <= n_r; m++ )
			{
				m1 = m + n_r;
				
				XC[n][m1] = XC[n][m] = 0.0;
				
				h = B_t[n] / n_r;
				YC[n][m] = Z_t[n] + (-0.5 + m) * h;
				YC[n][m1] = -YC[n][m];

				B_t_l[n][m1] = B_t_l[n][m] = h;
				A_t_l[n][m1] = A_t_l[n][m] = x_bat(YC[n][m], A_t[n], B_t[n], C_t[n], Z_t[n]);

				B_b_l[n][m1] = B_b_l[n][m] = B_b[n] / n_r;
				A_b_l[n][m1] = A_b_l[n][m] = x_bat(YC[n][m], A_b[n], B_b[n], C_b[n], Z_b[n]);
			}//m
		}//v

			for ( m=1;m <= N_l[n]; m++ )
			{
				EPS_l_r[n][m] = n_l[n][m] * n_l[n][m] - k_l[n][m] * k_l[n][m];
				EPS_l_i[n][m] =  - 2.0 * n_l[n][m] * k_l[n][m];
			}//m
	
	}//n
}//VVOD_butterfly

void VVOD_ring ( void )
{
}//VVOD_ring

double y_el(double x, double a, double b)
{
	a *= 0.5;
	b *= 0.5;
	x /= a;

	return (2.0 * b * sqrt(1.0 - x * x));
	
}//y_el
	
double x_bat(double y, double a, double b, double c, double z)
{
	return  (c + (a - c) * (y - z) / b);
	
}//X_bat
			