
#include "VIBRr.h"

void EPS_MET(int is, double *EPS_r, double *EPS_i);

int main ( void )
{
	int var, Nvar,q,n,p,m,M_z1,m_[21],m1,P,ns;
	int MZR,mzr,nl;
	double pp, mm, n_m, u, v, kx_, ky_, kz_, f_g, f_,Re_eps, Im_eps;
	//double u,v,u1,v1;

	
	/********************
	// Решетка из эллиптических диэлектрических цилиндров 29.08.10

	*******************/

	printf("\n Enter the quantity of variants - ");
	scanf("%d",&Nvar);

	printf("\n Enter the name for input file - ");

	scanf("%s",inf);


	if ((in = fopen(inf,"r")) == NULL)
	{
		printf("\n Error! Input file was not found! \n");
		exit(1);
	}
	printf("\n Enter the name of the file for results - ");

	scanf("%s",outf);

	if ((out = fopen(outf,"a")) == NULL)
	{
		printf("\n The target file is not opened! \n");
		exit(1);
	}

	/**/
	printf("\n ");

	
	printf("\n Will you build the schedules F(frequency)?(Y/N) - ");
	graf2 = yesno();

	if (graf2)
	{
		printf("\n Enter a name of a file for record of the table for construction of diagrams - ");
		scanf("%s",out2f);
		if ((out2 = fopen(out2f,"a")) == NULL)
		{
			printf("\n  The target file is not opened! \n");
			exit(1);
		}
		
	}
	
	

	Pi = 4.0 * atan(1.0);
	Pi_2 = 2.0 * Pi;
	pi2 = 0.5 * Pi;

	SQ_05 = sqrt(0.5);
	Z0 = 120 * Pi;
	var = 0;
	start = clock();
	
	c_ = 2.99792458;
	
	////извлечение корня
	//SQRT_COMPL(5.0, 5.0, &u, &v);
	//printf("\n\n    %6.4lf    %6.4lf", u, v);
	
/*--------------------------------------------------------------------------*/
	do
	{	
		str = clock();
		var++;
		
		VVOD(); // input 
		
		AM0( );//new захват памяти
			
		// calc. external downward ElMagn-field
		// A.L. should extend for arbitrary illumination
		
		bu_f = (AF[3] - AF[1] > 0.0000001) ? 1 : 0;
		bu_tet = (ATET[3] - ATET[1] > 0.0000001) ? 1 : 0;

		if (SIM_r > 0)//
			AM_x[1] = AM_x[3] = AM_x[2] = 1;//!!!!!!!!!!!!!!!!!

		for ( N_g = AN_g[1]; N_g <= AN_g[3]; N_g += AN_g[2] ) // LOOP for M_g optimization
		for ( M_z1 = AM_z[1]; M_z1 <= AM_z[3]; M_z1 += AM_z[2] ) // LOOP for M_z1 optimization
		for ( M_y = AM_y[1]; M_y <= AM_y[3]; M_y += AM_y[2] ) // LOOP for M_y optimization
		{
			if (ravn)
				AM_x[1] = AM_x[2] = AM_x[3] = M_y;

		for (M_x = AM_x[1]; M_x <= AM_x[3]; M_x += AM_x[2])
		{ // LOOP for M_x optimization

			//	SIM_r = 1;
			//M_y = M_x;
			//if (SIM_r >= 0)//
			//	 M_x = M_y;//
			//	
			printf("\n\n\n\n  N_g=%2d  M_z=%2d      M_x=%2d  M_y=%2d", N_g, M_z1, M_x, M_y, M_x);
			fprintf(out, "\n\n\n\n  N_g=%2d  M_z=%2d      M_x=%2d  M_y=%2d", N_g, M_z1, M_x, M_y, M_x);

			for (TET = ATET[1]; TET <= ATET[3]; TET += ATET[2])
			{
				TET_r = TET * Pi / 180.0;

				E_extern(&kx_, &ky_, &kz_);

				printf("\n\n    TET =%6.3lf    FI=%6.3lf", TET, FI);
				fprintf(out, "\n\n    TET =%6.3lf    FI=%6.3lf", TET, FI);

				for (q = 0, f = AF[1]; f <= AF[3]; f += AF[2])
				{ // LOOP over wavelengths f
					q++;



					if (fl)
					{
						if (GR && fl)
							f_g = f * 1.0e12;//частота в Гц
						lam = lam_m = c_* 1.0e+2 / f;//длина волны в мкм
						lam_n = 1000.0 * lam_m;//длина волны в нм

						f_ = f;
						lamp = f;

						FTHz = f;
					}
					else
					{
						lamp = lam_n = lam = f;//длина волны в нм
						f_ = c_ / f;
						if (GR)
							f_g = c_ / f * 1.0e17;//частота в Гц
					}

					k0 = k = Pi_2 / lam;
					k2 = k * k;

					if (fl)
					{
						printf("\n\n\n              f=  %5.3lf(THz)  lamda =  %5.3lf(mkm) ", f, lam);
						fprintf(out, "\n\n\n              f=  %5.3lf(THz)  lamda =  %5.3lf(mkm) ", f, lam);

					}
					else
					{
						printf("\n\n\n              lamda =  %5.3lf ", f);
						fprintf(out, "\n\n\n            lamda =  %5.3lf ", f);

					}

					if (!Near && graf2)
					{
						if (bu_f)
							fprintf(out2, "\n   %5.3e", f);
						if (bu_tet)
							fprintf(out2, "\n   %5.3e", TET);
					}


					if (bum)
					{
						for (n = 1; n <= N_hol; n++)//Ввод диэл. прог. металлических лайнеров
						for (m = 1; m <= N_l[n]; m++)
						{
							if (!is_l[n][m])
								continue;

							if (is_l[n][m])
							{
								if (GR)
									EPS_GRAF(is_l[n][m], f_g, H_[n], T_, n_l[n][m], k_l[n][m], &Re_eps, &Im_eps);
								else
								if (is_l[n][m] < 22)
									libmat(is_l[n][m], lam_n, &Re_eps, &Im_eps);
								else
									EPS_VO2(lf, f_, is_l[n][m], &Re_eps, &Im_eps);
							}//is_l[n][m]

							EPS_l_r[n][m] = Re_eps;
							EPS_l_i[n][m] = Im_eps;

							//printf("\n\n\n        Re_eps =  %5.3lf       Im_eps =  %5.3lf ", Re_eps, Im_eps);
							//	fprintf(out, "\n\n\n        Re_eps =  %5.3lf       Im_eps =  %5.3lf ", Re_eps, Im_eps);
						}//m
					}//bum

					if (bum1)
					{
						for (m = 2; m <= Nsl + 1; m++)//Ввод диэл. прог. металлических слоев
						{
							if (!is[m])
								continue;

							if (is[m])
							{

								if (is[m] < 0)
									EPS_GRAF(is[m], f_g, H_[m - 1], T_, n_[m], k_[m], &Re_eps, &Im_eps);
								else
								if (is[m] < 22)
									libmat(is[m], lam_n, &Re_eps, &Im_eps);
								else
									EPS_VO2(lf, f_, is[m], &Re_eps, &Im_eps);

								EPS_r[m] = Re_eps;
								EPS_i[m] = Im_eps;

								//printf("\n\n\n        Re_eps =  %5.3lf       Im_eps =  %5.3lf ", Re_eps, Im_eps);

							}//is[n]

						}//m
					}//bum1

					//Композит!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!____________________________________________________
					if (COMP)
					{
						for (ns = 1; ns <= N_COMP; ns++)
						{
							if (!N_sl[ns])
							{
								for (n = 1; n <= N_hol; n++)//Ввод диэл. прог. металлических лайнеров
								for (m = 1; m <= N_l[n]; m++)
								{
									Library_COMPOSITE(FORMULA, EPS_l_r_[n][m], EPS_l_i_[n][m], C_sl[ns], is_sl[ns], &Re_eps, &Im_eps);

									EPS_l_r[n][m] = Re_eps;
									EPS_l_i[n][m] = Im_eps;

									printf("\n\n\n    FORMULA = %2d    Re_eps =  %5.3lf       Im_eps =  %5.3lf ", FORMULA,Re_eps, Im_eps);
									fprintf(out, "\n\n\n    FORMULA = %2d    Re_eps =  %5.3lf       Im_eps =  %5.3lf ", FORMULA,Re_eps, Im_eps);
								}//m
							}//N_sl[0]


							for (m = 2; m <= Nsl + 1; m++)//Ввод диэл. прог. металлических слоев
							{

								if (m == N_sl[ns])
								{
									Library_COMPOSITE(FORMULA, EPS_r_[m], EPS_i_[m], C_sl[ns], is_sl[ns], &Re_eps, &Im_eps);

									EPS_r[m] = Re_eps;
									EPS_i[m] = Im_eps;

									printf("\n\n\n    m= %2d   Re_eps =  %5.3lf       Im_eps =  %5.3lf ", m, Re_eps, Im_eps);
									fprintf(out, "\n\n\n    m=  %2d    Re_eps =  %5.3lf       Im_eps =  %5.3lf ", m,Re_eps, Im_eps);
								}//is[n]

							}//m
						}//ns
					}//COMP
					//Композит END!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!____________________________________________________

					//Число радиальных базисных функций
					for (n = 1; n <= N_hol; n++)//new
						MR[n] = M_x;

					// correct number of angular base f-ns for polarization corrected for symmetry caused by illumionation
					//for ( P=0; P <= 1; P++ )
					{
						P = 0;
						//mfi1[P] = M_y - P;
						//mfi2[P] = M_y - (1 - P);

						mfi1[0] = mfi2[0] = M_y;

						for (M_z = MZR = 0, n = 1; n <= N_hol; n++)//new
						{
							m = N_hol - n + 1;
							//n_m = Max(n_[0],n_[m+1]);
							n_m = n_[m + 1];

							//m_[n] =  Max( (int)(H_[m] / f * n_m  * M_z1), 3); // H1/wavelength_corrected*M_z1
							//m_[n] = Max((int)(H_[m] / f * n_m  * M_z1), M_z1);
							m_[n] = M_z1;

							mzr = m_[n] * MR[m];

							MZR += mzr;
							M_z += m_[n];

						}//n


						m_t[2] = M_z;
						m_b[2] = m_t[2] - m_[N_hol] + 1;

						for (n = 3; n <= N_hol + 1; n++)
						{
							m_t[n] = m_b[n - 1] - 1;//номер верхней границы слоя
							m_b[n] = m_t[n] - m_[N_hol + 2 - n] + 1;//номер нижней границы слоя
						}

						/*
						ms =  M_z * M_x;
						M_[1] = mfi1[P] * ms; // total number of base f-ns for Ex
						M_[2] = M_[3] = mfi2[P] * ms; // total number of base f-ns for Ey and Ez.
						*/
						M_[1] = mfi1[0] * MZR; // total number of base f-ns for Ex
						M_[2] = M_[3] = mfi2[0] * MZR; // total number of base f-ns for Ey and Ez.

						MS[0] = M_[1] + M_[2] + M_[3];	// total number of base f-ns for all of E
						ms = M_z;

					}//P



					//MS_ = MS[0] + MS[1];
					MS_ = N_La * MS[0];
					M_bas = N_La * M_[1];

					printf("   M_z_calc=%2d   MS_=%3d ", M_z, MS_);
					fprintf(out, "   M_z_calc=%2d   MS_=%3d ", M_z, MS_);

					AM5();//new


					N_r[0] = 2;
					N_r[ms + 1] = N_hol + 1;
					v = 0.0;
					for (m1 = 0, n = 1; n <= N_hol; n++)
					{
						m = N_hol - n + 1; //N sloya



						h_b[m + 1] = v;

						mm = (double)m_[n];
						u = H_[m] / (mm - 1.0);

						for (p = 1; p <= m_[n]; p++)
						{
							m1++;
							N_r[m1] = m + 1;//Номер слоя, в котором расположена точка Zm[m1]
							pp = (double)p;
							Zm[m1] = v + u * (pp - 1.0);
							//		a_[m1] = 0.5 * (A_t[m] * (pp - 1.0) + A_b[m] * (mm - pp)) / (mm - 1.0);//внещние размеры неоднородности
							//		b_[m1] = 0.5 * (B_t[m] * (pp - 1.0) + B_b[m] * (mm - pp)) / (mm - 1.0);

							for (nl = 1; nl <= N_l[m]; nl++)//внещние размеры лайнеров
							{
								al_[m1][nl] = 0.5 * (A_t_l[m][nl] * (pp - 1.0) + A_b_l[m][nl] * (mm - pp)) / (mm - 1.0);
								bl_[m1][nl] = 0.5 * (B_t_l[m][nl] * (pp - 1.0) + B_b_l[m][nl] * (mm - pp)) / (mm - 1.0);

							}

						}//p
						v = Zm[m1];
					}//n

					hm1[1] = hm1[ms + 1] = 0.0;
					for (m = 2; m <= ms; m++)
					{
						hm[m] = Zm[m] - Zm[m - 1];
						hm1[m] = (hm[m] > 1.0e-7) ? 1.0 / hm[m] : 0.0;

					}


					N_corn = 2;
					Alap = AllocC(MS_, MS_); // alloc memory for matrix inversion using MKL
					Blap = AllocC(N_corn, MS_); // alloc memory for right side for matrix inversion using MKL

					k0 = k;

					for (m = 1; m <= Nsl + 1; m++)
					{
						k2_r[m] = k2 * EPS_r[m];
						k2_i[m] = k2 * EPS_i[m];

						//if (n_eps)
						//{
						//	k_r[m] = k * n_[m];
						//	k_i[m] = -k * k_[m]; // "-" minus sign to aliign with exp(iwt) 
						//}
						//else
						//{
						//	SQRT_COMPL(k2_r[m], k2_i[m], &u, &v);
						//	k_r[m] = u;
						//	k_i[m] = v;
						//}
					}

					kz = k * kz_;
					ky = k * ky_;
					kx = k * kx_;	// due to illum.azimuth along Y-axis		

					EXTERN(E, H);  // calc. El.Magn field accounting for refl.&propagation through 5 solid layers

					//if (H_[0] < 0.5)
					if (!Near)
					{
						printf("\n  p  q    Rpq    Tpq         delta P      for s - POLARIZATION");
						fprintf(out, "\n  p  q     Rpq         Tpq            delta P      for s - POLARIZATION");
						printf("\n  p  q    Rpq    Tpq   N=10lg(Rp/Rs)  delta P      for p - POLARIZATION");
						fprintf(out, "\n  p  q     Rpq         Tpq   N=10lg(Rp/Rs)  delta P     for p - POLARIZATION");

					}
					/*
					else
					{
					printf ("\np  q     Rpq         Tpq             Psum        Psum * Tp       delta P");
					fprintf( out,"\n  q     Rpq         Tpq             Psum        Psum * Tp       delta P");
					}
					*/


					F_df(q); //new освобождение памяти

					FM5();

					if (graf2 && Near)
						fprintf(out2, "\n     fffffffffff");
				}/* f */ // LOOP over wavelengths f
			}//TET


			if (graf2)
				fprintf(out2, "\n     fffffffffff");


			if (graf1)
				fprintf(out1, "\n     fffffffffff");

			// LOOP for M_x optimization	
		}//Mx
	}/* N_g */ 
		
	
	FM1( ); 
	FM2( );
	FM3( );
	FM0( );//new освобождение памяти	
	fflush( out );
	
	/*tim ( str);*/
	tim ( str);
	printf ( "\n\n\n__________________________________________________________________");
	fprintf ( out,"\n\n\n__________________________________________________________________");

	} while( var <  Nvar );

		
	if ( Nvar > 1 )
		tim ( start);
	return ( 0 );
}   /*  end main  */

void SQRT_COMPL(double x, double y, double *u, double *v)
{
	double mod, arg;

	mod = sqrt(sqrt(x * x + y * y));
	arg = atan2(y, x) * 0.5;

	*u = mod * cos(arg);
	*v = mod * sin(arg);
}
double jn_m(int n,double x)
{
	double dn;
	
	dn = (double)n;
	return ( dn * log(0.5 * x / dn) < -68.0 ? 0.0 : jn(n,x) );
}//jn_m

void EPS_MET(int is, double *EPS_r, double *EPS_i)
{
	if ( is == 2 )
	{
		*EPS_r = Ag(f,0);
		*EPS_i = Ag(f,1);
	}
	else 
		if ( is == 3 )
		{
			*EPS_r = Au(f,0);
			*EPS_i = Au(f,1);
		}
		else
			if ( is == 1 )
			{
				*EPS_r = Cu(f,0);
				*EPS_i = Cu(f,1);
			}
}
