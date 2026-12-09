
#include "VIBRr.h"

void VVOD ( void )
{
	int n,m;
	double u;

	/*
	G_S_2 – решетка из Nreg прямоугольных неоднородностей.
	Сделана на основе G_S_1. 
	Можно использовать для неоднородностей произвольной формы, если представить неоднородность
	как совокупность нескольких прилегающих прямоугольных неоднородностей.
	09.12.12
	*/


		
	/*
	Параметры цикла по длине волны
	*/

	fSkipComment( in );
	fscanf (in,"%lf %lf %lf",&AF[1],&AF[2],&AF[3]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

	fSkipComment( in );
	fscanf (in,"%lf %lf",&dx,&dy);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

	//N_fig =0 - прямоугольные неоднородности. Их число - Nreg
	//N_fig = 1 - эллипс, который аппроксимируется Nreg прямоугольниками. Оси эллипсов - 
	/*
		A, B -размеры прямоугольных неоднородностей. a_, b_ -его полуоси
	

	*/

	/*
		 Углы падения и расположения вибраторов в системе координат, у которой 
			ось Z перпендикулярна подложке, вдоль вибратора
			ось X перпендикулярна вибратору.
			ось Y перпендикулярна вибратору.
			
		*/
	

	/*
		Нумерация диэлектриков
		0 - неоднородность.n_[0],k_[0] - действительная и мнимая части показателя преломления внутренней части неоднородности
						   n_in,k_in - действительная и мнимая части показателя преломления внешней части неоднородности
		
		1 - диэлектрик над решеткой. Из него падает волна. Этот диэлектрик может быть:
				полубесконечный, для этого нужно положить H_[0] = 0;
				б) если положить H_[0] =  1, то диэлектрик двухслойный, верхний слой - полубесконечный воздух, 
					затем слой с показателем преломления n_[1], коэффициенты преломления и отражения рассчитываются
					по формуле Френеля. В этом случае толщина слоя не влияет на характеристики. 
		
		2 - слой, в котором находится неоднородность. Его толщина H_[1].
		3,4,5 - подложка.Толщина 3- го слоя - H_[2], 4 - г - H_[3]. Слой 5 - полубесконечный. 
		
		Если is[n] = 0, то считывается из файла с ч.д
		{
			n_[n], k_[n] - действительная и мнимая части показателя преломления.
			k_[1] = 0 ОБЯЗАТЕЛЬНО!!!!!!
		}
		Если , то определяются в базе данных для металлов.
		is[n]= 1 медь
		is[n]= 2 - серебро
		is[n]= 3 - золото

		numbering dielectrics
		 0 - neodnorodnost.n_ [0], k_ [0] - real and imaginary parts of the refractive index inside the inhomogeneity
		 n_in, k_in - real and imaginary parts of the refractive index of the outer part of the heterogeneity

		 1 - dielectric above the grate. From this incident wave. This insulator can be:
		 semi-infinite, you just need to put H_ [0] = 0;
		 b) if we put H_ [0] = 1, the two-layer dielectric, the top layer - a semi-infinite air
		 then layer with refractive index n_ [1], the coefficients of refraction and reflection are calculated
		 by Fresnel's formula. In this case, the thickness does not affect performance.

		 2 - layer, which is heterogeneous. Its thickness H_ [1].
		 3,4,5 - podlozhka.Tolschina third layer - H_ [2], 4 - z - H_ [3]. Layer 5 - a semi-infinite.

		 If is [n] = 0, then read from a file with ch.d
		 {
		 n_ [n], k_ [n] - real and imaginary parts of refractive index.
		 k_ [1] = 0 ALWAYS !!!!!!
		 }
		 If, then defined in the database for metals.
		 is [n] = 1 copper
		 is [n] = 2 - Silver
		 is [n] = 3 - Gold


	 */
	// Obshee chislo sloev - Nsl + 1. Numeratcia sverhu: 
	//pervii polubeskonechnii - otkuda padaet volna (vozduh), Nsl + 1 - polubeskonechnaia podlojka.
	// N_hol количество слоев, в которых расположена неоднородность. Нумерация этих слоев 2, .... N_hol < 20.
	//решетка из Nreg прямоугольных неоднородностей
	fSkipComment( in );
	fscanf (in,"%d %d %d",&Nsl,&N_hol,&Nreg);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	
	AM1( );//new
	AM2( );//new	
	
	
	for ( N_La=0, n=1; n <= N_hol; n++ )
	{
		/*
			N_l[n] - количество прямоугольников в неоднородности в слое с номером n. В этой программе все N_l[n]=Nreg
		*/
		
		N_l[n] = Nreg;
		if (N_La < N_l[n])
			N_La = N_l[n];
		//new end
	}

	AM3( );//new

	//параметры прямоугольников
	//  N_l[n] - количество прямоугольников в неоднородности в слое с номером n.  
	for ( u = 0, n=1; n <= N_hol; n++ )
	{
		for ( m=1;m <= N_l[n]; m++ )
		{
			/*
			параметры прямоугольников
			A_t_l[n][m], B_t_l[n][m] - оси m-го прямоугольника на верхней границе n-го отверстия
			A_b_l[n][m], B_b_l[n][m] - оси m-го прямоугольника на нижней  границе n-го отверстия 
			XC[n][m],YC[n][m] - координаты центра m-го прямоугольника на верхней границе n-го отверстия
			EPS_l_r[n][m], EPS_l_i[n][m] - действительная и мнимая часть комплекснодиэлектрической проницаемости  m-го прямоугольника n-го отверстия
			n_l[n][m], k_l[n][m] - действительная и мнимая часть комплексного показателя преломления m-го прямоугольника n-го отверстия
			
			В ПРОГРАММЕ ПОЛАГАТСЯ, что внутри слоя A_t_l[n][m] / B_t_l[n][m] != A_t[n] / B_t[n],  A_b_l[n][m] / B_b_l[n][m] != A_b[n] / B_b[n]
			
			*/
			
			fSkipComment( in );
			fscanf (in,"%lf %lf %lf %lf %lf %lf %lf %lf",
				&A_t_l[n][m],&B_t_l[n][m], &A_b_l[n][m], &B_b_l[n][m],&XC[n][m],&YC[n][m],&n_l[n][m], &k_l[n][m]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
			
			/*
			A_t[n] = A_t_l[n][m];
			B_t[n] = B_t_l[n][m];
			A_b[n] = A_b_l[n][m];
			B_b[n] = B_b_l[n][m];
			

			u += (A_t_l[n][m] / A_t[n] - B_t_l[n][m] / B_t[n]) + ( A_b_l[n][m] / A_b[n]- B_b_l[n][m] / B_b[n]);
			*/
	
			EPS_l_r[n][m] = n_l[n][m] * n_l[n][m] - k_l[n][m] * k_l[n][m];
			EPS_l_i[n][m] =  - 2.0 * n_l[n][m] * k_l[n][m];
		}//m
	}//n

	Ekv = (fabs(u) > 0.0001) ? 0 : 1;

	H_s = 0.0;
	for ( e = 0, n=1; n <= Nsl+1; n++ )
	{ // loop over 6 materials
		fSkipComment( in );
		//fscanf (in,"%d",&is[n]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		is[n] = 0;
		e += is[n];
		
		//if (!is[n])
		if (n <=1 || n == Nsl+1)
		{
			fSkipComment( in );
			fscanf (in,"%lf %lf ",&n_[n],&k_[n]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	
		}
		else
		{
			fSkipComment( in );
			fscanf (in,"%lf %lf %lf ",&H_[n-1],&n_[n],&k_[n]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
			H_s += H_[n-1];
		}
		
		EPS_r[n] = n_[n] * n_[n] - k_[n] * k_[n];
		EPS_i[n] =  - 2.0 * n_[n] * k_[n];

	} // // loop over 6 materials
		
	// 2*t_ - общая толщина слоев с неоднородностью

	for ( t_ = 0.0, n=1; n <= N_hol; n++ )
	{
		h_[n] = 0.5 * H_[n];
		t_ += h_[n];
	}

		
	/*
	 Углы падения и расположения вибраторов в системе координат, у которой 
		ось Z перпендикулярна подложке, вдоль вибратора
		ось X перпендикулярна вибратору.
		ось Y перпендикулярна вибратору.
	*/
	/*внешнее поле exp(i(kx*x+ky*y+kz*z)) пока из первой области.
	В данной задаче плоскость падения X = 0. kz = 0.
	  Pol = 0 - s - поляризация.  Магнитное поле лежит в плокости падения, Электрическое поле перпендикулярно плокости падения.
	  Pol = 1 - p - поляризация. Электрическое поле лежит в плокости падения, магнитное поле перпендикулярно плокости падения.
	  Параметры цикла по углу ( в градусах) падения.
	  Угол TET - отсчитывается от нормали к подлжке -от оси Z.
	*/

	
	// POLARIZATION and incident angle 
	// A.L. illumination azimuth is presently along Y-axis, should be specified as input
	fSkipComment( in );
	fscanf (in,"%lf  %lf",&TET,&FI);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	TET_r = TET * Pi / 180.0;
	FI_r = FI * Pi / 180.0;

	//FI_r_ = FI_r;
	FI_r_ = Pi * 0.5;
	//FI_r_ = 0.0;
	/*
	SIM_r=0 Частичный учет симметрии матрицы - только по M_z. Кроме того, принудительно задается M_r = M_fi
	SIM_r=-1 Частичный учет симметрии матрицы - только по M_z. Цикл по M_r работает
	*/
	/*
	M_z,M_fi,M_r - число  базисных функций по z, fi, r
		*/

	SIM_r = - 1;
	
	//M_z coefficient for numkber of Z-axis base functions;
	// AM_z loop start[1], step[2], finish[3] for M_r optimization
	fSkipComment( in );
	fscanf (in,"%d %d %d",&AM_z[1],&AM_z[2],&AM_z[3]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	
	//M_fi number of angular base functions;
	// AM_fi loop start[1], step[2], finish[3] for M_fi optimization
	fSkipComment( in );
	fscanf (in,"%d %d %d",&AM_fi[1],&AM_fi[2],&AM_fi[3]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	
	//M_r number of radial base functions;
	// AM_r loop start[1], step[2], finish[3] for M_r optimization
	fSkipComment( in );
	fscanf (in,"%d %d %d",&AM_r[1],&AM_r[2],&AM_r[3]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	


	/*
	N_g - число членов в функции Грина.
	*/
	// N_g half truncation number for q and p Flouqeut harmonics
	// A.L. N_g for p and q should be separated!!!
	// AN_g loop start[1], step[2], finish[3] for N_g optimization
	fSkipComment( in );
	fscanf (in,"%d %d %d",&AN_g[1], &AN_g[2], &AN_g[3]);//!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

	
//Конец ввода числовых данных

		
//____________________________________________________________________________________________________________	
	
	printf ( "\n\n    TET =%6.3lf    FI=%6.3lf",TET,FI);
	fprintf ( out,"\n\n    TET =%6.3lf    FI=%6.3lf",TET,FI);	
	
	printf ( "\n\n  dx =%6.3lf  dy =%6.3lf",dx,dy);
	fprintf ( out,"\n\n  dx =%6.3lf  dy =%6.3lf",dx,dy);
	
	/*
	for ( n=1; n <= N_hol; n++ )
	{
		//new
		printf ( "\n\n  n=%2d Ax_t[n]=%6.3lf Ay_t[n]=%6.3lf Ax_b[n]=%6.3lf Ay_b[n]=%6.3lf fi_0[n]=%5.2lf\n",n,A_t[n],B_t[n],A_b[n],B_b[n], fi_0[n]);
		fprintf ( out,"\n\n  n=%2d Ax_t[n]=%6.3lf Ay_t[n]=%6.3lf Ax_b[n]=%6.3lf Ay_b[n]=%6.3lf fi_0[n]=%5.2lf\n",n,A_t[n],B_t[n],A_b[n],B_b[n], fi_0[n]);

		fi_0[n] *= Pi /180.0;

		c_fi0[n] = cos(fi_0[n]);
		s_fi0[n] = sin(fi_0[n]);
		//new end
	}
	*/
	for ( n=1; n <= Nsl+1; n++ )
	{
		if (n > 1 && n < Nsl+1)
		{
			if (is[n])
			{
				printf ( "\n  n=%1d metall is[n]=%1d  H[%1d] =%6.3lf",n,is[n],n,H_[n-1]);
				fprintf ( out,"\n  n=%1d metall is[n]=%1d  H[%1d] =%6.3lf",n,is[n],n,H_[n-1]);
			}
			else
			{
				printf ( "\n  n[%1d]=%8.5lf  k[%1d] =%8.5lf  H[%1d] =%6.3lf",n,n_[n],n,k_[n],n-1,H_[n-1]);
				fprintf ( out,"\n  n[%1d]=%8.5lf  k[%1d] =%8.5lf  H[%1d] =%6.3lf",n,n_[n],n,k_[n],n-1,H_[n-1]);
			}
			if (n <= 1 + N_hol)
			{
				printf ( "  Hole");
				fprintf ( out,"   Hole");
			}
		}
		else
		{
			if (is[n])
			{
				printf ( "\n n=%1d metall is[n]=%1d",n,is[n]);
				fprintf ( out,"\n n=%1d metall is[n]=%1d",n,is[n]);
			}
			else
			{
				printf ( "\n  n[%1d]=%8.5lf  k[%1d] =%8.5lf",n,n_[n],n,k_[n]);
				fprintf ( out,"\n  n[%1d]=%8.5lf  k[%1d] =%8.5lf",n,n_[n],n,k_[n]);
			}
		}
	}//n

	for ( n=1; n <= N_hol; n++ )
		for ( m=1;m <= N_l[n]; m++ )
		{
			//B_b_l[n][m] = A_b_l[n][m] * B_b[n] / A_b[n];
			//B_t_l[n][m] = A_t_l[n][m] * B_t[n] / A_t[n];

			printf ( "\n\n  n_hol=%2d  n_squ=%2d \n   A_t[n][m]=%6.3lf  B_t[n][m]=%6.3lf\n   A_b[n][m]=%6.3lf  B_b[n][m]=%6.3lf",
				n,m,A_t_l[n][m],B_t_l[n][m], A_b_l[n][m],B_b_l[n][m]);
			fprintf ( out,"\n\n  n_hol=%2d  n_squ \n   A_t[n][m]=%6.3lf  B_t[n][m]=%6.3lf\n   A_b[n][m]=%6.3lf  B_b[n][m]=%6.3lf",
				n,m,A_t_l[n][m],B_t_l[n][m], A_b_l[n][m],B_b_l[n][m]);

			printf ( "\n   X_c[n][m]=%6.3lf  Y_c[n][m]=%6.3lf\n   n_l[n][m]=%6.3lf  k_l[n][m]=%6.3lf",
				XC[n][m],YC[n][m], n_l[n][m], k_l[n][m]);
			fprintf ( out,"\n   X_c[n][m]=%6.3lf  Y_c[n][m]=%6.3lf\n   n_l[n][m]=%6.3lf  k_l[n][m]=%6.3lf",
				XC[n][m],YC[n][m], n_l[n][m], k_l[n][m]);
		}
		
}   /*  end VVOD  */


	  
