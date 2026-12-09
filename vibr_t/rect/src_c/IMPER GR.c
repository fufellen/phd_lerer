// Proba1.cpp : Defines the entry point for the console application.
//

#include "VIBRr.h"

double H__(double ep);
double INTEGR(double w);

double q = 1.60217662e-19, // Kulon electron
hh = 1.05457180e-34, // Дж * sec const planka with chert
kb = 1.38064852e-23;   // Дж/к   8.6173303e-5 const Boltsmana eV * k-1; dj * k-1  1.38064852e-23 

void GR1_sc(double f, double T_, double mu_, double tau_, double *sigm_R, double *sigm_Im){// GR1 syface conductivity - fist variant p2_уч2013_1 Диапазон ....
	// sigm_R = sigm_inter_R  +  sigm_intra_R - real part of conductivity ????
	// sigm_Im = sigm_inter_Im  +  sigm_intra_Im - image part of conductivity?????
	// sigm_inter_R - inter real part of conductivity
	// sigm_inter_Im - inter image part of conductivity
	// sigm_intra_R - intra real part of conductivity
	// sigm_intra_Im - intra image part of conductivity
	// f - frecuancy  в ???
	//
	// working material
	double w,sigm_inter_R, sigm_intra_R, sigm_inter_Im, sigm_intra_Im;
	double  mu, T, tau_1, kf1, kf2, kf3, kf4, kf5, kf6, kf7;
	

	w = 2.0 * Pi * f;

// sreda: q hh mu T 
	//q = 1.60217662e-19;     // Kulon electron   
	//hh = 1.05457180e-34;   // Дж * sec const planka with chert
	
	/*mu = 4.005443325e-20; // Дж  или  0.25 эВ             0  0.1  0.2  0.5  1.0 //mu=mu_* 1.0e-20
	T = 300.00;             // Kelvin  //T
	tau_1 = 1.0e12;          // tau-1,  tau: 1-0.25 ps //tau_1
	*/
	mu = mu_ * 1.60217733e-19;
	T = T_;
	tau_1 = tau_ * 1.0e12;


	//kb = 1.38064852e-23;   // Дж/к   8.6173303e-5 const Boltsmana eV * k-1; dj * k-1  1.38064852e-23   
// start inter  
	kf1 = q * q/(8.000 * hh);
	kf2 = hh * w;
	kf3 = 2.000 * mu;
	kf4 = kf2 - kf3;
	kf5 = kf2  +  kf3;
	kf6 = 2.000 * T * kb;
	sigm_inter_R  =  kf1  *  ( 1.00  +  2.0 / Pi  *  atan(kf4 / kf6) );
	sigm_inter_Im = -kf1/Pi  *  log(kf5 * kf5/(kf4 * kf4 + kf6 * kf6)); 
// start intra
//	kf6 = 2.000 * T * kb;
	kf5 = Pi * hh * hh;
	kf4 = kf5 * w;
	kf1 = kf6 * q * q;
	kf2 = kf5 * tau_1;
	kf3 = kf2 * kf2 + kf4 * kf4;
	kf7 = kf1/kf3  *  log( 2.000  *  cosh(mu/kf6) );
	sigm_intra_R  =  kf2 * kf7;
	sigm_intra_Im =  kf4 * kf7;
// result sum
    *sigm_R = sigm_inter_R  +  sigm_intra_R;
	*sigm_Im = sigm_inter_Im  +  sigm_intra_Im;
}//GR1_sc

void GR2_sc(double f, double T_, double mu_, double tau_, double *sigm_R, double *sigm_Im){// GR2 syface conductivity - second variant p4_18_20_1104.2068  and  p5_25	                                          
	// sigm_R - real part of conductivity
	// sigm_Im - image part of conductivity
	// w = 2 * Pi * f - frecuancy for which is necessary conductivity
	//
	// working material
	double w,kf1, kf2, kf3, kf4, kf5;
	double  tau_1, Ef;
	
	w = 2.0 * Pi * f;
// sreda: q hh mu T Ef kb
//	q = 1.60217662e-19;     // Kulon electron 
//	hh = 1.05457180e-34;   // Дж * sec const planka with chert
//	mu = 0.25000;            0  0.1  0.2  0.5  1.0
//	T = 300.00;              Kelvin  
	//tau_1 = 1.0e12;          // tau-1,  tau: 1-0.25 ps 
	tau_1 = tau_ * 1.0e12;
//    kb = 1,38064852e-23   Дж/к   8.6173303e-5   const Boltsmana eV * k-1; dj * k-1  1.38064852e-23   
	//Ef = 4.005443325e-20;               // Дж  или  0.25 эВ       0.1 - 0.8 eV   if T=0: Ef=mu 
	Ef = mu_ * 1.60217733e-19;
// start first part 
	kf1 = q * q * Ef;
	kf2 = Pi * hh * hh;
	kf3 = kf2 * w;
	kf4 = kf2 * tau_1;
	kf5 = kf1/(kf3 * kf3  +  kf4 * kf4);
	*sigm_R  =  kf4 * kf5;
	*sigm_Im =  kf3 * kf5; 

// start second part
	kf1 = 0.2500 * q * q/hh;
	kf2 = hh * w;
	kf3 = kf2 - 2.0 * Ef;
	kf4 = kf2 + 2.0 * Ef;
	
	kf5 = (kf3 < 0.0) ? 0.0 : 1.0;
// result sum
	*sigm_R  +=  kf1 * kf5;
	*sigm_Im += kf1/Pi  *  log( fabs(kf3/kf4) );

}//GR2_sc




void EPS_GRAF(int gr, //GR=-gr - номер формулы для импеданса
					  double f_, //частота в герцах
					  double t,//толщина в мкм
					  double T_,//температура
					  double mu_,//mu_ - химический потенциал в эВ, mu = mu_ * 1.60217733e-19;
					  double tau,// tau_ - в пс, tau_1 = tau_ * 1.0e12
					  double  *Re_eps, double *Im_eps)
{
	double r1, i1,a;

	//tau_ = tau;
	//mu_ = mu_;
	GR = -gr;
	if (GR == 1)
		GR1_sc(f_, T_,mu_,tau, &r1, &i1);
	else
	if (GR == 2)
		GR2_sc(f_, T_, mu_, tau, &r1, &i1);
	else
	if (GR == 3)
		GR3_sc(f_, T_, mu_, tau, &r1, &i1);

	a = Z0 / (k0 * t);
	*Re_eps = 1.0 - a * i1;
	*Im_eps = -a * r1;
}//EPS_GRAF