// Proba1.cpp : Defines the entry point for the console application.
//

#include "VIBRr.h"

double H__(double ep);
double INTEGR(double w);

double mu,T;   

double q_ = 1.60217662e-19, // Kulon electron
		hh_ = 1.05457180e-34, // Дж * sec const planka with chert
		kb_ = 1.38064852e-23;   // Дж/к   8.6173303e-5 const Boltsmana eV * k-1; dj * k-1  1.38064852e-23
void GR3_sc(double f, double T__, double mu_, double tau_, double *sigm_R, double *sigm_Im){// GR3 syface conductivity INTEGRAL - third variant    p3_acsphotonic 2E5b00209.pdf	                                          
	// sigm_R = sigm_inter_R  +  sigm_intra_R - real part of conductivity 
	// sigm_Im = sigm_inter_Im  +  sigm_intra_Im - image part of conductivity
	// sigm_inter_R - inter real part of conductivity
	// sigm_inter_Im - inter image part of conductivity
	// sigm_intra_R - intra real part of conductivity
	// sigm_intra_Im - intra image part of conductivity
	// f - frecuancy  в ???
	// T - temperature  в Kelvin
	//
	// working material
	double w,sigm_inter_R, sigm_intra_R, sigm_inter_Im, sigm_intra_Im;
	double    tau_1, kf1, kf6;
	 
	
	w = 2.0 * Pi * f;

	mu = mu_ * 1.60217733e-19;
	T = T_ ;
	tau_1 = tau_ * 1.0e12;

// start intra
	kf6 = 2.0 * T * kb_;
	kf1 = kf6 * q_ * q_ / (Pi * hh_ * hh_); //2*T*kb*e*e/(Pi * h * h)
	kf1 *= log( 2.0  *  cosh(mu/kf6) ) / (w * w + tau_1 * tau_1);

	sigm_intra_R  =  kf1 * tau_1;
	sigm_intra_Im =  kf1 * w;

// start inter  
	kf1 = q_ * q_ /(4.0 * hh_);
	sigm_inter_R  =  kf1  *  H__(0.5 * w);
	sigm_inter_Im = kf1  * 4.0 * w / Pi  * INTEGR(w); 
	
// result sum
    *sigm_R = sigm_inter_R  +  sigm_intra_R;
	*sigm_Im = sigm_inter_Im  +  sigm_intra_Im;

}//GR3_sc

double H__(double ep)
{
	double x1,x2;

	x1 = 1.0 / (kb_ * T);
	x2 = x1 * mu;
	x1 *= hh_ * ep;

	return ( sinh(x1) / ( cosh(x2) + cosh(x1)) );
}//E

double INTEGR(double w)
{
	double A_=5.0,A,e_,h,f,In,Hw;
	int N=100,n;

	Hw = H__(0.5 * w);

	A = A_ * mu / hh_;
	h = A / N;

	In = - 0.25 * (Hw - 1.0) / w * log( (2.0 * A - w) / (2.0 * A + w) );

	for ( n=0; n < N; n++ )
	{
		e_ = h * ((double)n + 0.5);

		if (fabs(e_ - 0.5 * w) < 1.0e-8)
			e_ += 1.0e-8;

		f = (H__(e_) - Hw) / (w * w - 4.0 * e_ * e_);
		In += h * f;
	}//n

	return In;
}

