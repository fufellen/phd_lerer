
#include "VIBRr.h"



void EPS_VO2(int lf,double f, int sostav, double *EPS_r, double *EPS_i)
{
	double EPS_besk = 12,  u;
	double omega_p = 1.4e3, omega_d = 57.5;//!!!!!!!!!!!!!!!!!!!!!!โ รร๖
	double sigma_0 = 3.0e+5, sigma_cool = 200.0, sigma_hot = 2.0e+5, sigma;
	double omega;
	
	// lf=1 - dlina volni, lf=0 - chastota
	
	omega = 2.0 * Pi * ( (lf) ? 299.8 / f : f );
	
	sigma = (sostav == 22) ? sigma_cool : sigma_hot;

	u = omega_p * omega_p / (omega * omega + omega_d * omega_d);

	u *= sigma / sigma_0;

	
	*EPS_r = EPS_besk - u;
	*EPS_i = -u * omega_d / omega;
}//EPS_VO2