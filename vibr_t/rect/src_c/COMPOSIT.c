
#include "VIBRr.h"


void COMPOSITE(double R_eps_m, double I_eps_m, //диэл. проницаемость материала диэлектрика слоя
	double C, int n_mat, double *R_eps_c, double *I_eps_c)
{
	double Re_eps, Im_eps, rh,ih,rp, ip, u, v;

	libmat(n_mat, f, &Re_eps, &Im_eps);

	u = Re_eps - R_eps_m;
	v = Im_eps - I_eps_m;
	rh = Re_eps + 2.0 * R_eps_m;
	ih = Im_eps + 2.0 * I_eps_m;
	divide_(u, v, rh, ih, &rp, &ip);

	u = 1.0 + 2.0 * C * rp;
	v = 2.0 * C * ip;
	rh = 1.0 - C * rp;
	ih = - C * ip;
	divide_(u, v, rh, ih, &rp, &ip);

	mult_(R_eps_m, I_eps_m, rp,ip, &u, &v);
	*R_eps_c = u;
	*I_eps_c = v;

}//COMPOSITE


void COMPOSITE_3(double R_eps_m, 	double I_eps_m, //Re&Im диэл. проницаемости материала слоя
	double C1, double C2,//концентрация н/частиц
	int n_mat_1, int n_mat_2, //номер из базы данных диэл. проницаемость материала н/частиц
	double* R_eps_c, double *I_eps_c)//диэл. проницаемость композита 
{
	double Re_eps, Im_eps,  C_[3],rh, ih, u, v, r_CP, i_CP;
	int i,n,I=2;

	C_[1] = C1;
	C_[2] = C2;

	for (r_CP = i_CP = 0.0, i = 1; i <= 2; i++)
	{
		n = (i == 1) ? n_mat_1 : n_mat_2;
		libmat(n, f, &Re_eps, &Im_eps);
		
		u = Re_eps - R_eps_m;
		v = Im_eps - I_eps_m;
		rh = Re_eps + 2.0 * R_eps_m;
		ih = Im_eps + 2.0 * I_eps_m;
		divide_(u, v, rh, ih, &u, &v);
		r_CP += C_[i] * u;
		i_CP += C_[i] * v;
	}

	u = 1.0 + 2.0 * r_CP;
	v = 2.0 * i_CP;
	rh = 1.0 - r_CP;
	ih = -i_CP;
	divide_(u, v, rh, ih, &u, &v);

	mult_(R_eps_m, I_eps_m, u, v, &u, &v);
	*R_eps_c = u;
	*I_eps_c = v;
}//COMPOSITE 3


void COMPOSITE_me(double R_eps, double I_eps, //эпс матрицы
	double C,// концентрация наночастиц
	int n_mat, // номер диэлектрика наночастиц
	double *R_eps_c, double *I_eps_c// эффективная эпс
	)
{
	double Re_eps, Im_eps, rh, ih, u, v;

	libmat(n_mat, f, &Re_eps, &Im_eps);

	u = Re_eps - R_eps;
	v = Im_eps - I_eps;

	mult_(3.0 * R_eps, 3.0 * I_eps, u, v, &u, &v);

	rh = Re_eps + 2.0 * R_eps;
	ih = Im_eps + 2.0 * I_eps;

	divide_(u, v, rh, ih, &rh, &ih);

	*R_eps_c = 1.0 + (1.0 - C) * (R_eps - 1.0) + C * rh;
	*I_eps_c = (1.0 - C) * I_eps + C * ih;

}//COMPOSITE

void Library_COMPOSITE(int FORMULA, double R_eps, double I_eps, //эпс матрицы
	double C,// концентрация наночастиц
	int n_mat, // номер диэлектрика наночастиц
	double *R_eps_c, double *I_eps_c)// эффективная эпс
{
	double R_e, I_e;
	
	if (FORMULA == 1)
	COMPOSITE(R_eps, I_eps, C, n_mat, &R_e, &I_e);
	else
	if (FORMULA == 2)
		BRUGGEMAN(R_eps, I_eps, C, n_mat, &R_e, &I_e);
	else
	if (FORMULA == 3)
		COMPOSITE_MLWA(R_eps, I_eps, C, n_mat, R_parc, &R_e, &I_e);
	else
		COMPOSITE_me(R_eps, I_eps, C, n_mat, &R_e, &I_e);

	*R_eps_c = R_e;
	*I_eps_c = I_e;
}//Library_COMPOSITE