
#include "VIBRr.h"


void MATR_( void)
{
	// i - index of observation component i=1,2,3 for Ex,Ey,Ex - corresp.
	// i1 - index of source component i1=1,2,3 for Ex,Ey,Ex - corresp.
	
	// ii - index of result
	int mz,mz1,mf,mf1,mr,mr1,m,m1,i,i1,ii,/*fin_,m_,m1_,*/
		n_hol,n_hol1,mb,mb1,nl,nl1;
	double rg1,ig1,x,y,u,v,c,c1,s,s1,R,R1,rg,ig,*ACab,*ACab1,*ASab,*ASab1;
	int *ANo,*ANo1;
		
	for ( ii=0, i=1; i <= 3; i++ )
	{
		ANo = No[i];//наблюдения observation

		for ( i1=1; i1 <= 3; i1++ )
		{
			ii++;
			ANo1 = No[i1];//наблюдения observation

			{
				int ***ANo_b,***ANo_b1;
				int **BNo_b,**BNo_b1;
	
				double **g_r_z2 = g_r[ii];
                double **g_i_z2 = g_i[ii];
	
				for ( mz=1; mz <= ms; mz++ )
				{ // loop over observation
					double *g_r_z = g_r_z2[mz];
                    double *g_i_z = g_i_z2[mz];
						
					n_hol = N_r[mz] - 1;//new
					
					ACab = C_alb[n_hol];
					ASab = S_alb[n_hol];

					ANo_b = No_bas[mz];		
					
					for ( nl=1; nl <= N_La; nl++ )
					{
						BNo_b = ANo_b[nl];
						
						//fin_ =(fin && nl == 2) ? 1 : 0;
						
						for ( mr=1; mr <= M_x; mr++ )
						{
							//for ( mr=1; mr <= MR[n_hol]; mr++ )//new
							for ( mf=1; mf <= M_y; mf++ )
							{
								//mb = No_bas[mz][mr][mf][nl];	
								mb = BNo_b[mr][mf];	
								
								R = R_c2[mb];
								
								//m = No[i][mb];
								m = ANo[mb];

								c = ACab[nl]; 
								s = ASab[nl];
	
								for ( mz1=1; mz1 <= ms; mz1++ )
								{
									ANo_b1 = No_bas[mz1];

									n_hol1 = N_r[mz1] - 1;//new

									ACab1 = C_alb[n_hol1];
									ASab1 = S_alb[n_hol1];
										
									rg = R * g_r_z[mz1];
									ig = R * g_i_z[mz1];
								
									for ( nl1=1; nl1 <= N_La; nl1++ )
									{
										BNo_b1 = ANo_b1[nl1];

										if (nl != nl1)
										{
											c1 = ACab[nl1]; 
											s1 = ASab[nl1];
						
											u = c * c1 + s * s1;
											v = s * c1 - c * s1;

											x = u * rg - v * ig;
											y = u * ig + v * rg;

											rg1 = x;
											ig1 = y;
										}
										else
										{
											rg1 = rg;
											ig1 = ig;
										}
										/**/

										for ( mr1=1; mr1 <=  M_x; mr1++ )
										{
											//for ( mr1=1; mr1 <=  MR[n_hol1]; mr1++ )//new
											for ( mf1=1; mf1 <= M_y; mf1++ )//new
											{	
												//mb1 = No_bas[mz1][mr1][mf1][nl1];	
												mb1 = BNo_b1[mr1][mf1];	
										
												R1 = R_c2[mb1];
								
												//m1 = No[i1][mb1];
												m1 = ANo1[mb1];
										
												Alap[m][m1].real += R1 * rg1;
												Alap[m][m1].imag += R1 * ig1;
												
												/*
												if (fin_)
												{
													m_ = No_bas[mz][nl1][mr][mf];
													m1_ = No_bas[mz1][nl][mr1][mf1];
													m_ = No[i][m_];
													m1_ = No[i1][m1_];
													Alap[m_][m1_].real = Alap[m][m1].real;
													Alap[m_][m1_].imag = Alap[m][m1].imag;
												}
												*/
																				
											}//mf1
										}//mr1
									}//nl1
								}//mz1
								
							}//mf
						}//mr
					}//nl
								
				}//mz // loop over observation
				
			}//P
		}//i1
	}//i
			                                                                                                                                                             
}//MATR