/ Композит   GR COMP / 0 1
/ n_eps / 1
/ if (GR) T /
/ N4  AF[1:3] / 0 400.01 5 751
/ dx dy / 450 450
/ N_fig / 0
/ Nsl N_hol Nreg / 4 1 1
/ if COMP: FORMULA / 1
/ if (FORMULA == 3) : R_Parc /
/ if COMP : N_COMP / 2
/ if COMP : n = 1 & N_sl[n], &is_sl[n], &C_sl[n] / 0 1 0.1
/ if COMP : n = 2 & N_sl[n], &is_sl[n], &C_sl[n] / 3 1 0.1
/ is_l[n] A_t[1]  B_t[1]  A_b[1]  B_b[1] Xc Yc n_[1], k_[1] / 0 300 300 300 300 0.0 0.0 3.0 0.0
/ n_[1] k_[1] / 1.0 0.0
/ is[n] h_[1] n_[2] k_[2] / 0 100 1 0
/ is[n]h_[3] n_[4] k_[4] / 0 2000 3.0 0.0
/ is[n] n_[5] k_[5] / 0 325 1.45 0.0
/ is[n] n_[5] k_[5] / 0 1.45 0.0
/ ATET[1:3] FI / 0.0 100 .0 0.0
/ AM_z[1:3] / 5 5 8
/ AM_y[1:3] / 5 11 9
/ ravn AM_x[1:3] / 1 5 11 9
/ AN_g[1:3] / 30 260 100
/ Near / 0
/ if (Near) Ax[1:3] /
/ if (Near) Ay[1:3] /
/ if (Near)Z_ob /
/ if (Near) VSE OTR POL /
/ dB / 1
