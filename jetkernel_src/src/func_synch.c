//=================================================================
//
//  FUNZIONI SPETTRO SINCROTRONE
//=================================================================
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <unistd.h>
#include "Blazar_SED.h"

/**
 * \file funzioni_sincrotrone.c
 * \author Andrea Tramacere
 * \date 27-04-2004
 * \brief spettro di sincrotrone
 *
 */





//=========================================================================================
// Sync F(X) log-log interpolation
//=========================================================================================
static double F_K_53_log(struct blob * pt, double log_x){
    return log_log_interp(log_x, pt->Sync.log_F_Sync_x, pt->Sync.log_x_Bessel_min, pt->Sync.log_x_Bessel_max, pt->Sync.log_F_Sync_y, static_bess_table_size, 0);
}

static double F_K_23_log(struct blob * pt, double log_x){
    return log_log_interp(log_x, pt->Sync.log_G_Sync_x, pt->Sync.log_x_Bessel_min, pt->Sync.log_x_Bessel_max, pt->Sync.log_G_Sync_y, static_bess_table_size, 0);
}

static double F_K_ave_log(struct blob *pt, double log_x){
    return log_log_interp(log_x, pt->Sync.log_F_ave_Sync_x, pt->Sync.log_x_ave_Bessel_min, pt->Sync.log_x_ave_Bessel_max, pt->Sync.log_F_ave_Sync_y, static_bess_table_size, 0);
}

double F_K_53(struct blob * pt, double x){
    return F_K_53_log(pt, log10(x));
}

double F_K_23(struct blob * pt, double x){
    return F_K_23_log(pt, log10(x));
}
double F_K_ave(struct blob *pt, double x){
    return F_K_ave_log(pt, log10(x));
}
//=========================================================================================


//=========================================================================================
// j_nu Sync integrands
//=========================================================================================
double F_int_fix(struct blob * pt,unsigned int  ID, double nu_sync){
    //PITCH ANGLE FIXED
    double a, y,g;
    g=pt->emitters.griglia_gamma_Ne_log[ID];
    y=(nu_sync/(g*g))*pt->Sync.C2_Sync_K53;
    a=F_K_53(pt, y);
    a*=pt->emitters.Ne[ID];
    return a;
}

double F_int_fix_parallel(struct blob * pt,unsigned int  ID, double nu_sync){
    //PITCH ANGLE FIXED
    double a, y,g;
    g=pt->emitters.griglia_gamma_Ne_log[ID];
    y=(nu_sync/(g*g))*pt->Sync.C2_Sync_K53;
    a=F_K_23(pt, y);
    a*=pt->emitters.Ne[ID];
    return a;
}


double F_int_ave(struct blob * pt,unsigned int  ID, double nu_sync){
    //PITCH ANGLE AVE
    //The Astrophysical Journal, 334:L5-L8,1988 November 1
    double a, y,g;
    g=pt->emitters.griglia_gamma_Ne_log[ID];
    y=nu_sync/(g*g)*pt->Sync.C2_Sync_K_AVE;
    a=F_K_ave(pt, y);
    a*=pt->emitters.Ne[ID];
    return a;
}
//=========================================================================================





//=========================================================================================
//    integrand for alfa_nu_Sync
//=========================================================================================
double Sync_self_abs_int(struct blob *pt,unsigned int  ID, double nu_sync){
    double a,g, y, x1, x2, y1, y2, delta;
    
    

    //----------derivative-----------------
    //if i=0 forward
    //if i>0 back
    //-----------------------------------
    if(ID==0){
        x1=pt->emitters.griglia_gamma_Ne_log[ID];
        x2=pt->emitters.griglia_gamma_Ne_log[ID+1];
        y1=pt->emitters.Ne[ID]/(x1*x1);
        y2=pt->emitters.Ne[ID+1]/(x2*x2);
    }
    else{
        x1=pt->emitters.griglia_gamma_Ne_log[ID-1];
        x2=pt->emitters.griglia_gamma_Ne_log[ID];
        y1=pt->emitters.Ne[ID-1]/(x1*x1);
        y2=pt->emitters.Ne[ID]/(x2*x2);
    }
    delta=x2-x1;
    a=(y2-y1)/delta;
    g=pt->emitters.griglia_gamma_Ne_log[ID];
    if (pt->core.Sync_kernel==0){
    	y=(nu_sync/(g*g))*pt->Sync.C2_Sync_K53;
    	a*=(g*g)*F_K_53(pt, y);
    }
    else{
    	y=nu_sync/(g*g)*pt->Sync.C2_Sync_K_AVE;
    	a*=(g*g)*F_K_ave(pt, y);
    }
    //This is fixing numerical instabilities 
    if( a>0.0){
        a=0.0;
    }
    return a;   
}
//=========================================================================================

static double Sync_self_abs_int_parallel(struct blob *pt,unsigned int  ID, double nu_sync){
    double a,g, y, x1, x2, y1, y2, delta;

    //----------derivative-----------------
    //if i=0 forward
    //if i>0 back
    //-----------------------------------
    if(ID==0){
        x1=pt->emitters.griglia_gamma_Ne_log[ID];
        x2=pt->emitters.griglia_gamma_Ne_log[ID+1];
        y1=pt->emitters.Ne[ID]/(x1*x1);
        y2=pt->emitters.Ne[ID+1]/(x2*x2);
    }
    else{
        x1=pt->emitters.griglia_gamma_Ne_log[ID-1];
        x2=pt->emitters.griglia_gamma_Ne_log[ID];
        y1=pt->emitters.Ne[ID-1]/(x1*x1);
        y2=pt->emitters.Ne[ID]/(x2*x2);
    }
    delta=x2-x1;
    a=(y2-y1)/delta;
    g=pt->emitters.griglia_gamma_Ne_log[ID];
    y=(nu_sync/(g*g))*pt->Sync.C2_Sync_K53;
    a*=(g*g)*F_K_23(pt, y);

    //This is fixing numerical instabilities
    if( a>0.0){
        a=0.0;
    }
    return a;
}
//=========================================================================================





//=========================================================================================
// Radiative transfer solution for sefl abs
// see Kataoka Thesis, page 299
// tau_nu in I_nu=alfa_nu*R, so we multiply by 0.5
double solve_S_nu_Sync(struct blob * pt, unsigned int  NU_INT){
	double S_nu;
    // pt->Sync.spec.I_nu[NU_INT] = 0.0;


	// if (pt->core.do_Sync == 2) {
	// 	tau_nu = 2 * pt->core.R_sync_self_abs * pt->Sync.alfa_Sync[NU_INT];
	// 	if (tau_nu > 1e-4) {
	// 		pt->Sync.spec.I_nu[NU_INT] =
	// 				(pt->Sync.spec.j_nu[NU_INT] / pt->Sync.alfa_Sync[NU_INT])*
	// 				(1 - exp(-tau_nu*0.5));

    //     } else {
	// 		pt->Sync.spec.I_nu[NU_INT] =
	// 				(pt->Sync.spec.j_nu[NU_INT] / pt->Sync.alfa_Sync[NU_INT])*
	// 				( tau_nu*0.5 - (1.0 / 4.0) * tau_nu * tau_nu*0.5*0.5);
			
	// 	}
	// }

	// //==========================
	// //Radiative solution for no self abs
	// //limit of S_nu,alfa->0=(4/3)*R
	// if (pt->core.do_Sync == 1) {
	// 	pt->Sync.spec.I_nu[NU_INT]=pt->Sync.spec.j_nu[NU_INT] * pt->core.R_sync;
	// }
	// if (pt->core.verbose>1) {
	// 	printf("#-> nu=%e j=%e alfa=%e tau_nu=%e  I_nu=%e\n", pt->Sync.spec.nu[NU_INT], pt->Sync.spec.j_nu[NU_INT],
	// 			pt->Sync.alfa_Sync[NU_INT], tau_nu, pt->Sync.spec.I_nu[NU_INT]);
	// }
    
    S_nu = eval_S_nu_Sync(pt, pt->Sync.spec.j_nu[NU_INT], pt->Sync.alfa_Sync[NU_INT]);
    pt->Sync.spec.I_nu[NU_INT]=I_nu_to_L_nu_blob(S_nu,pt->core.Surf_region)/(16*pi*pt->core.R_sync_n_photons*pt->core.R_sync_n_photons); 
    return S_nu;
}

double eval_S_nu_Sync(struct blob *pt, double j_Sync, double alfa_Sync)
{
    double S_nu, tau_nu;
    S_nu=0;
    if (pt->core.do_Sync == 2)
    {
        tau_nu = 2 * pt->core.R_sync_self_abs *  alfa_Sync;
        if (tau_nu > 1e-4)
        {
          
            S_nu = ( j_Sync /  alfa_Sync) *
                (1.0 - (2 / (tau_nu * tau_nu)) * (1 - exp(-tau_nu) * (tau_nu + 1)));
        }
        else
        {
           
            S_nu = ( j_Sync /  alfa_Sync) *
                ((2.0 / 3.0) * tau_nu - (1.0 / 4.0) * tau_nu * tau_nu);
        }
    }

    //==========================
    
    if (pt->core.do_Sync == 1)
    {
       
        S_nu =  j_Sync * pt->core.R_sync;
    }
    
    return S_nu;
}



void set_R_Sync(struct blob * pt){
    double R_sync_Shell;
    if (strcmp(pt->core.GEOMETRY, "spherical") == 0) {
            pt->core.R_sync_self_abs = pt->core.R;
            //Radiative solution for no self abs
            //limit of S_nu,alfa->0=(4/3)*R
            pt->core.R_sync = pt->core.R* four_by_three;
            pt->core.n_sync_corr_factor=0.75;
            pt->core.R_sync_n_photons=pt->core.R;
            pt->core.R_escape = pt->core.R;

        }

        else if (strcmp(pt->core.GEOMETRY, "spherical_shell") == 0) {    
            R_sync_Shell=(1 - (1-pt->core.h_sh)*(1-pt->core.h_sh)*(1-pt->core.h_sh))*pt->core.R_sh;
            pt->core.R_sync_self_abs = R_sync_Shell;
            pt->core.R_sync = R_sync_Shell*(four_by_three);
            pt->core.n_sync_corr_factor=1.0;
            //NOTE: This is a crude approximation, should be improved 
            pt->core.R_sync_n_photons=pt->core.R_sh;
            pt->core.R_escape =R_sync_Shell;
        }
        else {
            printf("GEOMETRY variable set to wrong value, possible spherical or spherical_shell \n");
            exit(0);
        }

    }


//=========================================================================================







//=========================================================================================
//  Synchrotron emissivity j_nu_Sync
//=========================================================================================
double j_nu_Sync(struct blob * f, double nu_sync){
    double a;
    double (*pf_fint) (struct blob * ,unsigned int  ID, double nu_sync);
    if (f->core.Sync_kernel==0){
		pf_fint=&F_int_fix;
		a=integrale_Sync(pf_fint, f,  nu_sync);
		return a*f->Sync.C1_Sync_K53;
    }
    else {
    	pf_fint=&F_int_ave;
    	a=integrale_Sync(pf_fint, f, nu_sync);
    	return a*f->Sync.C1_Sync_K_AVE;
    }
}
//=========================================================================================

double eval_Sync_polarization(struct blob * f, double nu_sync){
    double p_num,p_den,pol;
    double j_F, j_G, j_ort, j_parallel;
    double alpha_F, alpha_G, alpha_ort, alpha_parallel;
    double S_ort, S_parallel;
    pol=0;
    int Sync_kernel_orig;
    double (*pf_fint) (struct blob * ,unsigned int  ID, double nu_sync);
    //EQ 6.37 R&L, for integration over N(gamma)
    //Since The integral is additive, 6.37 holds
    //p_num=P_ort-P_parallel=> integral [F(x) + G(X)] - integral [F(X) - G(X)] =  2*integral [G(X)]
    //p_den=P_ort+P_parallel=> integral [F(x) + G(X)] + integral [F(X) - G(X)] =  2*integral [F(X)]
    //pol=integral [G(X)]/integral [F(X)]
        Sync_kernel_orig = f->core.Sync_kernel;
        pf_fint=&F_int_fix_parallel;
        p_num=integrale_Sync(pf_fint, f,  nu_sync);
        pf_fint=&F_int_fix;
        p_den=integrale_Sync(pf_fint, f,  nu_sync);

        if (p_den <= 0.0) {
            return 0.0;
        }

        pol=(p_num)/(p_den);

        if (f->core.do_Sync == 2) {
            j_F=p_den*f->Sync.C1_Sync_K53;
            j_G=p_num*f->Sync.C1_Sync_K53;
            j_ort=0.5*(j_F+j_G);
            j_parallel=0.5*(j_F-j_G);
            


            Sync_kernel_orig = f->core.Sync_kernel;
            f->core.Sync_kernel=0;

            pf_fint=&Sync_self_abs_int;            
            alpha_F=integrale_Sync(pf_fint, f, nu_sync);
            alpha_F*=f->Sync.C3_Sync_K53*(f->core.B)/(nu_sync*nu_sync);

            pf_fint=&Sync_self_abs_int_parallel;
            alpha_G=integrale_Sync(pf_fint, f, nu_sync);
            alpha_G*=f->Sync.C3_Sync_K53*(f->core.B)/(nu_sync*nu_sync);

            alpha_ort=0.5*(alpha_F+alpha_G);
            alpha_parallel=0.5*(alpha_F-alpha_G);

            S_ort=eval_S_nu_Sync(f, j_ort, alpha_ort);
            S_parallel=eval_S_nu_Sync(f, j_parallel, alpha_parallel);

            if ((S_ort+S_parallel) > 0.0) {
                pol=(S_ort-S_parallel)/(S_ort+S_parallel);
            }
            else {
                pol=0.0;
            }
        }
    f->core.Sync_kernel=Sync_kernel_orig;
    return pol;
}





//=========================================================================================
// Synch self abs alfa_nu_Sync
//=========================================================================================
double alfa_nu_Sync(struct blob * f, double nu_sync){
    double a, C3;
    double (*pf_fint1) (struct blob * , unsigned int ID, double nu_sync);
    pf_fint1=&Sync_self_abs_int;
    a=integrale_Sync(pf_fint1, f,nu_sync);
    C3 = (f->core.Sync_kernel == 0) ? f->Sync.C3_Sync_K53 : f->Sync.C3_Sync_K_AVE;
    return a*C3*(f->core.B)/(nu_sync*nu_sync);
}
//=========================================================================================





//=========================================================================================
// Sync INTEGRATION WITH SIMPSON AND GRIGLIA EQUI-LOG
//=========================================================================================
double integrale_Sync(double (*pf) (struct blob *, unsigned int  ID, double nu_sync), struct blob * pt, double nu_sync ) {

    unsigned int  ID;
    double *Integrand_over_gamma_grid;
    double integral;
    double log_nu_sync, log_c2;
    int use_cached_jnu_path;
    double *log_gamma_grid;
    double log_y;
    integral =0;
    Integrand_over_gamma_grid = (double *) calloc(pt->emitters.gamma_grid_size, sizeof (double));

    use_cached_jnu_path = (pf == &F_int_fix || pf == &F_int_ave || pf == &F_int_fix_parallel && (pt->emitters.log_of_griglia_gamma_Ne_log != NULL));
    if (use_cached_jnu_path){
        log_nu_sync = log10(nu_sync);
        log_gamma_grid = pt->emitters.log_of_griglia_gamma_Ne_log;

        if (pf == &F_int_fix){
            log_c2 = log10(pt->Sync.C2_Sync_K53);
            for (ID = 0; ID < pt->emitters.gamma_grid_size ; ID++){
                log_y = log_nu_sync + log_c2 - 2.0 * log_gamma_grid[ID];
                Integrand_over_gamma_grid[ID] = F_K_53_log(pt, log_y) * pt->emitters.Ne[ID];
            }
        }
        if (pf == &F_int_ave){
            log_c2 = log10(pt->Sync.C2_Sync_K_AVE);
            for (ID = 0; ID < pt->emitters.gamma_grid_size ; ID++){
                log_y = log_nu_sync + log_c2 - 2.0 * log_gamma_grid[ID];
                Integrand_over_gamma_grid[ID] = F_K_ave_log(pt, log_y) * pt->emitters.Ne[ID];
            }
        }
        if (pf == &F_int_fix_parallel){
            log_c2 = log10(pt->Sync.C2_Sync_K53);
            for (ID = 0; ID < pt->emitters.gamma_grid_size ; ID++){
                log_y = log_nu_sync + log_c2 - 2.0 * log_gamma_grid[ID];
                Integrand_over_gamma_grid[ID] = F_K_23_log(pt, log_y) * pt->emitters.Ne[ID];
            }
        }
    }else{
        for (ID = 0; ID < pt->emitters.gamma_grid_size ; ID++){
            Integrand_over_gamma_grid[ID] =pf(pt,ID, nu_sync);
        }
    }

    integral= integr_simp_grid_equilog(pt->emitters.griglia_gamma_Ne_log, Integrand_over_gamma_grid, pt->emitters.gamma_grid_size);
    free(Integrand_over_gamma_grid);
    return integral;
}
//=========================================================================================




//=========================================================================================
double Sync_tcool(struct blob * pt, double g){
    	return g/Sync_cool(pt,g);
}
//=========================================================================================




//=========================================================================================
double Sync_cool(struct blob * pt, double g){
	double beta_gamma,c;
	beta_gamma=eval_beta_gamma(g);
    if (pt->core.Sync_kernel==0){
    	c=2.0*beta_gamma*beta_gamma*pt->Sync.UB*g*g*pt->Sync.sin_psi*pt->Sync.sin_psi;

    }
    else{
    	c=four_by_three*beta_gamma*beta_gamma*pt->Sync.UB*g*g;

    }

    return pt->Sync.COST_Sync_COOLING*c;
}
//=========================================================================================
