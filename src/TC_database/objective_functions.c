/*@ ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 **
 **   Project      : MAGEMin
 **   License      : GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007
 **   Developers   : Nicolas Riel, Boris Kaus
 **   Contributors : Moccetti, N. B., Dominguez, H., Assunção J., Green E., Dolejš, D., Berlie N., and Rummel L.
 **   Organization : Institute of Geosciences, Johannes-Gutenberg University, Mainz
 **   Contact      : nriel[at]uni-mainz.de, kaus[at]uni-mainz.de
 **
 ** ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ @*/
/**
	List of objective functions used for non-linear minimization and to generate pseudocompounds
*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <complex.h> 

#include "nlopt.h"
#include "../MAGEMin.h"
#include "../toolkit.h"
#include "objective_functions.h"
#include "DEW_aq_solver.h"

/**************************************************************************************/
/**************************************************************************************/
/************IGNEOUST DATABASE (Tomlinson & Holland 2021, Su et al., 2026)************/
/**************************************************************************************/
/**************************************************************************************/
/**
    Endmember to xeos for ilm
*/

static inline double rlog(double complex z)
{
#if defined(__APPLE__)
    return (cimag(z) == 0.0) ? log(fabs(creal(z))) : creal(clog(z));
#else
    return creal(clog(z));
#endif
}

void p2x_igd_ilm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]    = d->p[0];
    d->iguess[0]    = 1.0 -d->p[2];
    d->iguess[3]   = d->p[0] + d->p[3];
    d->iguess[1]    = (-d->p[0] -d->p[1] -d->p[2] + 1.0)/(1.0 -d->p[2]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for cpx
*/
void p2x_igd_cpx(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[6]   = d->p[3];
    d->iguess[5]    = d->p[4];
    d->iguess[7]    = 0.5*d->p[5];
    d->iguess[3]    = d->p[6];
    d->iguess[8]    = d->p[9];
    d->iguess[1]    = d->p[2] + d->p[3] + d->p[4] + d->p[5];
    d->iguess[2]    = -d->p[0] -d->p[2] -d->p[3] -d->p[4] -d->p[5] -d->p[6] -d->p[9] + 1.0;
    d->iguess[0]    = 0.5*(2.0*d->p[1] + d->p[8])/(-0.5*d->p[0] -d->p[2] -d->p[3] -d->p[4] - 0.75*d->p[5] -d->p[6] -d->p[9] + 1.0);
    d->iguess[4]    = d->p[1]/(-d->p[2] -d->p[3] -d->p[4] - 0.5*d->p[5] -d->p[6] -d->p[9] + 1.0) -d->iguess[0];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for liq
*/
void p2x_igd_liq(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[9]  = d->p[10];
    d->iguess[10]  = d->p[11];
    d->iguess[11]  = d->p[12];
    d->iguess[12]  = d->p[13];
    d->iguess[8]   = 1.0/6.0*(6.0*d->p[13] + 6.0*d->p[9])/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[7]   =d->p[8]/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[6]   =d->p[7]/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[5]   =d->p[6]/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[4]   = 1.0/6.0*(6.0*d->p[11] + 6.0*d->p[5])/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[3]   =d->p[4]/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[2]   = 1.0/6.0*(3.0*d->p[12] + 6.0*d->p[3])/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[0]   = 1.0/6.0*(6.0*d->p[10] + 6.0*d->p[2])/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    d->iguess[1]   = 1.0/6.0*(6.0*d->p[1] + 6.0*d->p[10])/(d->p[10] + 2.0/3.0*d->p[11] - 1.0/6.0*d->p[12] + 1.0/3.0*d->p[13] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for opx
*/
void p2x_igd_opx(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]    = d->p[3];
    d->iguess[6]   = d->p[5];
    d->iguess[5]    = 0.5*d->p[6];
    d->iguess[4]    = d->p[7];
    d->iguess[7]    = d->p[8];
    d->iguess[1]    = d->p[4] + d->p[5] + d->p[6] + d->p[7];
    d->iguess[0]    = 0.5*(2.0*d->p[1] + d->p[2])/(-0.5*d->p[3] - 0.5*d->p[4] - 0.5*d->p[5] - 0.25*d->p[6] - 0.5*d->p[7] -d->p[8] + 1.0);
    d->iguess[3]    = d->p[1]/(-d->p[4] -d->p[5] - 0.5*d->p[6] -d->p[7] -d->p[8] + 1.0) -d->iguess[0];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}


/**
    Endmember to xeos for ol
*/
void p2x_igd_ol(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]    = d->p[0];
    d->iguess[2]    = 0.5*(d->p[0]*d->p[1] + d->p[3])/(1.0 - 0.5*d->p[0]);
    d->iguess[0]    = 0.5*(2.0*d->p[1] + d->p[3])/(1.0 - 0.5*d->p[0]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for spl
*/
void p2x_igd_spl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]    = d->p[7];
    d->iguess[2]    = d->p[6];
    d->iguess[0]    = (d->p[2] + d->p[3] + d->p[4] + d->p[5] + 2.0*d->p[7])/(d->p[7] + 1.0);
    d->iguess[1]    = (d->p[4] + d->p[5])/(-d->p[6] -d->p[7] + 1.0);
    d->iguess[6]   = -d->p[4] + 0.5*d->p[5];
    d->iguess[5]   = d->p[2] - 0.5*d->p[3] + d->p[4] - 0.5*d->p[5] + 0.5*d->p[7];
    d->iguess[4]   = -1.5*d->p[1] -d->p[2] -d->p[3] -d->p[4] -d->p[5] -d->p[7] + 1.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for fsp
*/
void p2x_igd_fsp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]    = d->p[3];
    d->iguess[1]    = d->p[2];
    d->iguess[0]   = d->p[1] + 0.5*d->p[3];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for g
*/
void p2x_igd_g(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]   = d->p[4];
    d->iguess[4]    = 0.25*d->p[5];
    d->iguess[2]    = d->p[3];
    d->iguess[1]    = d->p[2] + d->p[3];
    d->iguess[0]    = d->p[1]/(-d->p[2] -d->p[3] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

    
/**
    Endmember fraction of liq
*/

static inline void mu_Gex_sym_n2(SS_ref *d, double *mu_Gex)
{
    int n = d->n_em, jmax = d->n_xeos, it = 0;
    double *p = d->p, *Wv = d->W, Q = 0.0, Wp[n];
    for (int i = 0; i < n; i++) Wp[i] = 0.0;
    for (int j = 0; j < jmax; j++) {
        for (int k = j + 1; k < n; k++) {
            double w = Wv[it++];
            Wp[j] += w * p[k];
            Wp[k] += w * p[j];
            Q += w * p[j] * p[k];
        }
    }
    for (int i = 0; i < n; i++) mu_Gex[i] = Wp[i] - Q;
}

static inline void mu_Gex_asym_n2(SS_ref *d, double *mu_Gex)
{
    int n = d->n_em, jmax = d->n_xeos, it = 0;
    double *phi = d->mat_phi, *v = d->v, *Wv = d->W, Q = 0.0, Bf[n];
    for (int i = 0; i < n; i++) Bf[i] = 0.0;
    for (int j = 0; j < jmax; j++) {
        for (int k = j + 1; k < n; k++) {
            double b = Wv[it++] * 2.0 / (v[j] + v[k]);
            Bf[j] += b * phi[k];
            Bf[k] += b * phi[j];
            Q += b * phi[j] * phi[k];
        }
    }
    for (int i = 0; i < n; i++) mu_Gex[i] = v[i] * (Bf[i] - Q);
}

void px_igd_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] + 2.0/3.0*x[10]*(-x[0] -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8]) + 1.0/6.0*x[11]*(x[0] + x[1] + x[2] + x[3] + x[4] + x[5] + x[6] + x[7] + x[8] - 3.0) + 1.0/3.0*x[12]*(-x[0] -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8]) -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8] + x[9]*(-x[0] -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8] + 1.0) + 1.0;
        p[1]           = 2.0/3.0*x[10]*x[1] - 1.0/6.0*x[11]*x[1] + 1.0/3.0*x[12]*x[1] + x[1]*x[9] + x[1] -x[9];
        p[2]           = 2.0/3.0*x[0]*x[10] - 1.0/6.0*x[0]*x[11] + 1.0/3.0*x[0]*x[12] + x[0]*x[9] + x[0] -x[9];
        p[3]           = 2.0/3.0*x[10]*x[2] - 1.0/6.0*x[11]*x[2] - 0.5*x[11] + 1.0/3.0*x[12]*x[2] + x[2]*x[9] + x[2];
        p[4]           = 2.0/3.0*x[10]*x[3] - 1.0/6.0*x[11]*x[3] + 1.0/3.0*x[12]*x[3] + x[3]*x[9] + x[3];
        p[5]           = 2.0/3.0*x[10]*x[4] -x[10] - 1.0/6.0*x[11]*x[4] + 1.0/3.0*x[12]*x[4] + x[4]*x[9] + x[4];
        p[6]           = 2.0/3.0*x[10]*x[5] - 1.0/6.0*x[11]*x[5] + 1.0/3.0*x[12]*x[5] + x[5]*x[9] + x[5];
        p[7]           = 2.0/3.0*x[10]*x[6] - 1.0/6.0*x[11]*x[6] + 1.0/3.0*x[12]*x[6] + x[6]*x[9] + x[6];
        p[8]           = 2.0/3.0*x[10]*x[7] - 1.0/6.0*x[11]*x[7] + 1.0/3.0*x[12]*x[7] + x[7]*x[9] + x[7];
        p[9]           = 2.0/3.0*x[10]*x[8] - 1.0/6.0*x[11]*x[8] + 1.0/3.0*x[12]*x[8] -x[12] + x[8]*x[9] + x[8];
        p[10]           = x[9];
        p[11]           = x[10];
        p[12]           = x[11];
        p[13]           = x[12];
}

    
/**
    Endmember fraction of fsp
*/
void px_igd_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] -x[1] - 0.5*x[2] + 1.0;
        p[1]           = x[0] - 0.5*x[2];
        p[2]           = x[1];
        p[3]           = x[2];
}

    
/**
    Endmember fraction of spl
*/
void px_igd_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] -x[2] + 1.0/3.0*x[3] + 2.0/3.0*x[4] + 1.0/3.0;
        p[1]           = -2.0/3.0*x[0]*x[3] - 2.0/3.0*x[0] + 2.0/3.0*x[3] - 2.0/3.0*x[4] + 2.0/3.0;
        p[2]           = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] + 1.0/3.0*x[1]*x[2] + 1.0/3.0*x[1]*x[3] - 1.0/3.0*x[1] -x[3] + 2.0/3.0*x[5] + 2.0/3.0*x[6];
        p[3]           = 2.0/3.0*x[0]*x[3] + 2.0/3.0*x[0] + 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] -x[3] - 2.0/3.0*x[5] - 2.0/3.0*x[6];
        p[4]           = -1.0/3.0*x[1]*x[2] - 1.0/3.0*x[1]*x[3] + 1.0/3.0*x[1] - 2.0/3.0*x[6];
        p[5]           = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] + 2.0/3.0*x[6];
        p[6]           = x[2];
        p[7]           = x[3];
}

    
/**
    Endmember fraction of g
*/
void px_igd_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] -x[0] -x[1] -x[3] - 4.0*x[4] + 1.0;
        p[1]           = -x[0]*x[1] + x[0];
        p[2]           = x[1] -x[2];
        p[3]           = x[2];
        p[4]           = x[3];
        p[5]           = 4.0*x[4];
}

    
/**
    Endmember fraction of ol
*/
void px_igd_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = x[0] -x[2];
        p[2]           = x[0]*x[1] -x[0] -x[1] -x[2] + 1.0;
        p[3]           = -x[0]*x[1] + 2.0*x[2];
}

    
/**
    Endmember fraction of opx
*/
void px_igd_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[2] + x[0]*x[7] -x[0] -x[1]*x[3] -x[1] -x[2] + x[3]*x[5] -x[3]*x[7] + x[3] -x[7] + 1.0;
        p[1]           = -x[0]*x[1] + x[0]*x[5] -x[0]*x[7] + x[0] -x[1]*x[3] + x[3]*x[5] -x[3]*x[7] + x[3];
        p[2]           = x[0]*x[1] -x[0]*x[2] -x[0]*x[5] + 2.0*x[1]*x[3] - 2.0*x[3]*x[5] + 2.0*x[3]*x[7] - 2.0*x[3];
        p[3]           = x[2];
        p[4]           = x[1] -x[4] - 2.0*x[5] -x[6];
        p[5]           = x[6];
        p[6]           = 2.0*x[5];
        p[7]           = x[4];
        p[8]           = x[7];
}

    
/**
    Endmember fraction of cpx
*/
void px_igd_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] -x[2] -x[3] -x[8] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[3] + x[0]*x[7] -x[0]*x[8] + x[0] -x[1]*x[4] -x[3]*x[4] + x[4]*x[7] -x[4]*x[8] + x[4];
        p[2]           = x[1] -x[5] -x[6] - 2.0*x[7];
        p[3]           = x[6];
        p[4]           = x[5];
        p[5]           = 2.0*x[7];
        p[6]           = x[3];
        p[7]           = -x[0]*x[2] -x[1]*x[4] + x[2] -x[3]*x[4] + x[4]*x[7] -x[4]*x[8] + x[4];
        p[8]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] -x[0]*x[7] + x[0]*x[8] -x[0] + 2.0*x[1]*x[4] + 2.0*x[3]*x[4] - 2.0*x[4]*x[7] + 2.0*x[4]*x[8] - 2.0*x[4];
        p[9]           = x[8];
}

    
/**
    Endmember fraction of ilm
*/
void px_igd_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[2];
        p[1]           = -x[0]*x[1] + x[0] -x[2];
        p[2]           = 1.0 -x[0];
        p[3]           = -x[2] + x[3];
        p[4]           = x[0]*x[1] + x[2] -x[3];
}



/**
    Update dpdx matrix of liq
*/
void dpdx_igd_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][1] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][2] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][3] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][4] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][5] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][6] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][7] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][8] = -2.0/3.0*x[10] + 1.0/6.0*x[11] - 1.0/3.0*x[12] -x[9] - 1.0;      dp_dx[0][9] = -x[0] -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8] + 1.0;      dp_dx[0][10] = -2.0/3.0*x[0] - 2.0/3.0*x[1] - 2.0/3.0*x[2] - 2.0/3.0*x[3] - 2.0/3.0*x[4] - 2.0/3.0*x[5] - 2.0/3.0*x[6] - 2.0/3.0*x[7] - 2.0/3.0*x[8];      dp_dx[0][11] = 1.0/6.0*x[0] + 1.0/6.0*x[1] + 1.0/6.0*x[2] + 1.0/6.0*x[3] + 1.0/6.0*x[4] + 1.0/6.0*x[5] + 1.0/6.0*x[6] + 1.0/6.0*x[7] + 1.0/6.0*x[8] - 0.5;      dp_dx[0][12] = -1.0/3.0*x[0] - 1.0/3.0*x[1] - 1.0/3.0*x[2] - 1.0/3.0*x[3] - 1.0/3.0*x[4] - 1.0/3.0*x[5] - 1.0/3.0*x[6] - 1.0/3.0*x[7] - 1.0/3.0*x[8];      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = x[1] - 1.0;      dp_dx[1][10] = 2.0/3.0*x[1];      dp_dx[1][11] = -1.0/6.0*x[1];      dp_dx[1][12] = 1.0/3.0*x[1];      
    dp_dx[2][0] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = x[0] - 1.0;      dp_dx[2][10] = 2.0/3.0*x[0];      dp_dx[2][11] = -1.0/6.0*x[0];      dp_dx[2][12] = 1.0/3.0*x[0];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = x[2];      dp_dx[3][10] = 2.0/3.0*x[2];      dp_dx[3][11] = -1.0/6.0*x[2] - 0.5;      dp_dx[3][12] = 1.0/3.0*x[2];      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      dp_dx[4][9] = x[3];      dp_dx[4][10] = 2.0/3.0*x[3];      dp_dx[4][11] = -1.0/6.0*x[3];      dp_dx[4][12] = 1.0/3.0*x[3];      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 0.0;      dp_dx[5][8] = 0.0;      dp_dx[5][9] = x[4];      dp_dx[5][10] = 2.0/3.0*x[4] - 1.0;      dp_dx[5][11] = -1.0/6.0*x[4];      dp_dx[5][12] = 1.0/3.0*x[4];      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      dp_dx[6][9] = x[5];      dp_dx[6][10] = 2.0/3.0*x[5];      dp_dx[6][11] = -1.0/6.0*x[5];      dp_dx[6][12] = 1.0/3.0*x[5];      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[7][7] = 0.0;      dp_dx[7][8] = 0.0;      dp_dx[7][9] = x[6];      dp_dx[7][10] = 2.0/3.0*x[6];      dp_dx[7][11] = -1.0/6.0*x[6];      dp_dx[7][12] = 1.0/3.0*x[6];      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = x[7];      dp_dx[8][10] = 2.0/3.0*x[7];      dp_dx[8][11] = -1.0/6.0*x[7];      dp_dx[8][12] = 1.0/3.0*x[7];      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0;      dp_dx[9][9] = x[8];      dp_dx[9][10] = 2.0/3.0*x[8];      dp_dx[9][11] = -1.0/6.0*x[8];      dp_dx[9][12] = 1.0/3.0*x[8] - 1.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 0.0;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 1.00000000000000;      dp_dx[10][10] = 0.0;      dp_dx[10][11] = 0.0;      dp_dx[10][12] = 0.0;      
    dp_dx[11][0] = 0.0;      dp_dx[11][1] = 0.0;      dp_dx[11][2] = 0.0;      dp_dx[11][3] = 0.0;      dp_dx[11][4] = 0.0;      dp_dx[11][5] = 0.0;      dp_dx[11][6] = 0.0;      dp_dx[11][7] = 0.0;      dp_dx[11][8] = 0.0;      dp_dx[11][9] = 0.0;      dp_dx[11][10] = 1.00000000000000;      dp_dx[11][11] = 0.0;      dp_dx[11][12] = 0.0;      
    dp_dx[12][0] = 0.0;      dp_dx[12][1] = 0.0;      dp_dx[12][2] = 0.0;      dp_dx[12][3] = 0.0;      dp_dx[12][4] = 0.0;      dp_dx[12][5] = 0.0;      dp_dx[12][6] = 0.0;      dp_dx[12][7] = 0.0;      dp_dx[12][8] = 0.0;      dp_dx[12][9] = 0.0;      dp_dx[12][10] = 0.0;      dp_dx[12][11] = 1.00000000000000;      dp_dx[12][12] = 0.0;      
    dp_dx[13][0] = 0.0;      dp_dx[13][1] = 0.0;      dp_dx[13][2] = 0.0;      dp_dx[13][3] = 0.0;      dp_dx[13][4] = 0.0;      dp_dx[13][5] = 0.0;      dp_dx[13][6] = 0.0;      dp_dx[13][7] = 0.0;      dp_dx[13][8] = 0.0;      dp_dx[13][9] = 0.0;      dp_dx[13][10] = 0.0;      dp_dx[13][11] = 0.0;      dp_dx[13][12] = 1.00000000000000;      
}

/**
    Update dpdx matrix of fsp
*/
void dpdx_igd_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00000000000000;      dp_dx[0][1] = -1.00000000000000;      dp_dx[0][2] = -0.500000000000000;      
    dp_dx[1][0] = 1.00000000000000;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = -0.500000000000000;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00000000000000;      dp_dx[2][2] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00000000000000;      
}


/**
    Update dpdx matrix of spl
*/
void dpdx_igd_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0/3.0*x[3] - 1.0/3.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = -1.00000000000000;      dp_dx[0][3] = 1.0/3.0 - 1.0/3.0*x[0];      dp_dx[0][4] = 2.0/3.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = -2.0/3.0*x[3] - 2.0/3.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 2.0/3.0 - 2.0/3.0*x[0];      dp_dx[1][4] = -2.0/3.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = 1.0/3.0*x[3] + 1.0/3.0;      dp_dx[2][1] = 1.0/3.0*x[2] + 1.0/3.0*x[3] - 1.0/3.0;      dp_dx[2][2] = 1.0/3.0*x[1];      dp_dx[2][3] = 1.0/3.0*x[0] + 1.0/3.0*x[1] - 1.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 2.0/3.0;      dp_dx[2][6] = 2.0/3.0;      
    dp_dx[3][0] = 2.0/3.0*x[3] + 2.0/3.0;      dp_dx[3][1] = 2.0/3.0*x[2] + 2.0/3.0*x[3] - 2.0/3.0;      dp_dx[3][2] = 2.0/3.0*x[1];      dp_dx[3][3] = 2.0/3.0*x[0] + 2.0/3.0*x[1] - 1.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = -2.0/3.0;      dp_dx[3][6] = -2.0/3.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = -1.0/3.0*x[2] - 1.0/3.0*x[3] + 1.0/3.0;      dp_dx[4][2] = -1.0/3.0*x[1];      dp_dx[4][3] = -1.0/3.0*x[1];      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = -2.0/3.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = -2.0/3.0*x[2] - 2.0/3.0*x[3] + 2.0/3.0;      dp_dx[5][2] = -2.0/3.0*x[1];      dp_dx[5][3] = -2.0/3.0*x[1];      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 2.0/3.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.00000000000000;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 1.00000000000000;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      
}


/**
    Update dpdx matrix of g
*/
void dpdx_igd_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = -1.00000000000000;      dp_dx[0][4] = -4.00000000000000;      
    dp_dx[1][0] = 1.0 -x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00000000000000;      dp_dx[2][2] = -1.00000000000000;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00000000000000;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.00000000000000;      dp_dx[4][4] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 4.00000000000000;      
}


/**
    Update dpdx matrix of ol
*/
void dpdx_igd_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00000000000000;      dp_dx[0][2] = 0.0;      
    dp_dx[1][0] = 1.00000000000000;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = -1.00000000000000;      
    dp_dx[2][0] = x[1] - 1.0;      dp_dx[2][1] = x[0] - 1.0;      dp_dx[2][2] = -1.00000000000000;      
    dp_dx[3][0] = -x[1];      dp_dx[3][1] = -x[0];      dp_dx[3][2] = 2.00000000000000;      
}


/**
    Update dpdx matrix of opx
*/
void dpdx_igd_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + x[7] - 1.0;      dp_dx[0][1] = -x[3] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = -x[1] + x[5] -x[7] + 1.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = x[3];      dp_dx[0][6] = 0.0;      dp_dx[0][7] = x[0] -x[3] - 1.0;      
    dp_dx[1][0] = -x[1] + x[5] -x[7] + 1.0;      dp_dx[1][1] = -x[0] -x[3];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[1] + x[5] -x[7] + 1.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = x[0] + x[3];      dp_dx[1][6] = 0.0;      dp_dx[1][7] = -x[0] -x[3];      
    dp_dx[2][0] = x[1] -x[2] -x[5];      dp_dx[2][1] = x[0] + 2.0*x[3];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = 2.0*x[1] - 2.0*x[5] + 2.0*x[7] - 2.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -x[0] - 2.0*x[3];      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 2.0*x[3];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00000000000000;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 1.00000000000000;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = -1.00000000000000;      dp_dx[4][5] = -2.00000000000000;      dp_dx[4][6] = -1.00000000000000;      dp_dx[4][7] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 1.00000000000000;      dp_dx[5][7] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 2.00000000000000;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 1.00000000000000;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      dp_dx[7][7] = 0.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 1.00000000000000;      
}


/**
    Update dpdx matrix of cpx
*/
void dpdx_igd_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.00000000000000;      dp_dx[0][2] = -1.00000000000000;      dp_dx[0][3] = -1.00000000000000;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      dp_dx[0][7] = 0.0;      dp_dx[0][8] = -1.00000000000000;      
    dp_dx[1][0] = -x[1] -x[3] + x[7] -x[8] + 1.0;      dp_dx[1][1] = -x[0] -x[4];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[0] -x[4];      dp_dx[1][4] = -x[1] -x[3] + x[7] -x[8] + 1.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = x[0] + x[4];      dp_dx[1][8] = -x[0] -x[4];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00000000000000;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -1.00000000000000;      dp_dx[2][6] = -1.00000000000000;      dp_dx[2][7] = -2.00000000000000;      dp_dx[2][8] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 1.00000000000000;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 1.00000000000000;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 2.00000000000000;      dp_dx[5][8] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 1.00000000000000;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      
    dp_dx[7][0] = -x[2];      dp_dx[7][1] = -x[4];      dp_dx[7][2] = 1.0 -x[0];      dp_dx[7][3] = -x[4];      dp_dx[7][4] = -x[1] -x[3] + x[7] -x[8] + 1.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      dp_dx[7][7] = x[4];      dp_dx[7][8] = -x[4];      
    dp_dx[8][0] = x[1] + x[2] + x[3] -x[7] + x[8] - 1.0;      dp_dx[8][1] = x[0] + 2.0*x[4];      dp_dx[8][2] = x[0];      dp_dx[8][3] = x[0] + 2.0*x[4];      dp_dx[8][4] = 2.0*x[1] + 2.0*x[3] - 2.0*x[7] + 2.0*x[8] - 2.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = -x[0] - 2.0*x[4];      dp_dx[8][8] = x[0] + 2.0*x[4];      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 1.00000000000000;      
}


/**
    Update dpdx matrix of ilm
*/
void dpdx_igd_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 1.00000000000000;      dp_dx[0][3] = 0.0;      
    dp_dx[1][0] = 1.0 -x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -1.00000000000000;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = -1.00000000000000;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = -1.00000000000000;      dp_dx[3][3] = 1.00000000000000;      
    dp_dx[4][0] = x[1];      dp_dx[4][1] = x[0];      dp_dx[4][2] = 1.00000000000000;      dp_dx[4][3] = -1.00000000000000;      
}


    
/**
    Objective function of liq
*/
double obj_igd_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_liq(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] + 2.0/3.0*x[10]*(-x[0] -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8]) + 1.0/6.0*x[11]*(x[0] + x[1] + x[2] + x[3] + x[4] + x[5] + x[6] + x[7] + x[8] - 3.0) + 1.0/3.0*x[12]*(-x[0] -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8]) - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] +x[9]*(-x[0] -x[1] -x[2] -x[3] -x[4] -x[5] -x[6] -x[7] -x[8] + 1.0) + 1.0;
    sf[1]          = 2.0/3.0*x[10]*x[1] - 1.0/6.0*x[11]*x[1] + 1.0/3.0*x[12]*x[1] +x[1]*x[9] +x[1] - x[9];
    sf[2]          = 2.0/3.0*x[0]*x[10] - 1.0/6.0*x[0]*x[11] + 1.0/3.0*x[0]*x[12] +x[0]*x[9] +x[0] - x[9];
    sf[3]          = 2.0/3.0*x[10]*x[4] - x[10] - 1.0/6.0*x[11]*x[4] + 1.0/3.0*x[12]*x[4] +x[4]*x[9] +x[4];
    sf[4]          = 2.0/3.0*x[10]*x[5] - 1.0/6.0*x[11]*x[5] + 1.0/3.0*x[12]*x[5] +x[5]*x[9] +x[5];
    sf[5]          = 2.0/3.0*x[10]*x[6] - 1.0/6.0*x[11]*x[6] + 1.0/3.0*x[12]*x[6] +x[6]*x[9] +x[6];
    sf[6]          = 2.0/3.0*x[10]*x[7] - 1.0/6.0*x[11]*x[7] + 1.0/3.0*x[12]*x[7] +x[7]*x[9] +x[7];
    sf[7]          = 2.0/3.0*x[10]*x[8] - 1.0/6.0*x[11]*x[8] + 1.0/3.0*x[12]*x[8] - x[12] +x[8]*x[9] +x[8];
    sf[8]          =x[10];
    sf[9]          =x[9];
    sf[10]          =x[11];
    sf[11]          =x[12];
    sf[12]          = 2.0/3.0*x[10]*(x[2] + x[3]) - 1.0/6.0*x[11]*(x[2] + x[3]) - 0.5*x[11] + 1.0/3.0*x[12]*(x[2] + x[3]) +x[2] +x[3] +x[9]*(x[2] + x[3]);
    sf[13]          = -2.0*x[11] + 4.0*x[2]*(2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0);
    sf[14]          = 4.0*x[3]*(2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0);
    sf[15]          =x[0]*(2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0) - x[9];
    sf[16]          =x[1]*(2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0) - x[9];
    sf[17]          = -2.0*x[11] - 2.0*x[9] +(x[0] + x[1] + 4.0*x[2] + 4.0*x[3])*(2.0/3.0*x[10] - 1.0/6.0*x[11] + 1.0/3.0*x[12] + x[9] + 1.0);
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[16]*1.0/sf[17]*sf[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[15]*1.0/sf[17]*sf[2] + d_em[2])) + mu_Gex[2];
    double complex cp_13_4p0 = cpow(sf[13], 4.0);
    double complex cp_17_m4p0 = cpow(sf[17], -4.0);
    double complex cp_14_4p0 = cpow(sf[14], 4.0);
    mu[3]          = gb[3] + R*T*rlog((sf[12]*cp_13_4p0*cp_17_m4p0)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[12]*cp_14_4p0*cp_17_m4p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[3] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[4] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[5] + d_em[7])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[6] + d_em[8])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((sf[7] + d_em[9])) + mu_Gex[9];
    mu[10]          = gb[10] + R*T*rlog((sf[9] + d_em[10])) + mu_Gex[10];
    mu[11]          = gb[11] + R*T*rlog((sf[8] + d_em[11])) + mu_Gex[11];
    mu[12]          = gb[12] + R*T*rlog((sf[10])) + mu_Gex[12];
    mu[13]          = gb[13] + R*T*rlog((sf[11] + d_em[13])) + mu_Gex[13];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_liq(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of fsp
*/
double obj_igd_fsp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_fsp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] - x[1] - 0.5*x[2] + 1.0;
    sf[1]          =x[0] - 0.5*x[2];
    sf[2]          =x[1];
    sf[3]          =x[2];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0] + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1] + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[2] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[3] + d_em[3])) + mu_Gex[3];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_fsp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of spl
*/
double obj_igd_spl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_spl(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] + 1.0/3.0*x[3] + 2.0/3.0*x[4] + 1.0/3.0;
    sf[1]          = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] + 2.0/3.0*x[5];
    sf[2]          = 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] - 1.0/3.0*x[3] - 2.0/3.0*x[4] - 2.0/3.0*x[5] - 2.0/3.0*x[6] + 2.0/3.0;
    sf[3]          = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] + 2.0/3.0*x[6];
    sf[4]          = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] + 1.0/3.0*x[3] - 1.0/3.0*x[4] + 1.0/3.0;
    sf[5]          = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] - 1.0/3.0*x[5];
    sf[6]          = 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] - x[2] - 0.833333333333333*x[3] + 1.0/3.0*x[4] + 1.0/3.0*x[5] + 1.0/3.0*x[6] + 2.0/3.0;
    sf[7]          = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] - 1.0/3.0*x[6];
    sf[8]          =x[2];
    sf[9]          = 0.5*x[3];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[6])) + mu_Gex[0];
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_7 = csqrt(sf[7]);
    double complex cs_9 = csqrt(sf[9]);
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[2]*cs_4*cs_6)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[6])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((2.0*sf[2]*cs_5*cs_6)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[1]*sf[7] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.0*sf[3]*cs_5*cs_7 + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*sf[8] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((2.0*sf[1]*cs_5*cs_9 + d_em[7])) + mu_Gex[7];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_spl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of g
*/
double obj_igd_g(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_g(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[0]*x[1] +x[0];
    sf[2]          =x[1];
    sf[3]          = -x[2] - x[3] - 2.0*x[4] + 1.0;
    sf[4]          =x[3];
    sf[5]          =x[2];
    sf[6]          =x[4];
    sf[7]          =x[4];
    
    
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_7 = csqrt(sf[7]);
    mu[0]          = gb[0] + R*T*rlog((cp_0_3p0*cp_3_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_3p0*cp_3_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_2_3p0*cp_3_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_2_3p0*cp_5_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cp_0_3p0*cp_4_2p0 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((8.0*cp_0_3p0*sf[3]*cs_6*cs_7 + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ol
*/
double obj_igd_ol(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_ol(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] +x[2] + 1.0;
    sf[1]          =x[0] - x[2];
    sf[2]          =x[0]*x[1] - x[0] - x[1] - x[2] + 1.0;
    sf[3]          = -x[0]*x[1] +x[0] +x[2];
    sf[4]          =x[1];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4] + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[3])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*sf[3])) + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_ol(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of opx
*/
double obj_igd_opx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_opx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] - x[0]*x[5] + x[0]*x[7] - x[0] + x[1]*x[3] - x[1] - x[3]*x[5] + x[3]*x[7] - x[3] + x[5] - x[7] + 1.0;
    sf[1]          = -x[0]*x[1] + x[0]*x[5] - x[0]*x[7] + x[0] - x[1]*x[3] + x[3]*x[5] - x[3]*x[7] + x[3];
    sf[2]          = x[1] - x[4] - 2.0*x[5] - x[6] + x[7];
    sf[3]          = x[4];
    sf[4]          = x[6];
    sf[5]          = x[5];
    sf[6]          = x[0]*x[2] + x[0]*x[7] - x[0] - x[1]*x[3] - x[2] + x[3]*x[5] - x[3]*x[7] + x[3] - x[7] + 1.0;
    sf[7]          = -x[0]*x[2] - x[0]*x[7] + x[0] + x[1]*x[3] - x[3]*x[5] + x[3]*x[7] - x[3];
    sf[8]          = x[2];
    sf[9]          = x[7];
    sf[10]          = 1.0 - 0.5*x[1];
    sf[11]          = 0.5*x[1];
    
    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cs_10 = csqrt(sf[10]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cs_10*sf[6])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_10*sf[1]*sf[7])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*cs_10*sf[7])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cs_10*sf[8] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[2]*sf[6])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[4]*sf[6] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((2.8284*cs_0*cp_10_0p25*cp_11_0p25*cs_5*sf[6] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[3]*sf[6] + d_em[7])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((cs_10*sf[2]*sf[9] + d_em[8])) + mu_Gex[8];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of cpx
*/
double obj_igd_cpx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_cpx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] +x[0]*x[3] - x[0]*x[7] +x[0]*x[8] - x[0] +x[1]*x[4] - x[1] +x[3]*x[4] - x[3] - x[4]*x[7] +x[4]*x[8] - x[4] +x[7] - x[8] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[3] +x[0]*x[7] - x[0]*x[8] +x[0] - x[1]*x[4] - x[3]*x[4] +x[4]*x[7] - x[4]*x[8] +x[4];
    sf[2]          =x[1] +x[3] - x[5] - x[6] - 2.0*x[7] +x[8];
    sf[3]          =x[5];
    sf[4]          =x[6];
    sf[5]          =x[7];
    sf[6]          = -x[0]*x[2] - x[1]*x[4] +x[2] - x[3]*x[4] +x[4]*x[7] - x[4]*x[8] +x[4];
    sf[7]          =x[0]*x[2] +x[1]*x[4] +x[3]*x[4] - x[4]*x[7] +x[4]*x[8] - x[4];
    sf[8]          = -x[2] - x[3] - x[8] + 1.0;
    sf[9]          =x[3];
    sf[10]          =x[8];
    sf[11]          = 1.0 - 0.5*x[1];
    sf[12]          = 0.5*x[1];
    
    
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cp_12_0p25 = cpow(sf[12], 0.25);
    double complex cs_11 = csqrt(sf[11]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cs_11*sf[8])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_11*sf[1]*sf[7])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[2]*sf[8])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[4]*sf[8] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[3]*sf[8] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.8284*cs_0*cp_11_0p25*cp_12_0p25*cs_5*sf[8] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((cs_11*sf[2]*sf[9] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cs_11*sf[6])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cs_11*sf[7])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((sf[10]*cs_11*sf[2] + d_em[9])) + mu_Gex[9];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;
    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_cpx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ilm
*/
double obj_igd_ilm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igd_ilm(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = -0.5*x[0]*x[1] + 0.5*x[0] + 0.5*x[2];
    sf[1]          = 0.5*x[0] - 0.5*x[3];
    sf[2]          = 1.0 - x[0];
    sf[3]          = 0.5*x[0]*x[1] - 0.5*x[2] + 0.5*x[3];
    sf[4]          = -0.5*x[0]*x[1] + 0.5*x[0] - 0.5*x[2];
    sf[5]          = 0.5*x[0] + 0.5*x[3];
    sf[6]          = 1.0 - x[0];
    sf[7]          = 0.5*x[0]*x[1] + 0.5*x[2] - 0.5*x[3];
    
    
    double complex cp_0_0p25 = cpow(sf[0], 0.25);
    double complex cp_1_0p25 = cpow(sf[1], 0.25);
    double complex cp_4_0p25 = cpow(sf[4], 0.25);
    double complex cp_5_0p25 = cpow(sf[5], 0.25);
    double complex cp_3_0p25 = cpow(sf[3], 0.25);
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_2 = csqrt(sf[2]);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_3 = csqrt(sf[3]);
    mu[0]          = gb[0] + R*T*rlog((cs_0*cs_5 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*cp_0_0p25*cp_1_0p25*cp_4_0p25*cp_5_0p25 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cs_2*cs_6 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cs_3*cs_5 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((2.0*cp_1_0p25*cp_3_0p25*cp_5_0p25*cp_7_0p25 + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igd_ilm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}


/**************************************************************************************/
/**************************************************************************************/
/**********************METABASITE DATABASE (Gree et al., 2016)*************************/
/**************************************************************************************/
/**************************************************************************************/

/**
    Endmember to xeos for L
*/
void p2x_mb_liq(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[7]  = d->p[8];
    d->iguess[2]   = d->p[1]/(d->p[1] + d->p[2]);
    d->iguess[3]   = (d->p[3] + d->iguess[7])/(d->iguess[7] + 1.0);
    d->iguess[4]  = (d->p[4] + d->iguess[7])/(d->iguess[7] + 1.0);
    d->iguess[0]    = d->p[0]/(d->iguess[7] + 1.0);
    d->iguess[6]   = d->p[5]/(d->p[5] + d->p[6]);
    d->iguess[1]  = (d->p[1] + d->p[2])/(d->iguess[7] + 1.0);
    d->iguess[5]  = (d->p[5] + d->p[6])/(d->iguess[7] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for amp
*/
// void p2x_mb_amp(void *SS_ref_db, double eps){
//     SS_ref *d  = (SS_ref *) SS_ref_db;
    
//     d->iguess[7]   = d->p[10];
//     d->iguess[6]   = d->p[8];
//     d->iguess[2]   = d->iguess[6] + d->p[3];
//     d->iguess[3]   = d->p[2] + d->p[9];
//     d->iguess[4]   = d->p[9]/(d->p[2] + d->p[9]);
//     d->iguess[5]   = d->iguess[3] + d->p[0] + d->p[1] + d->iguess[7];
//     d->iguess[1]   = -0.5*d->iguess[3] + d->iguess[5] -d->iguess[6] -d->p[0] -d->iguess[7] + d->iguess[2];
//     d->iguess[0]  = (5.0*d->iguess[5] + 5.0*d->p[4] - 2.0*d->p[5] + d->p[6] + 5.0*d->iguess[2] - 5.0)/(2.0*d->iguess[5] + 2.0*d->iguess[6] + 2.0*d->iguess[7] + 2.0*d->iguess[1] + 2.0*d->iguess[2] - 7.0);
//     d->iguess[8]  = -0.4*d->iguess[5]*d->iguess[0] + 2.0*d->iguess[5] - 0.4*d->iguess[6]*d->iguess[0] + 2.0*d->p[4] - 0.4*d->p[5] + 1.2*d->p[6] - 0.4*d->iguess[7]*d->iguess[0] - 0.4*d->iguess[0]*d->iguess[1] - 0.4*d->iguess[0]*d->iguess[2] + 2.4*d->iguess[0] + 2.0*d->iguess[2] - 2.0;
//     d->iguess[9]  = (-2.0*d->iguess[5]*d->iguess[0] + 5.0*d->iguess[5] + 5.0*d->p[4] + 3.0*d->p[6] - 2.0*d->iguess[0]*d->iguess[2] + 5.0*d->iguess[0] + 5.0*d->iguess[2] - 5.0)/(2.0*d->iguess[6] + 2.0*d->iguess[7] + 2.0*d->iguess[1] - 2.0);
    
//     for (int i = 0; i < d->n_xeos; i++){
//         if (d->iguess[i] < d->bounds[i][0]){
//             d->iguess[i] = d->bounds[i][0];
//         }
//         if (d->iguess[i] > d->bounds[i][1]){
//             d->iguess[i] = d->bounds[i][1];
//         }
//     }
// }


/**
    Endmember to xeos for amp
*/
void p2x_mb_amp(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	double *p  = d->p;

	double xNaA   = p[2];
	double xKA    = p[9];
	double xMgM13 = p[0] + p[1] + p[2] + p[3] + p[4] + p[6] + p[8] + p[9] + p[10];
	double xFeM13 = p[5] + p[7];
	double xMgM2  = p[0] + 0.5*p[2] + p[4] + p[7] + 0.5*p[9];
	double xFeM2  = p[5] + p[6];
	double xMgM4  = p[4];
	double xFeM4  = p[5] + p[6] + p[7];
	double num_x  = 3.0*xFeM13 + 2.0*xFeM2 + 2.0*xFeM4;
	double den_x  = num_x + 3.0*xMgM13 + 2.0*xMgM2 + 2.0*xMgM4;
	double x      = (den_x != 0.0) ? num_x/den_x : d->bounds[0][0];
	double den_a  = xKA + xNaA;
	double den_13 = xFeM13 + xMgM13;
	double den_2  = xFeM2 + xMgM2;

	d->iguess[0]  = x;
	d->iguess[1]  = p[1] + 0.5*p[2] + p[3] + 0.5*p[9];
	d->iguess[2]  = p[3] + p[8];
	d->iguess[3]  = den_a;
	d->iguess[4]  = (den_a != 0.0) ? xKA/den_a : d->bounds[4][0];
	d->iguess[5]  = p[0] + p[1] + p[2] + p[9] + p[10];
	d->iguess[6]  = p[8];
	d->iguess[7]  = p[10];
	d->iguess[8]  = (den_13 != 0.0) ? x - xFeM13/den_13 : 0.0;
	d->iguess[9]  = (den_2  != 0.0) ? x - xFeM2/den_2   : 0.0;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/**
    Endmember to xeos for oamp
*/
void p2x_mb_oamp(void *SS_ref_db, double eps) {
    SS_ref *d = (SS_ref *) SS_ref_db;

    double a = d->p[2];
    double c = d->p[4];
    double f = d->p[6];
    double z = d->p[3] + f;
    double y = d->p[1] + d->p[3] + 0.5*a;
    double S = z + c;
    double K = 1.0 - y - f;
    double denom_x = K - S + 2.5;

    d->iguess[3] = a;
    d->iguess[4] = c;
    d->iguess[5] = f;
    d->iguess[2] = z;
    d->iguess[1] = y;
    d->iguess[0] = (denom_x != 0.0) ?
                   (2.0*d->p[7] + 3.5*d->p[5] + 2.5*d->p[8]) / denom_x :
                   d->bounds[0][0];
    d->iguess[6] = d->iguess[0] - (d->p[5] + d->p[8]);
    d->iguess[7] = (K != 0.0) ?
                   d->iguess[0] - (d->p[5] + d->p[7]) / K :
                   d->bounds[7][0];

    for (int i = 0; i < d->n_xeos; i++) {
        if (d->iguess[i] < d->bounds[i][0]) {
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]) {
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for aug
*/
void p2x_mb_aug(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[6]  = d->p[5];
    d->iguess[1]    = d->p[6] + d->iguess[6];
    d->iguess[2]    = d->p[4];
    d->iguess[4]    = d->iguess[2] + d->p[3];
    d->iguess[3]    = d->p[0] + d->iguess[1];
    d->iguess[0]   = (2.0*d->iguess[4] + 2.0*d->p[1] + d->p[7] + 2.0*d->iguess[3] - 2.0)/(2.0*d->iguess[4] + d->iguess[1] + d->iguess[3] - 2.0);
    d->iguess[5]   = (4.0*d->iguess[4]*d->p[1] + 4.0*d->iguess[4]*d->p[2] + 2.0*d->iguess[4]*d->p[7] + 4.0*d->iguess[4]*d->iguess[1] + 4.0*d->iguess[4]*d->iguess[3] - 8.0*d->iguess[4] + 4.0*d->iguess[4]*d->iguess[4] + 4.0*d->p[1]*d->iguess[1] - 4.0*d->p[1] + 2.0*d->p[2]*d->iguess[1] + 2.0*d->p[2]*d->iguess[3] - 4.0*d->p[2] + 2.0*d->p[7]*d->iguess[1] - 2.0*d->p[7] + 4.0*d->iguess[1]*d->iguess[3] - 4.0*d->iguess[1] - 4.0*d->iguess[3] + 4.0)/(d->iguess[4]*d->iguess[1] + 3.0*d->iguess[4]*d->iguess[3] - 4.0*d->iguess[4] + 2.0*d->iguess[4]*d->iguess[4] + d->iguess[1]*d->iguess[3] -d->iguess[1] - 3.0*d->iguess[3] + d->iguess[3]*d->iguess[3] + 2.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for dio
*/
void p2x_mb_dio(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[4]  = 0.5*d->p[6];
    d->iguess[3]  = 0.5*d->p[4];
    d->iguess[1]    = d->iguess[3] + d->p[0] + d->p[3] + 2.0*d->iguess[4];
    d->iguess[5]   = (d->iguess[3]*d->p[2] + 0.5*d->iguess[3]*d->p[5] + 0.5*d->iguess[1]*d->p[5] - 0.5*d->p[5])/(d->iguess[3]*d->iguess[1] -d->iguess[3] - 2.0*d->iguess[1] + d->iguess[1]*d->iguess[1] + 1.0);
    d->iguess[0]   = (-d->iguess[3]*d->iguess[5] -d->iguess[1]*d->iguess[5] + 0.5*d->p[5] + d->iguess[5])/d->iguess[3];
    d->iguess[2]    = (-d->iguess[3] + d->iguess[1] -d->p[0] -d->iguess[4])/d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for opx
*/
void p2x_mb_opx(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]  = d->p[3];
    d->iguess[2]  = d->p[4];
    d->iguess[3]  = d->p[5];
    d->iguess[0]  = (d->iguess[3] + d->iguess[2] + d->p[0] -d->p[1] + d->iguess[1] - 1.0)/(d->iguess[3] + d->iguess[2] + d->iguess[1] - 2.0);
    d->iguess[4]  = (-d->iguess[3]*d->iguess[0] + d->iguess[2]*d->iguess[0] -d->p[2] + d->iguess[0]*d->iguess[1])/(d->iguess[3] - 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for g
*/
void p2x_mb_g(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = d->p[2];
    d->iguess[0]  = d->p[1]/(1.0 -d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ol
*/
void p2x_mb_ol(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for fsp
*/
void p2x_mb_fsp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]  = d->p[2];
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for abc
*/
void p2x_mb_abc(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for k4tr
*/
void p2x_mb_k4tr(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[0];
    d->iguess[1]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
/**
    Endmember to xeos for spl
*/
void p2x_mb_spl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]  = 1.0 -d->p[2];
    d->iguess[0]  = (d->p[0] + 2.0*d->p[2])/(d->p[2] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
/**
    Endmember to xeos for sp
*/
void p2x_mb_sp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]   = d->p[3];
    d->iguess[1]  = -d->p[2] -d->iguess[2] + 1.0;
    d->iguess[0]  = (d->p[1] - d->iguess[2] - 1.0)/(-d->iguess[2] - 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ilm
*/
void p2x_mb_ilm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]   = d->p[0];
    d->iguess[0]  = d->p[1] + d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ilmm
*/
void p2x_mb_ilmm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]   = d->p[0];
    d->iguess[0]  = 1.0 -d->p[2];
    d->iguess[1]   = d->p[3];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ep
*/
void p2x_mb_ep(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]  = 0.5*d->p[1];
    d->iguess[0]  = d->p[2] + d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for bi
*/
void p2x_mb_bi(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[5];
    d->iguess[3]  = d->p[4];
    d->iguess[1]  = d->p[3];
    d->iguess[0]  = (-3.0*d->p[1] -d->p[2])/(d->iguess[2] + d->iguess[3] + d->iguess[1] - 3.0);
    d->iguess[4]  = 3.0*(d->iguess[0] - d->p[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for mu
*/
void p2x_mb_mu(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[5];
    d->iguess[4]  = d->p[4];
    d->iguess[3]  = d->p[3];
    d->iguess[1]  = d->iguess[4] + d->iguess[2] + d->iguess[3] + d->p[0];
    d->iguess[0]  = (d->p[1] + d->iguess[1] - 1.0)/(d->iguess[1] - 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for chl
*/
void p2x_mb_chl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[6];
    d->iguess[3]  = 0.5*d->p[0] + 0.5*d->p[3];
    d->iguess[1]  = d->p[2] + d->iguess[3];
    d->iguess[5]  = (5.0*d->iguess[2]*d->p[0] + d->iguess[2]*d->p[1] - 3.0*d->iguess[2]*d->p[4] - 8.0*d->iguess[2]*d->iguess[3] + 2.0*d->iguess[2]*d->iguess[1] - 2.0*d->iguess[2] + d->iguess[2]*d->iguess[2] + 5.0*d->p[0]*d->iguess[3] + 5.0*d->p[0]*d->iguess[1] - 5.0*d->p[0] + d->p[1]*d->iguess[3] + d->p[1]*d->iguess[1] -d->p[1] - 4.0*d->p[4]*d->iguess[3] - 2.0*d->p[4]*d->iguess[1] - 2.0*d->p[4] - 8.0*d->iguess[3]*d->iguess[1] + 8.0*d->iguess[3] - 9.0*d->iguess[3]*d->iguess[3] - 2.0*d->iguess[1] + d->iguess[1]*d->iguess[1] + 1.0)/(d->iguess[2]*d->iguess[3] + 3.0*d->iguess[2]*d->iguess[1] - 7.0*d->iguess[2] + d->iguess[2]*d->iguess[2] + 2.0*d->iguess[3]*d->iguess[1] - 6.0*d->iguess[3] - 8.0*d->iguess[1] + 2.0*d->iguess[1]*d->iguess[1] + 6.0);
    d->iguess[0]  = (d->iguess[2]*d->iguess[5] -d->p[4] + d->iguess[5]*d->iguess[3] + d->iguess[5]*d->iguess[1] -d->iguess[5])/(d->iguess[2] + d->iguess[3] + d->iguess[1] - 1.0);
    d->iguess[4]  = (d->iguess[2]*d->iguess[5] - 0.8*d->iguess[2]*d->iguess[0] - 0.8*d->p[5] + d->iguess[5]*d->iguess[3] + d->iguess[5]*d->iguess[1] -d->iguess[5] - 1.6*d->iguess[0]*d->iguess[1] + 0.8*d->iguess[0])/(d->iguess[3] -d->iguess[1] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Update dpdx matrix of L
*/
void dpdx_mb_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[7] + 1.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 0.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      dp_dx[0][7] = x[0];      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = x[2]*(x[7] + 1.0);      dp_dx[1][2] = x[1]*(x[7] + 1.0);      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = x[1]*x[2];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = (1.0 -x[2])*(x[7] + 1.0);      dp_dx[2][2] = -x[1]*(x[7] + 1.0);      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = x[1]*(1.0 -x[2]);      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = x[7] + 1.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = x[3] - 1.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = x[7] + 1.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = x[4] - 1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = x[6]*(x[7] + 1.0);      dp_dx[5][6] = x[5]*(x[7] + 1.0);      dp_dx[5][7] = x[5]*x[6];      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = (1.0 -x[6])*(x[7] + 1.0);      dp_dx[6][6] = -x[5]*(x[7] + 1.0);      dp_dx[6][7] = x[5]*(1.0 -x[6]);      
    dp_dx[7][0] = -x[7] - 1.0;      dp_dx[7][1] = -x[7] - 1.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = -x[7] - 1.0;      dp_dx[7][4] = -x[7] - 1.0;      dp_dx[7][5] = -x[7] - 1.0;      dp_dx[7][6] = 0.0;      dp_dx[7][7] = -x[0] -x[1] -x[3] -x[4] -x[5] + 1.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 1.00;      
}


/**
    Update dpdx matrix of amp
*/
void dpdx_mb_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = 1.00;      dp_dx[0][3] = -0.500;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 1.00;      dp_dx[0][6] = -1.00;      dp_dx[0][7] = -1.00;      dp_dx[0][8] = 0.0;      dp_dx[0][9] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.00;      dp_dx[1][2] = -1.00;      dp_dx[1][3] = -0.500;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 1.00;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 1.0 -x[4];      dp_dx[2][4] = -x[3];      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = -1.00;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = 0.0;      
    dp_dx[4][0] = x[2] + x[5] - 1.0;      dp_dx[4][1] = x[9];      dp_dx[4][2] = x[0] - 1.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = x[0] - 1.0;      dp_dx[4][6] = x[9];      dp_dx[4][7] = x[9];      dp_dx[4][8] = -1.50;      dp_dx[4][9] = x[1] + x[6] + x[7] - 1.0;      
    dp_dx[5][0] = -x[1] + x[2] + x[5] -x[6] -x[7] + 1.0;      dp_dx[5][1] = -x[0] + 2.0*x[9];      dp_dx[5][2] = x[0];      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = x[0];      dp_dx[5][6] = -x[0] + 2.0*x[9];      dp_dx[5][7] = -x[0] + 2.0*x[9];      dp_dx[5][8] = -2.50;      dp_dx[5][9] = 2.0*x[1] + 2.0*x[6] + 2.0*x[7] - 2.0;      
    dp_dx[6][0] = -x[2] -x[5];      dp_dx[6][1] = -x[9];      dp_dx[6][2] = -x[0];      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = -x[0];      dp_dx[6][6] = -x[9];      dp_dx[6][7] = -x[9];      dp_dx[6][8] = 2.50;      dp_dx[6][9] = -x[1] -x[6] -x[7] + 1.0;      
    dp_dx[7][0] = x[1] -x[2] -x[5] + x[6] + x[7];      dp_dx[7][1] = x[0] - 2.0*x[9];      dp_dx[7][2] = -x[0];      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = -x[0];      dp_dx[7][6] = x[0] - 2.0*x[9];      dp_dx[7][7] = x[0] - 2.0*x[9];      dp_dx[7][8] = 1.50;      dp_dx[7][9] = -2.0*x[1] - 2.0*x[6] - 2.0*x[7] + 2.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 1.00;      dp_dx[8][7] = 0.0;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = 0.0;      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = x[4];      dp_dx[9][4] = x[3];      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 0.0;      dp_dx[9][9] = 0.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 1.00;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 0.0;      
}


/**
    Update dpdx matrix of aug
*/
void dpdx_mb_aug(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 1.00;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = x[3] + x[4] - 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = x[0] + 0.5*x[5] - 1.0;      dp_dx[1][4] = x[0] + 0.5*x[5] - 1.0;      dp_dx[1][5] = 0.5*x[3] + 0.5*x[4] - 0.5;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = -x[1] -x[4] + 1.0;      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.5*x[5];      dp_dx[2][4] = -x[0] + 0.5*x[5];      dp_dx[2][5] = 0.5*x[3] + 0.5*x[4] - 0.5;      dp_dx[2][6] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = -1.00;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 1.00;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.00;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 1.00;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 1.00;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = -1.00;      
    dp_dx[7][0] = x[1] -x[3];      dp_dx[7][1] = x[0];      dp_dx[7][2] = 0.0;      dp_dx[7][3] = -x[0] -x[5];      dp_dx[7][4] = -x[5];      dp_dx[7][5] = -x[3] -x[4] + 1.0;      dp_dx[7][6] = 0.0;      
}


/**
    Update dpdx matrix of dio
*/
void dpdx_mb_dio(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0 -x[2];      dp_dx[0][2] = -x[1];      dp_dx[0][3] = -1.00;      dp_dx[0][4] = -1.00;      dp_dx[0][5] = 0.0;      
    dp_dx[1][0] = x[1] -x[3] - 1.0;      dp_dx[1][1] = x[0] -x[5] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[0] -x[5] - 1.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = -x[1] -x[3] + 1.0;      
    dp_dx[2][0] = -x[1] -x[3] + 1.0;      dp_dx[2][1] = -x[0] -x[5];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = -x[0] -x[5];      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -x[1] -x[3] + 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = x[2];      dp_dx[3][2] = x[1];      dp_dx[3][3] = 0.0;      dp_dx[3][4] = -1.00;      dp_dx[3][5] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 2.00;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      
    dp_dx[5][0] = 2.0*x[3];      dp_dx[5][1] = 2.0*x[5];      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 2.0*x[0] + 2.0*x[5];      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 2.0*x[1] + 2.0*x[3] - 2.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 2.00;      dp_dx[6][5] = 0.0;      
}


/**
    Update dpdx matrix of opx
*/
void dpdx_mb_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[3] - 1.0;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = x[0] + 0.5*x[4] - 1.0;      dp_dx[0][4] = 0.5*x[3] - 0.5;      
    dp_dx[1][0] = -x[1] -x[2] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = 0.5*x[4];      dp_dx[1][4] = 0.5*x[3] - 0.5;      
    dp_dx[2][0] = x[1] + x[2] -x[3];      dp_dx[2][1] = x[0];      dp_dx[2][2] = x[0];      dp_dx[2][3] = -x[0] -x[4];      dp_dx[2][4] = 1.0 -x[3];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.00;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.00;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 1.00;      dp_dx[5][4] = 0.0;      
}


/**
    Update dpdx matrix of g
*/
void dpdx_mb_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = -1.00;      
    dp_dx[1][0] = 1.0 -x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      dp_dx[2][2] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      
}


/**
    Update dpdx matrix of ol
*/
void dpdx_mb_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of fsp
*/
void dpdx_mb_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = -1.00;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      
}


/**
    Update dpdx matrix of abc
*/
void dpdx_mb_abc(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of k4tr
*/
void dpdx_mb_k4tr(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 1.00;      dp_dx[0][1] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.00;      
    dp_dx[2][0] = -1.00;      dp_dx[2][1] = -1.00;      
}


/**
    Update dpdx matrix of spl
*/
void dpdx_mb_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 2.0 -x[1];      dp_dx[0][1] = 2.0 -x[0];      
    dp_dx[1][0] = x[1] - 2.0;      dp_dx[1][1] = x[0] - 1.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = -1.0;      
}
/**
    Update dpdx matrix of sp
*/
void dpdx_mb_sp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + 1.0;      dp_dx[0][1] = 1.00;      dp_dx[0][2] = x[0] - 1.0;      
    dp_dx[1][0] = -x[2] - 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 1.0 -x[0];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = -1.00;      dp_dx[2][2] = -1.00;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      
}


/**
    Update dpdx matrix of ilm
*/
void dpdx_mb_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = -1.00;      
    dp_dx[2][0] = -1.00;      dp_dx[2][1] = 0.0;      
}


/**
    Update dpdx matrix of ilmm
*/
void dpdx_mb_ilmm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 1.00;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = -1.00;      dp_dx[1][2] = -1.00;      
    dp_dx[2][0] = -1.00;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.00;      dp_dx[3][2] = 0.0;      
}


/**
    Update dpdx matrix of ep
*/
void dpdx_mb_ep(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = -1.00;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 2.00;      
    dp_dx[2][0] = 1.00;      dp_dx[2][1] = -1.00;      
}


/**
    Update dpdx matrix of bi
*/
void dpdx_mb_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] + x[2] + x[3] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = x[0] - 1.0;      dp_dx[0][4] = -2.0/3.0;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = -1.0/3.0;      
    dp_dx[2][0] = -x[1] -x[2] -x[3];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = -x[0];      dp_dx[2][4] = 1.00;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.00;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.00;      dp_dx[4][4] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.00;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}


/**
    Update dpdx matrix of mu
*/
void dpdx_mb_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = -1.00;      dp_dx[0][4] = -1.00;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 1.0 -x[1];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.00;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.00;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.00;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}


/**
    Update dpdx matrix of oamp
*/
void dpdx_mb_oamp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + x[4] - 1.0;      dp_dx[0][1] = x[7] - 1.0;      dp_dx[0][2] = x[0];      dp_dx[0][3] = -0.5;      dp_dx[0][4] = x[0] - 1.0;      dp_dx[0][5] = x[7] - 1.0;      dp_dx[0][6] = -1.50000000000000;      dp_dx[0][7] = x[1] + x[5] - 1.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.0;      dp_dx[1][2] = -1.0;      dp_dx[1][3] = -0.5;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 1.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 1.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = -1.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      
    dp_dx[5][0] = -x[1] + x[2] + x[4] -x[5] + 1.0;      dp_dx[5][1] = -x[0] + 2.0*x[7];      dp_dx[5][2] = x[0];      dp_dx[5][3] = 0.0;      dp_dx[5][4] = x[0];      dp_dx[5][5] = -x[0] + 2.0*x[7];      dp_dx[5][6] = -2.50000000000000;      dp_dx[5][7] = 2.0*x[1] + 2.0*x[5] - 2.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 1.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      
    dp_dx[7][0] = -x[2] -x[4];      dp_dx[7][1] = -x[7];      dp_dx[7][2] = -x[0];      dp_dx[7][3] = 0.0;      dp_dx[7][4] = -x[0];      dp_dx[7][5] = -x[7];      dp_dx[7][6] = 2.50000000000000;      dp_dx[7][7] = -x[1] -x[5] + 1.0;      
    dp_dx[8][0] = x[1] -x[2] -x[4] + x[5];      dp_dx[8][1] = x[0] - 2.0*x[7];      dp_dx[8][2] = -x[0];      dp_dx[8][3] = 0.0;      dp_dx[8][4] = -x[0];      dp_dx[8][5] = x[0] - 2.0*x[7];      dp_dx[8][6] = 1.50000000000000;      dp_dx[8][7] = -2.0*x[1] - 2.0*x[5] + 2.0;      
}


/**
    Update dpdx matrix of ta
*/
void dpdx_mb_ta(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] + x[3] - 2.0;      dp_dx[0][2] = 1.0;      dp_dx[0][3] = x[1] - 1.0;      
    dp_dx[1][0] = 1.0 -x[2];      dp_dx[1][1] = 0.5*x[3];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = 0.5*x[1] - 0.5;      
    dp_dx[2][0] = -x[1] + x[2];      dp_dx[2][1] = -x[0] - 1.5*x[3];      dp_dx[2][2] = x[0];      dp_dx[2][3] = 1.5 - 1.5*x[1];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 2.00000000000000;      dp_dx[4][2] = -2.00000000000000;      dp_dx[4][3] = 0.0;      
}

/**
    Update dpdx matrix of chl
*/
void dpdx_mb_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -x[1] -x[2] -x[3];      dp_dx[0][1] = -x[0] + 0.25*x[4] + 1.25*x[5];      dp_dx[0][2] = -x[0] + 1.25*x[5];      dp_dx[0][3] = -x[0] - 0.25*x[4] + 1.25*x[5] + 2.0;      dp_dx[0][4] = 0.25*x[1] - 0.25*x[3] - 0.25;      dp_dx[0][5] = 1.25*x[1] + 1.25*x[2] + 1.25*x[3] - 1.25;      
    dp_dx[1][0] = 3.0*x[1] + 2.0*x[2] + x[3] - 2.0;      dp_dx[1][1] = 3.0*x[0] - 1.25*x[4] - 2.25*x[5] - 1.0;      dp_dx[1][2] = 2.0*x[0] - 2.25*x[5] - 1.0;      dp_dx[1][3] = x[0] + 1.25*x[4] - 2.25*x[5] - 1.0;      dp_dx[1][4] = -1.25*x[1] + 1.25*x[3] + 1.25;      dp_dx[1][5] = -2.25*x[1] - 2.25*x[2] - 2.25*x[3] + 2.25;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = -1.00;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      
    dp_dx[3][0] = x[1] + x[2] + x[3];      dp_dx[3][1] = x[0] - 0.25*x[4] - 1.25*x[5];      dp_dx[3][2] = x[0] - 1.25*x[5];      dp_dx[3][3] = x[0] + 0.25*x[4] - 1.25*x[5];      dp_dx[3][4] = -0.25*x[1] + 0.25*x[3] + 0.25;      dp_dx[3][5] = -1.25*x[1] - 1.25*x[2] - 1.25*x[3] + 1.25;      
    dp_dx[4][0] = -x[1] -x[2] -x[3] + 1.0;      dp_dx[4][1] = -x[0] + x[5];      dp_dx[4][2] = -x[0] + x[5];      dp_dx[4][3] = -x[0] + x[5];      dp_dx[4][4] = 0.0;      dp_dx[4][5] = x[1] + x[2] + x[3] - 1.0;      
    dp_dx[5][0] = -2.0*x[1] -x[2] + 1.0;      dp_dx[5][1] = -2.0*x[0] + 1.25*x[4] + 1.25*x[5];      dp_dx[5][2] = -x[0] + 1.25*x[5];      dp_dx[5][3] = -1.25*x[4] + 1.25*x[5];      dp_dx[5][4] = 1.25*x[1] - 1.25*x[3] - 1.25;      dp_dx[5][5] = 1.25*x[1] + 1.25*x[2] + 1.25*x[3] - 1.25;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.00;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      
}

    
/**
    Endmember fraction of L
*/
void px_mb_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*(x[7] + 1.0);
        p[1]           = x[1]*x[2]*(x[7] + 1.0);
        p[2]           = x[1]*(1.0 -x[2])*(x[7] + 1.0);
        p[3]           = x[3]*(x[7] + 1.0) -x[7];
        p[4]           = x[4]*(x[7] + 1.0) -x[7];
        p[5]           = x[5]*x[6]*(x[7] + 1.0);
        p[6]           = x[5]*(1.0 -x[6])*(x[7] + 1.0);
        p[7]           = x[7] + (x[7] + 1.0)*(-x[0] -x[1] -x[3] -x[4] -x[5]) + 1.0;
        p[8]           = x[7];
}

    
/**
    Endmember fraction of amp
*/
void px_mb_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] + x[2] - 0.5*x[3] + x[5] -x[6] -x[7];
        p[1]           = x[1] -x[2] - 0.5*x[3] + x[6];
        p[2]           = -x[3]*x[4] + x[3];
        p[3]           = x[2] -x[6];
        p[4]           = x[0]*x[2] + x[0]*x[5] -x[0] + x[1]*x[9] -x[2] -x[5] + x[6]*x[9] + x[7]*x[9] - 1.5*x[8] -x[9] + 1.0;
        p[5]           = -x[0]*x[1] + x[0]*x[2] + x[0]*x[5] -x[0]*x[6] -x[0]*x[7] + x[0] + 2.0*x[1]*x[9] + 2.0*x[6]*x[9] + 2.0*x[7]*x[9] - 2.5*x[8] - 2.0*x[9];
        p[6]           = -x[0]*x[2] -x[0]*x[5] -x[1]*x[9] -x[6]*x[9] -x[7]*x[9] + 2.5*x[8] + x[9];
        p[7]           = x[0]*x[1] -x[0]*x[2] -x[0]*x[5] + x[0]*x[6] + x[0]*x[7] - 2.0*x[1]*x[9] - 2.0*x[6]*x[9] - 2.0*x[7]*x[9] + 1.5*x[8] + 2.0*x[9];
        p[8]           = x[6];
        p[9]           = x[3]*x[4];
        p[10]           = x[7];
}

    
/**
    Endmember fraction of aug
*/
void px_mb_aug(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] + x[3];
        p[1]           = x[0]*x[3] + x[0]*x[4] -x[0] + 0.5*x[3]*x[5] -x[3] + 0.5*x[4]*x[5] -x[4] - 0.5*x[5] + 1.0;
        p[2]           = -x[0]*x[1] -x[0]*x[4] + x[0] + 0.5*x[3]*x[5] + 0.5*x[4]*x[5] - 0.5*x[5];
        p[3]           = -x[2] + x[4];
        p[4]           = x[2];
        p[5]           = x[6];
        p[6]           = x[1] -x[6];
        p[7]           = x[0]*x[1] -x[0]*x[3] -x[3]*x[5] -x[4]*x[5] + x[5];
}

    
/**
    Endmember fraction of dio
*/
void px_mb_dio(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1]*x[2] + x[1] -x[3] -x[4];
        p[1]           = x[0]*x[1] -x[0]*x[3] -x[0] -x[1]*x[5] -x[1] -x[3]*x[5] -x[3] + x[5] + 1.0;
        p[2]           = -x[0]*x[1] -x[0]*x[3] + x[0] -x[1]*x[5] -x[3]*x[5] + x[5];
        p[3]           = x[1]*x[2] -x[4];
        p[4]           = 2.0*x[3];
        p[5]           = 2.0*x[0]*x[3] + 2.0*x[1]*x[5] + 2.0*x[3]*x[5] - 2.0*x[5];
        p[6]           = 2.0*x[4];
}

    
/**
    Endmember fraction of opx
*/
void px_mb_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[3] -x[0] -x[1] -x[2] + 0.5*x[3]*x[4] -x[3] - 0.5*x[4] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[2] + x[0] + 0.5*x[3]*x[4] - 0.5*x[4];
        p[2]           = x[0]*x[1] + x[0]*x[2] -x[0]*x[3] -x[3]*x[4] + x[4];
        p[3]           = x[1];
        p[4]           = x[2];
        p[5]           = x[3];
}

    
/**
    Endmember fraction of g
*/
void px_mb_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] -x[0] -x[1] -x[2] + 1.0;
        p[1]           = -x[0]*x[1] + x[0];
        p[2]           = x[1];
        p[3]           = x[2];
}

    
/**
    Endmember fraction of ol
*/
void px_mb_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of fsp
*/
void px_mb_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] -x[1] + 1.0;
        p[1]           = x[0];
        p[2]           = x[1];
}

    
/**
    Endmember fraction of abc
*/
void px_mb_abc(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of k4tr
*/
void px_mb_k4tr(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0];
        p[1]           = x[1];
        p[2]           = -x[0] -x[1] + 1.0;
}

  
/**
    Endmember fraction of spl
*/
void px_mb_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0]*x[1] + 2.0*x[0] + 2.0*x[1] - 2.0;
        p[1]           = (1.0 -x[0])*(2.0 -x[1]);
        p[2]           = 1.0 -x[1];
}  
/**
    Endmember fraction of sp
*/
void px_mb_sp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1] + (x[0] - 1.0)*(x[2] + 1.0);
        p[1]           = (1.0 -x[0])*(x[2] + 1.0);
        p[2]           = -x[1] -x[2] + 1.0;
        p[3]           = x[2];
}

    
/**
    Endmember fraction of ilm
*/
void px_mb_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = x[0] -x[1];
        p[2]           = 1.0 -x[0];
}

    
/**
    Endmember fraction of ilmm
*/
void px_mb_ilmm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[2];
        p[1]           = x[0] -x[1] -x[2];
        p[2]           = 1.0 -x[0];
        p[3]           = x[1];
}

    
/**
    Endmember fraction of ep
*/
void px_mb_ep(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] -x[1] + 1.0;
        p[1]           = 2.0*x[1];
        p[2]           = x[0] -x[1];
}

    
/**
    Endmember fraction of bi
*/
void px_mb_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] -x[0] -x[1] -x[2] -x[3] - 2.0/3.0*x[4] + 1.0;
        p[1]           = x[0] - 1.0/3.0*x[4];
        p[2]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + x[4];
        p[3]           = x[1];
        p[4]           = x[3];
        p[5]           = x[2];
}

    
/**
    Endmember fraction of mu
*/
void px_mb_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1] -x[2] -x[3] -x[4];
        p[1]           = x[0]*x[1] -x[0] -x[1] + 1.0;
        p[2]           = -x[0]*x[1] + x[0];
        p[3]           = x[3];
        p[4]           = x[4];
        p[5]           = x[2];
}

    
/**
    Endmember fraction of chl
*/
void px_mb_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + 0.25*x[1]*x[4] + 1.25*x[1]*x[5] + 1.25*x[2]*x[5] - 0.25*x[3]*x[4] + 1.25*x[3]*x[5] + 2.0*x[3] - 0.25*x[4] - 1.25*x[5];
        p[1]           = 3.0*x[0]*x[1] + 2.0*x[0]*x[2] + x[0]*x[3] - 2.0*x[0] - 1.25*x[1]*x[4] - 2.25*x[1]*x[5] -x[1] - 2.25*x[2]*x[5] -x[2] + 1.25*x[3]*x[4] - 2.25*x[3]*x[5] -x[3] + 1.25*x[4] + 2.25*x[5] + 1.0;
        p[2]           = x[1] -x[3];
        p[3]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] - 0.25*x[1]*x[4] - 1.25*x[1]*x[5] - 1.25*x[2]*x[5] + 0.25*x[3]*x[4] - 1.25*x[3]*x[5] + 0.25*x[4] + 1.25*x[5];
        p[4]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + x[0] + x[1]*x[5] + x[2]*x[5] + x[3]*x[5] -x[5];
        p[5]           = -2.0*x[0]*x[1] -x[0]*x[2] + x[0] + 1.25*x[1]*x[4] + 1.25*x[1]*x[5] + 1.25*x[2]*x[5] - 1.25*x[3]*x[4] + 1.25*x[3]*x[5] - 1.25*x[4] - 1.25*x[5];
        p[6]           = x[2];
}

 
/**
    Endmember fraction of oamp
*/
void px_mb_oamp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[2] + x[0]*x[4] -x[0] + x[1]*x[7] -x[1] - 0.5*x[3] -x[4] + x[5]*x[7] -x[5] - 1.5*x[6] -x[7] + 1.0;
        p[1]           = x[1] -x[2] - 0.5*x[3] + x[5];
        p[2]           = x[3];
        p[3]           = x[2] -x[5];
        p[4]           = x[4];
        p[5]           = -x[0]*x[1] + x[0]*x[2] + x[0]*x[4] -x[0]*x[5] + x[0] + 2.0*x[1]*x[7] + 2.0*x[5]*x[7] - 2.5*x[6] - 2.0*x[7];
        p[6]           = x[5];
        p[7]           = -x[0]*x[2] -x[0]*x[4] -x[1]*x[7] -x[5]*x[7] + 2.5*x[6] + x[7];
        p[8]           = x[0]*x[1] -x[0]*x[2] -x[0]*x[4] + x[0]*x[5] - 2.0*x[1]*x[7] - 2.0*x[5]*x[7] + 1.5*x[6] + 2.0*x[7];
}

    
/**
    Endmember fraction of ta
*/
void px_mb_ta(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] -x[0] + x[1]*x[3] - 2.0*x[1] + x[2] -x[3] + 1.0;
        p[1]           = -x[0]*x[2] + x[0] + 0.5*x[1]*x[3] - 0.5*x[3];
        p[2]           = -x[0]*x[1] + x[0]*x[2] - 1.5*x[1]*x[3] + 1.5*x[3];
        p[3]           = x[2];
        p[4]           = 2.0*x[1] - 2.0*x[2];
}


/**
    Objective function of L
*/
double obj_mb_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_liq(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = -x[7] +(x[7] + 1.0)*(x[0] + x[1] + x[3] + x[4] + x[5]);
    sf[1]          = x[0]*(x[7] + 1.0);
    sf[2]          = x[1]*x[2]*(x[7] + 1.0);
    sf[3]          = x[1]*(1.0 -x[2])*(x[7] + 1.0);
    sf[4]          = x[3]*(x[7] + 1.0) - x[7];
    sf[5]          = x[4]*(x[7] + 1.0) - x[7];
    sf[6]          = x[7] +(x[7] + 1.0)*(-x[0] -x[1] -x[3] -x[4] -x[5]) + 1.0;
    sf[7]          = x[7];
    sf[8]          = x[5]*(x[7] + 1.0);
    sf[9]          = x[6];
    sf[10]         = 1.0 - x[6];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[1])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*sf[2] + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[3] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*sf[4] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*sf[5])) + mu_Gex[4];
    double complex cp_9_5p0 = cpow(sf[9], 5.0);
    double complex cp_10_5p0 = cpow(sf[10], 5.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    mu[5]          = gb[5] + R*T*rlog((sf[0]*sf[8]*cp_9_5p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*cp_10_5p0*sf[8])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((cp_6_2p0)) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*sf[7] + d_em[8])) + mu_Gex[8];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_liq(SS_ref_db,x);

        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}

/**
    Objective function of amp
*/
double obj_mb_amp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_amp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[3];
    sf[1]          = -x[3]*x[4] +x[3];
    sf[2]          =x[3]*x[4];
    sf[3]          = -x[0] +x[8] + 1.0;
    sf[4]          =x[0] - x[8];
    sf[5]          =x[0]*x[1] +x[0]*x[6] +x[0]*x[7] - x[0] - x[1]*x[9] - x[1] - x[6]*x[9] - x[6] - x[7]*x[9] - x[7] +x[9] + 1.0;
    sf[6]          = -x[0]*x[1] - x[0]*x[6] - x[0]*x[7] +x[0] +x[1]*x[9] +x[6]*x[9] +x[7]*x[9] - x[9];
    sf[7]          =x[1];
    sf[8]          =x[6];
    sf[9]          =x[7];
    sf[10]          =x[5];
    sf[11]          =x[0]*x[2] +x[0]*x[5] - x[0] +x[1]*x[9] - x[2] - x[5] +x[6]*x[9] +x[7]*x[9] - 1.5*x[8] - x[9] + 1.0;
    sf[12]          = -x[0]*x[2] - x[0]*x[5] +x[0] - x[1]*x[9] - x[6]*x[9] - x[7]*x[9] + 1.5*x[8] +x[9];
    sf[13]          =x[2];
    sf[14]          = -0.5*x[1] + 0.5*x[2] - 0.25*x[3] - 0.5*x[6] - 0.5*x[7] + 1.0;
    sf[15]          = 0.5*x[1] - 0.5*x[2] + 0.25*x[3] + 0.5*x[6] + 0.5*x[7];
    sf[16]          = 1.0 - x[7];
    sf[17]          =x[7];
    
    
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_16_2p0 = cpow(sf[16], 2.0);
    double complex cp_3_3p0 = cpow(sf[3], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_7_2p0 = cpow(sf[7], 2.0);
    double complex cp_13_2p0 = cpow(sf[13], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_12_2p0 = cpow(sf[12], 2.0);
    double complex cp_4_3p0 = cpow(sf[4], 3.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_17_2p0 = cpow(sf[17], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cs_14 = csqrt(sf[14]);
    double complex cs_15 = csqrt(sf[15]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_10_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_5_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[0]*cp_10_2p0*cs_14*cs_15*cp_16_2p0*cp_3_3p0*cp_7_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((8.0*cp_10_2p0*cs_14*cs_15*cp_16_2p0*sf[1]*cp_3_3p0*sf[5]*sf[7] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cp_13_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_7_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*cp_11_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_5_2p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_4_3p0*cp_6_2p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_6_2p0)) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_4_3p0*cp_5_2p0)) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cp_13_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_8_2p0 + d_em[8])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((8.0*cp_10_2p0*cs_14*cs_15*cp_16_2p0*sf[2]*cp_3_3p0*sf[5]*sf[7] + d_em[9])) + mu_Gex[9];
    mu[10]          = gb[10] + R*T*rlog((2.0*sf[0]*cp_10_2p0*cs_14*cs_15*cp_17_2p0*cp_3_3p0*cp_9_2p0  + d_em[10] )) + mu_Gex[10];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_amp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}

/**
    Objective function of aug
*/
double obj_mb_aug(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_aug(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] +x[0]*x[4] - x[0] - x[1] - 0.5*x[3]*x[5] - 0.5*x[4]*x[5] - x[4] + 0.5*x[5] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[4] +x[0] + 0.5*x[3]*x[5] + 0.5*x[4]*x[5] - 0.5*x[5];
    sf[2]          =x[1] - x[2] +x[4];
    sf[3]          =x[2];
    sf[4]          =x[0]*x[3] +x[0]*x[4] - x[0] + 0.5*x[3]*x[5] - x[3] + 0.5*x[4]*x[5] - x[4] - 0.5*x[5] + 1.0;
    sf[5]          = -x[0]*x[3] - x[0]*x[4] +x[0] - 0.5*x[3]*x[5] - 0.5*x[4]*x[5] + 0.5*x[5];
    sf[6]          =x[3];
    sf[7]          =x[4];
    sf[8]          = -0.5*x[1] + 0.5*x[6] + 1.0;
    sf[9]          = 0.5*x[1] - 0.5*x[6];
    sf[10]          = -0.5*x[1] - 0.5*x[6] + 1.0;
    sf[11]          = 0.5*x[1] + 0.5*x[6];
    
    
    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cp_8_0p25 = cpow(sf[8], 0.25);
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cp_10_0p125 = cpow(sf[10], 0.125);
    double complex cp_11_0p125 = cpow(sf[11], 0.125);
    double complex cp_8_0p125 = cpow(sf[8], 0.125);
    double complex cp_9_0p125 = cpow(sf[9], 0.125);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_10_0p25*sf[6]*cp_8_0p25 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*cp_10_0p25*sf[4]*cp_8_0p25)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_10_0p25*sf[1]*sf[5]*cp_8_0p25)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_10_0p25*sf[2]*sf[7]*cp_8_0p25 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cp_10_0p25*sf[3]*sf[7]*cp_8_0p25 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((cp_11_0p25*sf[2]*sf[6]*cp_8_0p25 + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((1.4142*cp_10_0p125*cp_11_0p125*sf[2]*sf[6]*cp_8_0p125*cp_9_0p125 + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_10_0p25*sf[5]*cp_8_0p25)) + mu_Gex[7];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_aug(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of dio
*/
double obj_mb_dio(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_dio(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] - x[0]*x[3] - x[0] - x[1]*x[5] - x[1] - x[3]*x[5] +x[3] +x[5] + 1.0;
    sf[1]          = -x[0]*x[1] +x[0]*x[3] +x[0] +x[1]*x[5] +x[3]*x[5] - x[5];
    sf[2]          =x[1]*x[2] - x[4];
    sf[3]          = -x[1]*x[2] +x[1] - x[3] +x[4];
    sf[4]          =x[0]*x[1] +x[0]*x[3] - x[0] +x[1]*x[5] - x[1] +x[3]*x[5] - x[3] - x[5] + 1.0;
    sf[5]          = -x[0]*x[1] - x[0]*x[3] +x[0] - x[1]*x[5] - x[3]*x[5] +x[5];
    sf[6]          =x[1]*x[2] +x[4];
    sf[7]          = -x[1]*x[2] +x[1] +x[3] - x[4];
    sf[8]          =x[1] - x[3];
    sf[9]          = -x[1] +x[3] + 1.0;
    sf[10]          =x[1] +x[3];
    sf[11]          = -x[1] - x[3] + 1.0;
    
    
    double complex cs_10 = csqrt(sf[10]);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_7 = csqrt(sf[7]);
    double complex cs_8 = csqrt(sf[8]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_11 = csqrt(sf[11]);
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_9 = csqrt(sf[9]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_2 = csqrt(sf[2]);
    double complex cs_6 = csqrt(sf[6]);
    mu[0]          = gb[0] + R*T*rlog((cs_10*cs_3*cs_7*cs_8 +d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_0*cs_11*cs_4*cs_9 +d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cs_11*cs_1*cs_5*cs_9 +d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cs_10*cs_2*cs_6*cs_8 +d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cs_0*cs_10*cs_7*cs_9 +d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((cs_11*cs_1*cs_4*cs_9 +d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((cs_10*cs_3*cs_6*cs_8 +d_em[6])) + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_dio(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of opx
*/
double obj_mb_opx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_opx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] +x[0]*x[2] - x[0] - x[1] - x[2] - 0.5*x[3]*x[4] + 0.5*x[4] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[2] +x[0] + 0.5*x[3]*x[4] - 0.5*x[4];
    sf[2]          =x[2];
    sf[3]          =x[1];
    sf[4]          =x[0]*x[3] - x[0] + 0.5*x[3]*x[4] - x[3] - 0.5*x[4] + 1.0;
    sf[5]          = -x[0]*x[3] +x[0] - 0.5*x[3]*x[4] + 0.5*x[4];
    sf[6]          =x[3];
    sf[7]          = 0.5*x[1] + 0.5*x[2];
    sf[8]          = -0.5*x[1] - 0.5*x[2] + 1.0;
    
    
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cp_8_0p25 = cpow(sf[8], 0.25);
    double complex cs_8 = csqrt(sf[8]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4]*cs_8)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[5]*cs_8)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[5]*cs_8)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((1.4142*sf[3]*sf[4]*cp_7_0p25*cp_8_0p25)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*sf[2]*sf[4]*cp_7_0p25*cp_8_0p25 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[0]*sf[6]*cs_8 + d_em[5])) + mu_Gex[5];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of g
*/
double obj_mb_g(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_g(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[0]*x[1] +x[0];
    sf[2]          =x[1];
    sf[3]          = 1.0 - x[2];
    sf[4]          =x[2];
    
    
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_3p0*cp_3_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_3p0*cp_3_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_2_3p0*cp_3_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_0_3p0*cp_4_2p0 + d_em[3])) + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of ol
*/
double obj_mb_ol(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mb_ol(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[0];
    sf[1]          =x[0];
    
    
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_2p0)) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_ol(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of fsp
*/
double obj_mb_fsp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_fsp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] - x[1] + 1.0;
    sf[1]          =x[0];
    sf[2]          =x[1];
    sf[3]          = 0.25*x[0] + 0.25;
    sf[4]          = 0.75 - 0.25*x[0];
    
    
    double complex cp_3_0p25 = cpow(sf[3], 0.25);
    double complex cp_4_0p75 = cpow(sf[4], 0.75);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[0]          = gb[0] + R*T*rlog((1.7548*sf[0]*cp_3_0p25*cp_4_0p75 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[1]*cs_3*cs_4 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.7548*sf[2]*cp_3_0p25*cp_4_0p75 + d_em[2])) + mu_Gex[2];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_fsp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of abc
*/
double obj_mb_abc(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_abc(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[0];
    sf[1]          =x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0] + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1] + d_em[1])) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_abc(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of k4tr
*/
double obj_mb_k4tr(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mb_k4tr(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0];
    sf[1]          =x[1];
    sf[2]          = -x[0] - x[1] + 1.0;
    sf[3]          = 0.25*x[1] + 0.25;
    sf[4]          = 0.75 - 0.25*x[1];
    
    
    double complex cp_3_0p25 = cpow(sf[3], 0.25);
    double complex cp_4_0p75 = cpow(sf[4], 0.75);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[0]          = gb[0] + R*T*rlog((1.7548*sf[0]*cp_3_0p25*cp_4_0p75)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[1]*cs_3*cs_4)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.7548*sf[2]*cp_3_0p25*cp_4_0p75)) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_k4tr(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
        
/**
    Objective function of spl
*/
double obj_mb_spl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_spl(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[1];
    sf[1]          = 1.0 - x[1];
    sf[2]          = 1.0 - x[0];
    sf[3]          =x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[3])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*sf[2])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[3]  + d_em[2])) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        double dsf[4][2] = {{0.0,1.0},{0.0,-1.0},{-1.0,0.0},{1.0,0.0}};
        int    ia[3]    = {0, 0, 1};
        int    ib[3]    = {3, 2, 3};
        double de[3]    = {0.0, 0.0, d_em[2]};
        dpdx_mb_spl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            for (int j = 0; j < n_em; j++){
                dfx[i] += d->factor*R*T*d->p[j]*(sf[ib[j]]*dsf[ia[j]][i] + sf[ia[j]]*dsf[ib[j]][i])/(sf[ia[j]]*sf[ib[j]] + de[j]);
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}  
/**
    Objective function of sp
*/
double obj_mb_sp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_sp(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[1];
    sf[1]          = -x[1] - x[2] + 1.0;
    sf[2]          =x[2];
    sf[3]          = 1.0 - x[0];
    sf[4]          =x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*sf[3])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[4] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[2]*sf[4] + d_em[3])) + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        double dsf[5][3] = {{0.0,1.0,0.0},{0.0,-1.0,-1.0},{0.0,0.0,1.0},{-1.0,0.0,0.0},{1.0,0.0,0.0}};
        int    ia[4]    = {0, 0, 1, 2};
        int    ib[4]    = {4, 3, 4, 4};
        double de[4]    = {0.0, 0.0, d_em[2], d_em[3]};
        dpdx_mb_sp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            for (int j = 0; j < n_em; j++){
                dfx[i] += d->factor*R*T*d->p[j]*(sf[ib[j]]*dsf[ia[j]][i] + sf[ia[j]]*dsf[ib[j]][i])/(sf[ia[j]]*sf[ib[j]] + de[j]);
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of ilm
*/
double obj_mb_ilm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_ilm(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 0.5*x[0] + 0.5*x[1];
    sf[1]          = 0.5*x[0] - 0.5*x[1];
    sf[2]          = 1.0 - x[0];
    sf[3]          = 0.5*x[0] - 0.5*x[1];
    sf[4]          = 0.5*x[0] + 0.5*x[1];
    sf[5]          = 1.0 - x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4] + d_em[0])) + mu_Gex[0];
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[1]          = gb[1] + R*T*rlog((4.0*cs_0*cs_1*cs_3*cs_4 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[2]*sf[5] + d_em[2] )) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_ilm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of ilmm
*/
double obj_mb_ilmm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_ilmm(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 0.5*x[0] - 0.5*x[1] + 0.5*x[2];
    sf[1]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2];
    sf[2]          =x[1];
    sf[3]          = 1.0 - x[0];
    sf[4]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2];
    sf[5]          = 0.5*x[0] + 0.5*x[1] + 0.5*x[2];
    sf[6]          = 1.0 - x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[5] + d_em[0])) + mu_Gex[0];
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_5 = csqrt(sf[5]);
    mu[1]          = gb[1] + R*T*rlog((4.0*cs_0*cs_1*cs_4*cs_5 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[3]*sf[6] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[2]*sf[5] + d_em[3])) + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_ilmm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of ep
*/
double obj_mb_ep(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_ep(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[0] - x[1];
    sf[1]          = -x[0] +x[1] + 1.0;
    sf[2]          =x[0] +x[1];
    sf[3]          = -x[0] - x[1] + 1.0;
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[1]*sf[3])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[2] + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[2] + d_em[2])) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_ep(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of bi
*/
double obj_mb_bi(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_bi(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] +x[0]*x[2] +x[0]*x[3] - x[0] - x[1] - x[2] - x[3] - 2.0/3.0*x[4] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[2] - x[0]*x[3] +x[0] + 2.0/3.0*x[4];
    sf[2]          =x[2];
    sf[3]          =x[3];
    sf[4]          =x[1];
    sf[5]          = -x[0] + 1.0/3.0*x[4] + 1.0;
    sf[6]          =x[0] - 1.0/3.0*x[4];
    sf[7]          = -0.5*x[1] - 0.5*x[2] + 0.5;
    sf[8]          = 0.5*x[1] + 0.5*x[2] + 0.5;
    sf[9]          = 1.0 - x[3];
    sf[10]          =x[3];
    
    
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    mu[0]          = gb[0] + R*T*rlog((4.0*sf[0]*cp_5_2p0*sf[7]*sf[8]*cp_9_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((4.0*sf[1]*cp_6_2p0*sf[7]*sf[8]*cp_9_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((4.0*sf[1]*cp_5_2p0*sf[7]*sf[8]*cp_9_2p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[4]*cp_5_2p0*cp_8_2p0*cp_9_2p0)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((4.0*cp_10_2p0*sf[3]*cp_5_2p0*sf[7]*sf[8] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[2]*cp_5_2p0*cp_8_2p0*cp_9_2p0 + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_bi(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
    
/**
    Objective function of mu
*/
double obj_mb_mu(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_mu(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[3] - x[4] + 1.0;
    sf[1]          =x[3];
    sf[2]          =x[4];
    sf[3]          =x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[4]          = -x[0]*x[1] +x[0];
    sf[5]          =x[1];
    sf[6]          = 1.0 - x[2];
    sf[7]          =x[2];
    sf[8]          = -0.5*x[1] - 0.5*x[4] + 1.0;
    sf[9]          = 0.5*x[1] + 0.5*x[4];
    
    
    mu[0]          = gb[0] + R*T*rlog((4.0*sf[0]*sf[5]*sf[6]*sf[8]*sf[9])) + mu_Gex[0];
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    mu[1]          = gb[1] + R*T*rlog((sf[0]*sf[3]*sf[6]*cp_8_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[4]*sf[6]*cp_8_2p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((4.0*sf[1]*sf[5]*sf[6]*sf[8]*sf[9] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[2]*sf[5]*sf[6]*cp_9_2p0 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((4.0*sf[0]*sf[5]*sf[7]*sf[8]*sf[9]+ d_em[5])) + mu_Gex[5];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_mu(SS_ref_db,x);
         for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}

/**
    Objective function of chl
*/
double obj_mb_chl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_chl(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] - x[0]*x[3] - x[0] - x[1]*x[4] - x[1] +x[3]*x[4] +x[3] +x[4] + 1.0;
    sf[1]          = -x[0]*x[1] +x[0]*x[3] +x[0] +x[1]*x[4] - x[3]*x[4] - x[4];
    sf[2]          =x[1] - x[3];
    sf[3]          = -x[0] + 0.25*x[1]*x[4] + 0.25*x[1]*x[5] + 0.25*x[2]*x[5] - 0.25*x[3]*x[4] + 0.25*x[3]*x[5] - 0.25*x[4] - 0.25*x[5] + 1.0;
    sf[4]          =x[0] - 0.25*x[1]*x[4] - 0.25*x[1]*x[5] - 0.25*x[2]*x[5] + 0.25*x[3]*x[4] - 0.25*x[3]*x[5] + 0.25*x[4] + 0.25*x[5];
    sf[5]          =x[0]*x[1] +x[0]*x[2] +x[0]*x[3] - x[0] - x[1]*x[5] - x[1] - x[2]*x[5] - x[2] - x[3]*x[5] - x[3] +x[5] + 1.0;
    sf[6]          = -x[0]*x[1] - x[0]*x[2] - x[0]*x[3] +x[0] +x[1]*x[5] +x[2]*x[5] +x[3]*x[5] - x[5];
    sf[7]          =x[2];
    sf[8]          =x[1] +x[3];
    sf[9]          = -x[1] - 0.5*x[2] + 1.0;
    sf[10]          =x[1] + 0.5*x[2];
    
    
    double complex cp_3_4p0 = cpow(sf[3], 4.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_4_4p0 = cpow(sf[4], 4.0);
    mu[0]          = gb[0] + R*T*rlog((4.0*sf[0]*sf[10]*cp_3_4p0*sf[8]*sf[9])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*cp_3_4p0*sf[5]*cp_9_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_10_2p0*sf[2]*cp_3_4p0*sf[8])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((4.0*sf[10]*sf[1]*cp_4_4p0*sf[8]*sf[9])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*cp_4_4p0*sf[6]*cp_9_2p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[1]*cp_3_4p0*sf[5]*cp_9_2p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((4.0*sf[0]*sf[10]*cp_3_4p0*sf[7]*sf[9] + d_em[6])) + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_chl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}

/**
    Objective function of oamp
*/
double obj_mb_oamp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mb_oamp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[3];
    sf[1]          =x[3];
    sf[2]          =x[4];
    sf[3]          =x[2];
    sf[4]          =x[0]*x[2] +x[0]*x[4] - x[0] +x[1]*x[7] - x[2] - x[4] +x[5]*x[7] - 1.5*x[6] - x[7] + 1.0;
    sf[5]          = -x[0]*x[2] - x[0]*x[4] +x[0] - x[1]*x[7] - x[5]*x[7] + 1.5*x[6] +x[7];
    sf[6]          = -x[0] +x[6] + 1.0;
    sf[7]          =x[0] - x[6];
    sf[8]          =x[1];
    sf[9]          =x[5];
    sf[10]          =x[0]*x[1] +x[0]*x[5] - x[0] - x[1]*x[7] - x[1] - x[5]*x[7] - x[5] +x[7] + 1.0;
    sf[11]          = -x[0]*x[1] - x[0]*x[5] +x[0] +x[1]*x[7] +x[5]*x[7] - x[7];
    sf[12]          = 0.5*x[1] - 0.5*x[2] + 0.25*x[3] + 0.5*x[5];
    sf[13]          = -0.5*x[1] + 0.5*x[2] - 0.25*x[3] - 0.5*x[5] + 1.0;
    
    
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_6_3p0 = cpow(sf[6], 3.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_2_2p0 = cpow(sf[2], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_7_3p0 = cpow(sf[7], 3.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cs_12 = csqrt(sf[12]);
    double complex cs_13 = csqrt(sf[13]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_10_2p0*sf[13]*cp_4_2p0*cp_6_3p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[0]*cs_12*cs_13*cp_4_2p0*cp_6_3p0*cp_8_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((8.0*sf[10]*cs_12*cs_13*sf[1]*cp_4_2p0*cp_6_3p0*sf[8] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*sf[13]*cp_3_2p0*cp_6_3p0*cp_8_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*cp_10_2p0*sf[13]*cp_2_2p0*cp_6_3p0 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[0]*cp_11_2p0*sf[13]*cp_5_2p0*cp_7_3p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*sf[13]*cp_3_2p0*cp_6_3p0*cp_9_2p0 + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_11_2p0*sf[13]*cp_5_2p0*cp_6_3p0)) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cp_10_2p0*sf[13]*cp_5_2p0*cp_7_3p0)) + mu_Gex[8];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_oamp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ta
*/
double obj_mb_ta(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mb_ta(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[2];
    sf[1]          =x[0]*x[2] - x[0] - 0.5*x[1]*x[3] - x[2] + 0.5*x[3] + 1.0;
    sf[2]          = -x[0]*x[2] +x[0] + 0.5*x[1]*x[3] - 0.5*x[3];
    sf[3]          =x[0]*x[1] - x[0] +x[1]*x[3] - x[1] - x[3] + 1.0;
    sf[4]          = -x[0]*x[1] +x[0] - x[1]*x[3] +x[3];
    sf[5]          =x[1];
    sf[6]          = -x[1] +x[2] + 1.0;
    sf[7]          =x[1] - x[2];
    
    
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    mu[0]          = gb[0] + R*T*rlog((sf[1]*cp_3_2p0*cp_6_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[2]*cp_4_2p0*cp_6_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*cp_4_2p0*cp_6_2p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cp_5_2p0*cp_6_2p0)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((16.0*sf[1]*sf[3]*sf[5]*sf[6]*sf[7])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mb_ta(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}


/**************************************************************************************/
/**************************************************************************************/
/**********************ULTRAMAFIC DATABASE (Evans & Frost., 2021)**********************/
/**************************************************************************************/
/**************************************************************************************/

/**
    Update dpdx matrix of fluid
*/
void dpdx_um_fluid(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 1.0;      
    dp_dx[1][0] = -1.0;      
}


/**
    Update dpdx matrix of ol
*/
void dpdx_um_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      
    dp_dx[1][0] = 1.0;      
}


/**
    Update dpdx matrix of br
*/
void dpdx_um_br(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      
    dp_dx[1][0] = 1.0;      
}


/**
    Update dpdx matrix of ch
*/
void dpdx_um_ch(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      
    dp_dx[1][0] = 1.0;      
}


/**
    Update dpdx matrix of atg
*/
void dpdx_um_atg(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] + x[2] - 1.0;      dp_dx[0][1] = x[0] -x[3] - 1.0;      dp_dx[0][2] = x[0] -x[3] - 1.0;      dp_dx[0][3] = -x[1] -x[2] + 1.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = -0.5*x[3];      dp_dx[1][2] = -0.5*x[3];      dp_dx[1][3] = -0.5*x[1] - 0.5*x[2] + 0.5;      
    dp_dx[2][0] = -x[1] -x[2];      dp_dx[2][1] = -x[0] + 1.5*x[3];      dp_dx[2][2] = -x[0] + 1.5*x[3];      dp_dx[2][3] = 1.5*x[1] + 1.5*x[2] - 1.5;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.0;      dp_dx[4][3] = 0.0;      
}


/**
    Update dpdx matrix of g
*/
void dpdx_um_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      
    dp_dx[1][0] = 1.0;      
}


/**
    Update dpdx matrix of ta
*/
void dpdx_um_ta(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] + x[2] - 1.0;      dp_dx[0][1] = x[0] - 2.0;      dp_dx[0][2] = x[0] - 2.0;      dp_dx[0][3] = 0.5*x[4] + 1.0;      dp_dx[0][4] = 0.5*x[3] - 0.5;      
    dp_dx[1][0] = 1.0 -x[3];      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[0] + x[4];      dp_dx[1][4] = x[3] - 1.0;      
    dp_dx[2][0] = -x[1] -x[2] + x[3];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = x[0] - 1.5*x[4];      dp_dx[2][4] = 1.5 - 1.5*x[3];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 2.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = -2.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 2.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 1.0;      dp_dx[5][4] = 0.0;      
}


/**
    Update dpdx matrix of chl
*/
void dpdx_um_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -x[1] -x[2] -x[3];      dp_dx[0][1] = -x[0] + 0.25*x[4] + 1.25*x[5];      dp_dx[0][2] = -x[0] + 1.25*x[5];      dp_dx[0][3] = -x[0] - 0.25*x[4] + 1.25*x[5] + 2.0;      dp_dx[0][4] = 0.25*x[1] - 0.25*x[3] - 0.25;      dp_dx[0][5] = 1.25*x[1] + 1.25*x[2] + 1.25*x[3] - 1.25;      
    dp_dx[1][0] = 3.0*x[1] + 2.0*x[2] + x[3] - 2.0;      dp_dx[1][1] = 3.0*x[0] - 1.25*x[4] - 2.25*x[5] - 1.0;      dp_dx[1][2] = 2.0*x[0] - 2.25*x[5] - 1.0;      dp_dx[1][3] = x[0] + 1.25*x[4] - 2.25*x[5] - 1.0;      dp_dx[1][4] = -1.25*x[1] + 1.25*x[3] + 1.25;      dp_dx[1][5] = -2.25*x[1] - 2.25*x[2] - 2.25*x[3] + 2.25;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = -1.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      
    dp_dx[3][0] = x[1] + x[2] + x[3];      dp_dx[3][1] = x[0] - 0.25*x[4] - 1.25*x[5];      dp_dx[3][2] = x[0] - 1.25*x[5];      dp_dx[3][3] = x[0] + 0.25*x[4] - 1.25*x[5];      dp_dx[3][4] = -0.25*x[1] + 0.25*x[3] + 0.25;      dp_dx[3][5] = -1.25*x[1] - 1.25*x[2] - 1.25*x[3] + 1.25;      
    dp_dx[4][0] = -x[1] -x[2] -x[3] + 1.0;      dp_dx[4][1] = -x[0] + x[5];      dp_dx[4][2] = -x[0] + x[5];      dp_dx[4][3] = -x[0] + x[5];      dp_dx[4][4] = 0.0;      dp_dx[4][5] = x[1] + x[2] + x[3] - 1.0;      
    dp_dx[5][0] = -2.0*x[1] -x[2] + 1.0;      dp_dx[5][1] = -2.0*x[0] + 1.25*x[4] + 1.25*x[5];      dp_dx[5][2] = -x[0] + 1.25*x[5];      dp_dx[5][3] = -1.25*x[4] + 1.25*x[5];      dp_dx[5][4] = 1.25*x[1] - 1.25*x[3] - 1.25;      dp_dx[5][5] = 1.25*x[1] + 1.25*x[2] + 1.25*x[3] - 1.25;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      
}



/**
    Update dpdx matrix of anth
*/
void dpdx_um_anth(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = x[3] - 1.0;      dp_dx[0][2] = -1.50;      dp_dx[0][3] = x[1] - 1.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.00;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = 1.0 - x[1];      dp_dx[2][1] =-x[0] + 2.0*x[3];      dp_dx[2][2] = -2.50;      dp_dx[2][3] = 2.0*x[1] - 2.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] =-x[3];      dp_dx[3][2] = 2.50;      dp_dx[3][3] = 1.0 - x[1];      
    dp_dx[4][0] = x[1];      dp_dx[4][1] = x[0] - 2.0*x[3];      dp_dx[4][2] = 1.50;      dp_dx[4][3] = 2.0 - 2.0*x[1];      
}


/**
    Update dpdx matrix of spi
*/
void dpdx_um_spi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 1.0;      dp_dx[0][1] = 1.0;      
    dp_dx[1][0] = -1.0;      dp_dx[1][1] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = -1.0;      
}


/**
    Update dpdx matrix of opx
*/
void dpdx_um_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -0.50;      
    dp_dx[1][0] = -x[1] -x[2] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = -0.50;      
    dp_dx[2][0] = x[1] + x[2];      dp_dx[2][1] = x[0];      dp_dx[2][2] = x[0];      dp_dx[2][3] = 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.0;      dp_dx[4][3] = 0.0;      
}


/**
    Update dpdx matrix of po
*/
void dpdx_um_po(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 8.0;      
    dp_dx[1][0] = -8.0;      
}

/**
    Update dpdx matrix of pl4tr
*/
void dpdx_ume_pl4tr(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of amp
*/
void dpdx_ume_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = 1.00;      dp_dx[0][3] = -0.500;      dp_dx[0][4] = 1.00;      dp_dx[0][5] = -1.00;      dp_dx[0][6] = 0.0;      dp_dx[0][7] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.00;      dp_dx[1][2] = -1.00;      dp_dx[1][3] = -0.500;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 1.00;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 1.00;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = -1.00;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      
    dp_dx[4][0] = x[2] + x[4] - 1.0;      dp_dx[4][1] = x[7];      dp_dx[4][2] = x[0] - 1.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = x[0] - 1.0;      dp_dx[4][5] = x[7];      dp_dx[4][6] = -1.50;      dp_dx[4][7] = x[1] + x[5] - 1.0;      
    dp_dx[5][0] = -x[1] + x[2] + x[4] -x[5] + 1.0;      dp_dx[5][1] = -x[0] + 2.0*x[7];      dp_dx[5][2] = x[0];      dp_dx[5][3] = 0.0;      dp_dx[5][4] = x[0];      dp_dx[5][5] = -x[0] + 2.0*x[7];      dp_dx[5][6] = -2.50;      dp_dx[5][7] = 2.0*x[1] + 2.0*x[5] - 2.0;      
    dp_dx[6][0] = -x[2] -x[4];      dp_dx[6][1] = -x[7];      dp_dx[6][2] = -x[0];      dp_dx[6][3] = 0.0;      dp_dx[6][4] = -x[0];      dp_dx[6][5] = -x[7];      dp_dx[6][6] = 2.50;      dp_dx[6][7] = -x[1] -x[5] + 1.0;      
    dp_dx[7][0] = x[1] -x[2] -x[4] + x[5];      dp_dx[7][1] = x[0] - 2.0*x[7];      dp_dx[7][2] = -x[0];      dp_dx[7][3] = 0.0;      dp_dx[7][4] = -x[0];      dp_dx[7][5] = x[0] - 2.0*x[7];      dp_dx[7][6] = 1.50;      dp_dx[7][7] = -2.0*x[1] - 2.0*x[5] + 2.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 1.00;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 0.0;      
}


/**
    Update dpdx matrix of aug
*/
void dpdx_ume_aug(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 1.00;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = x[3] + x[4] - 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = x[0] + 0.5*x[5] - 1.0;      dp_dx[1][4] = x[0] + 0.5*x[5] - 1.0;      dp_dx[1][5] = 0.5*x[3] + 0.5*x[4] - 0.5;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = -x[1] -x[4] + 1.0;      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.5*x[5];      dp_dx[2][4] = -x[0] + 0.5*x[5];      dp_dx[2][5] = 0.5*x[3] + 0.5*x[4] - 0.5;      dp_dx[2][6] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = -1.00;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 1.00;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.00;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 1.00;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 1.00;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = -1.00;      
    dp_dx[7][0] = x[1] -x[3];      dp_dx[7][1] = x[0];      dp_dx[7][2] = 0.0;      dp_dx[7][3] = -x[0] -x[5];      dp_dx[7][4] = -x[5];      dp_dx[7][5] = -x[3] -x[4] + 1.0;      dp_dx[7][6] = 0.0;      
}


/**
    Update dpdx matrix of spl
*/
void dpdx_ume_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0/3.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = 2.0/3.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      
    dp_dx[1][0] = -2.0/3.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -2.0/3.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      
    dp_dx[2][0] = 1.0/3.0;      dp_dx[2][1] = 1.0/3.0*x[2] - 1.0/3.0;      dp_dx[2][2] = 1.0/3.0*x[1];      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 2.0/3.0;      dp_dx[2][5] = 2.0/3.0;      
    dp_dx[3][0] = 2.0/3.0;      dp_dx[3][1] = 2.0/3.0*x[2] - 2.0/3.0;      dp_dx[3][2] = 2.0/3.0*x[1];      dp_dx[3][3] = 0.0;      dp_dx[3][4] = -2.0/3.0;      dp_dx[3][5] = -2.0/3.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 1.0/3.0 - 1.0/3.0*x[2];      dp_dx[4][2] = -1.0/3.0*x[1];      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = -2.0/3.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 2.0/3.0 - 2.0/3.0*x[2];      dp_dx[5][2] = -2.0/3.0*x[1];      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 2.0/3.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      
}

//-----------------------px for ev------------------- 
//--------------------------------------------------- 
/**
    Endmember fraction of fluid
*/
void px_um_fluid(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0];
        p[1]           = 1.0 -x[0];
}

    
/**
    Endmember fraction of ol
*/
void px_um_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of br
*/
void px_um_br(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of ch
*/
void px_um_ch(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of atg
*/
void px_um_atg(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] + x[0]*x[2] -x[0] -x[1]*x[3] -x[1] -x[2]*x[3] -x[2] + x[3] + 1.0;
        p[1]           = x[0] - 0.5*x[1]*x[3] - 0.5*x[2]*x[3] + 0.5*x[3];
        p[2]           = -x[0]*x[1] -x[0]*x[2] + 1.5*x[1]*x[3] + 1.5*x[2]*x[3] - 1.5*x[3];
        p[3]           = x[1];
        p[4]           = x[2];
}

    
/**
    Endmember fraction of g
*/
void px_um_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of ta
*/
void px_um_ta(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] + x[0]*x[2] -x[0] - 2.0*x[1] - 2.0*x[2] + 0.5*x[3]*x[4] + x[3] - 0.5*x[4] + 1.0;
        p[1]           = -x[0]*x[3] + x[0] + x[3]*x[4] -x[4];
        p[2]           = -x[0]*x[1] -x[0]*x[2] + x[0]*x[3] - 1.5*x[3]*x[4] + 1.5*x[4];
        p[3]           = 2.0*x[1] - 2.0*x[3];
        p[4]           = 2.0*x[2];
        p[5]           = x[3];
}

    
/**
    Endmember fraction of chl
*/
void px_um_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + 0.25*x[1]*x[4] + 1.25*x[1]*x[5] + 1.25*x[2]*x[5] - 0.25*x[3]*x[4] + 1.25*x[3]*x[5] + 2.0*x[3] - 0.25*x[4] - 1.25*x[5];
        p[1]           = 3.0*x[0]*x[1] + 2.0*x[0]*x[2] + x[0]*x[3] - 2.0*x[0] - 1.25*x[1]*x[4] - 2.25*x[1]*x[5] -x[1] - 2.25*x[2]*x[5] -x[2] + 1.25*x[3]*x[4] - 2.25*x[3]*x[5] -x[3] + 1.25*x[4] + 2.25*x[5] + 1.0;
        p[2]           = x[1] -x[3];
        p[3]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] - 0.25*x[1]*x[4] - 1.25*x[1]*x[5] - 1.25*x[2]*x[5] + 0.25*x[3]*x[4] - 1.25*x[3]*x[5] + 0.25*x[4] + 1.25*x[5];
        p[4]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + x[0] + x[1]*x[5] + x[2]*x[5] + x[3]*x[5] -x[5];
        p[5]           = -2.0*x[0]*x[1] -x[0]*x[2] + x[0] + 1.25*x[1]*x[4] + 1.25*x[1]*x[5] + 1.25*x[2]*x[5] - 1.25*x[3]*x[4] + 1.25*x[3]*x[5] - 1.25*x[4] - 1.25*x[5];
        p[6]           = x[2];
}

    
/**
    Endmember fraction of anth
*/
void px_um_anth(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           =-x[0] + x[1]*x[3] - x[1] - 1.5*x[2] - x[3] + 1.0;
        p[1]           = x[1];
        p[2]           =-x[0]*x[1] + x[0] + 2.0*x[1]*x[3] - 2.5*x[2] - 2.0*x[3];
        p[3]           =-x[1]*x[3] + 2.5*x[2] + x[3];
        p[4]           = x[0]*x[1] - 2.0*x[1]*x[3] + 1.5*x[2] + 2.0*x[3];
}

/**
    Endmember fraction of spi
*/
void px_um_spi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0] + x[1] - 1.0;
        p[1]           = 1.0 -x[0];
        p[2]           = 1.0 -x[1];
}

    
/**
    Endmember fraction of opx
*/
void px_um_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] -x[1] -x[2] - 0.5*x[3] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[2] + x[0] - 0.5*x[3];
        p[2]           = x[0]*x[1] + x[0]*x[2] + x[3];
        p[3]           = x[1];
        p[4]           = x[2];
}

    
/**
    Endmember fraction of po
*/
void px_um_po(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 8.0*x[0];
        p[1]           = 1.0 - 8.0*x[0];
}


    
/**
    Endmember fraction of pl4tr
*/
void px_ume_pl4tr(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of amp
*/
void px_ume_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] + x[2] - 0.5*x[3] + x[4] -x[5];
        p[1]           = x[1] -x[2] - 0.5*x[3] + x[5];
        p[2]           = x[3];
        p[3]           = x[2] -x[5];
        p[4]           = x[0]*x[2] + x[0]*x[4] -x[0] + x[1]*x[7] -x[2] -x[4] + x[5]*x[7] - 1.5*x[6] -x[7] + 1.0;
        p[5]           = -x[0]*x[1] + x[0]*x[2] + x[0]*x[4] -x[0]*x[5] + x[0] + 2.0*x[1]*x[7] + 2.0*x[5]*x[7] - 2.5*x[6] - 2.0*x[7];
        p[6]           = -x[0]*x[2] -x[0]*x[4] -x[1]*x[7] -x[5]*x[7] + 2.5*x[6] + x[7];
        p[7]           = x[0]*x[1] -x[0]*x[2] -x[0]*x[4] + x[0]*x[5] - 2.0*x[1]*x[7] - 2.0*x[5]*x[7] + 1.5*x[6] + 2.0*x[7];
        p[8]           = x[5];
}

    
/**
    Endmember fraction of aug
*/
void px_ume_aug(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] + x[3];
        p[1]           = x[0]*x[3] + x[0]*x[4] -x[0] + 0.5*x[3]*x[5] -x[3] + 0.5*x[4]*x[5] -x[4] - 0.5*x[5] + 1.0;
        p[2]           = -x[0]*x[1] -x[0]*x[4] + x[0] + 0.5*x[3]*x[5] + 0.5*x[4]*x[5] - 0.5*x[5];
        p[3]           = -x[2] + x[4];
        p[4]           = x[2];
        p[5]           = x[6];
        p[6]           = x[1] -x[6];
        p[7]           = x[0]*x[1] -x[0]*x[3] -x[3]*x[5] -x[4]*x[5] + x[5];
}


/**
    Endmember fraction of spl
*/
void px_ume_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -1.0/3.0*x[0] -x[2] + 2.0/3.0*x[3] + 1.0/3.0;
        p[1]           = -2.0/3.0*x[0] - 2.0/3.0*x[3] + 2.0/3.0;
        p[2]           = 1.0/3.0*x[0] + 1.0/3.0*x[1]*x[2] - 1.0/3.0*x[1] + 2.0/3.0*x[4] + 2.0/3.0*x[5];
        p[3]           = 2.0/3.0*x[0] + 2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1] - 2.0/3.0*x[4] - 2.0/3.0*x[5];
        p[4]           = -1.0/3.0*x[1]*x[2] + 1.0/3.0*x[1] - 2.0/3.0*x[5];
        p[5]           = -2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1] + 2.0/3.0*x[5];
        p[6]           = x[2];
}

//-----------------------obj for ev------------------- 
//--------------------------------------------------- 

    
/**
    Objective function of fluid
*/
double obj_um_fluid(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_um_fluid(SS_ref_db,x);

    
    sf[0]          = x[0];
    sf[1]          = 1.0 - x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0] + d_em[0]));
    mu[1]          = gb[1] + R*T*rlog((sf[1]));
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_fluid(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ol
*/
double obj_um_ol(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_um_ol(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_2p0)) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_ol(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of br
*/
double obj_um_br(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_um_br(SS_ref_db,x);

    
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]));
    mu[1]          = gb[1] + R*T*rlog((sf[1]));
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_br(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ch
*/
double obj_um_ch(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_um_ch(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    
    double complex cp_0_9p0 = cpow(sf[0], 9.0);
    double complex cp_1_9p0 = cpow(sf[1], 9.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_9p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_9p0)) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_ch(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of atg
*/
double obj_um_atg(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_um_atg(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0]*x[1] + x[0]*x[2] - x[0] - x[1]*x[3] - x[1] - x[2]*x[3] - x[2] + x[3] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[2] + x[0] + x[1]*x[3] + x[2]*x[3] - x[3];
    sf[2]          = x[2];
    sf[3]          = x[1];
    sf[4]          = -x[0] + 0.5*x[1]*x[3] + 0.5*x[2]*x[3] - 0.5*x[3] + 1.0;
    sf[5]          = x[0] - 0.5*x[1]*x[3] - 0.5*x[2]*x[3] + 0.5*x[3];
    sf[6]          = -0.5*x[1] - 0.5*x[2] + 1.0;
    sf[7]          = 0.5*x[1] + 0.5*x[2];
    
    
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_4_2p0*cp_6_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*cp_5_2p0*cp_6_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*cp_4_2p0*cp_6_2p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((4.0*sf[3]*cp_4_2p0*sf[6]*sf[7])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((4.0*sf[2]*cp_4_2p0*sf[6]*sf[7] + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_atg(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of g
*/
double obj_um_g(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_um_g(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_3p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_3p0)) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ta
*/
double obj_um_ta(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_um_ta(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0]*x[3] - x[0] - x[3]*x[4] - x[3] + x[4] + 1.0;
    sf[1]          = -x[0]*x[3] + x[0] + x[3]*x[4] - x[4];
    sf[2]          = x[3];
    sf[3]          = x[0]*x[1] + x[0]*x[2] - x[0] - x[1] - x[2] + 0.5*x[3]*x[4] - 0.5*x[4] + 1.0;
    sf[4]          = -x[0]*x[1] - x[0]*x[2] + x[0] - 0.5*x[3]*x[4] + 0.5*x[4];
    sf[5]          = x[2];
    sf[6]          = x[1];
    sf[7]          = -x[1] - x[2] + x[3] + 1.0;
    sf[8]          = x[1] + x[2] - x[3];
    
    
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_7_2p0 = cpow(sf[7], 2.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_3_2p0*cp_7_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*cp_4_2p0*cp_7_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*cp_4_2p0*cp_7_2p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((16.0*sf[0]*sf[3]*sf[6]*sf[7]*sf[8])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((16.0*sf[0]*sf[3]*sf[5]*sf[7]*sf[8] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[2]*cp_6_2p0*cp_7_2p0)) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_ta(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of chl
*/
double obj_um_chl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_um_chl(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0]*x[1] - x[0]*x[3] - x[0] - x[1]*x[4] - x[1] + x[3]*x[4] + x[3] + x[4] + 1.0;
    sf[1]          = -x[0]*x[1] + x[0]*x[3] + x[0] + x[1]*x[4] - x[3]*x[4] - x[4];
    sf[2]          = x[1] - x[3];
    sf[3]          = -x[0] + 0.25*x[1]*x[4] + 0.25*x[1]*x[5] + 0.25*x[2]*x[5] - 0.25*x[3]*x[4] + 0.25*x[3]*x[5] - 0.25*x[4] - 0.25*x[5] + 1.0;
    sf[4]          = x[0] - 0.25*x[1]*x[4] - 0.25*x[1]*x[5] - 0.25*x[2]*x[5] + 0.25*x[3]*x[4] - 0.25*x[3]*x[5] + 0.25*x[4] + 0.25*x[5];
    sf[5]          = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] - x[0] - x[1]*x[5] - x[1] - x[2]*x[5] - x[2] - x[3]*x[5] - x[3] + x[5] + 1.0;
    sf[6]          = -x[0]*x[1] - x[0]*x[2] - x[0]*x[3] + x[0] + x[1]*x[5] + x[2]*x[5] + x[3]*x[5] - x[5];
    sf[7]          = x[2];
    sf[8]          = x[1] + x[3];
    sf[9]          = -x[1] - 0.5*x[2] + 1.0;
    sf[10]          = x[1] + 0.5*x[2];
    
    
    double complex cp_3_4p0 = cpow(sf[3], 4.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_4_4p0 = cpow(sf[4], 4.0);
    mu[0]          = gb[0] + R*T*rlog((4.0*sf[0]*sf[10]*cp_3_4p0*sf[8]*sf[9])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*cp_3_4p0*sf[5]*cp_9_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_10_2p0*sf[2]*cp_3_4p0*sf[8])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((4.0*sf[10]*sf[1]*cp_4_4p0*sf[8]*sf[9])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*cp_4_4p0*sf[6]*cp_9_2p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[1]*cp_3_4p0*sf[5]*cp_9_2p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((4.0*sf[0]*sf[10]*cp_3_4p0*sf[7]*sf[9] + d_em[6])) + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_chl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of anth
*/
double obj_um_anth(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_um_anth(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] + x[1]*x[3] - 1.5*x[2] - x[3] + 1.0;
    sf[1]          = x[0] - x[1]*x[3] + 1.5*x[2] + x[3];
    sf[2]          = -x[0] + x[2] + 1.0;
    sf[3]          = x[0] - x[2];
    sf[4]          = x[1];
    sf[5]          = x[0]*x[1] - x[0] - x[1]*x[3] - x[1] + x[3] + 1.0;
    sf[6]          = -x[0]*x[1] + x[0] + x[1]*x[3] - x[3];
    sf[7]          = 0.5*x[1];
    sf[8]          = 1.0 - 0.5*x[1];
    
    
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    double complex cp_3_3p0 = cpow(sf[3], 3.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cs_7 = csqrt(sf[7]);
    double complex cs_8 = csqrt(sf[8]);
    mu[0]          = gb[0] + R*T*rlog((cp_0_2p0*cp_2_3p0*cp_5_2p0*sf[8])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*cp_0_2p0*cp_2_3p0*cp_4_2p0*cs_7*cs_8)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_1_2p0*cp_3_3p0*cp_6_2p0*sf[8])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_1_2p0*cp_2_3p0*cp_6_2p0*sf[8])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cp_1_2p0*cp_3_3p0*cp_5_2p0*sf[8])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_anth(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}   
    
/**
    Objective function of spi
*/
double obj_um_spi(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_um_spi(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[1];
    sf[1]          = 1.0 - x[1];
    sf[2]          = 1.0 - x[0];
    sf[3]          = x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[3])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*sf[2])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[3] + d_em[2])) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_spi(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of opx
*/
double obj_um_opx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_um_opx(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0]*x[1] + x[0]*x[2] - x[0] - x[1] - x[2] + 0.5*x[3] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[2] + x[0] - 0.5*x[3];
    sf[2]          = x[2];
    sf[3]          = x[1];
    sf[4]          = -x[0] - 0.5*x[3] + 1.0;
    sf[5]          = x[0] + 0.5*x[3];
    sf[6]          = 0.5*x[1] + 0.5*x[2];
    sf[7]          = -0.5*x[1] - 0.5*x[2] + 1.0;
    
    
    double complex cp_6_0p25 = cpow(sf[6], 0.25);
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cs_7 = csqrt(sf[7]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4]*cs_7)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[5]*cs_7)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[5]*cs_7)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((1.4142*sf[3]*sf[4]*cp_6_0p25*cp_7_0p25)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*sf[2]*sf[4]*cp_6_0p25*cp_7_0p25 + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of po
*/
double obj_um_po(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_um_po(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    double complex cp_0_0p875 = cpow(sf[0], 0.875);
    double complex cp_1_0p125 = cpow(sf[1], 0.125);
    mu[0]          = gb[0] + R*T*rlog((1.4576*cp_0_0p875*cp_1_0p125)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0])) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_um_po(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

 
/**
    Objective function of pl4tr
*/
double obj_ume_pl4tr(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ume_pl4tr(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
    
    sf[0]          = 1.0 - x[0];
    sf[1]          =x[0];
    sf[2]          = 0.25*x[0] + 0.25;
    sf[3]          = 0.75 - 0.25*x[0];
    
    
    double complex cp_2_0p25 = cpow(sf[2], 0.25);
    double complex cp_3_0p75 = cpow(sf[3], 0.75);
    double complex cs_2 = csqrt(sf[2]);
    double complex cs_3 = csqrt(sf[3]);
    mu[0]          = gb[0] + R*T*rlog((1.7547999999999999*sf[0]*cp_2_0p25*cp_3_0p75 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[1]*cs_2*cs_3 + d_em[1])) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ume_pl4tr(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of amp
*/
double obj_ume_amp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ume_amp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[3];
    sf[1]          =x[3];
    sf[2]          = -x[0] +x[6] + 1.0;
    sf[3]          =x[0] - x[6];
    sf[4]          =x[0]*x[1] +x[0]*x[5] - x[0] - x[1]*x[7] - x[1] - x[5]*x[7] - x[5] +x[7] + 1.0;
    sf[5]          = -x[0]*x[1] - x[0]*x[5] +x[0] +x[1]*x[7] +x[5]*x[7] - x[7];
    sf[6]          =x[1];
    sf[7]          =x[5];
    sf[8]          =x[4];
    sf[9]          =x[0]*x[2] +x[0]*x[4] - x[0] +x[1]*x[7] - x[2] - x[4] +x[5]*x[7] - 1.5*x[6] - x[7] + 1.0;
    sf[10]          = -x[0]*x[2] - x[0]*x[4] +x[0] - x[1]*x[7] - x[5]*x[7] + 1.5*x[6] +x[7];
    sf[11]          =x[2];
    sf[12]          = -0.5*x[1] + 0.5*x[2] - 0.25*x[3] - 0.5*x[5] + 1.0;
    sf[13]          = 0.5*x[1] - 0.5*x[2] + 0.25*x[3] + 0.5*x[5];
    
    
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_3_3p0 = cpow(sf[3], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_7_2p0 = cpow(sf[7], 2.0);
    double complex cs_12 = csqrt(sf[12]);
    double complex cs_13 = csqrt(sf[13]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[12]*cp_2_3p0*cp_4_2p0*cp_8_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[0]*cs_12*cs_13*cp_2_3p0*cp_6_2p0*cp_8_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((8.0*cs_12*cs_13*sf[1]*cp_2_3p0*sf[4]*sf[6]*cp_8_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cp_11_2p0*sf[12]*cp_2_3p0*cp_6_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*sf[12]*cp_2_3p0*cp_4_2p0*cp_9_2p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[0]*cp_10_2p0*sf[12]*cp_3_3p0*cp_5_2p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*cp_10_2p0*sf[12]*cp_2_3p0*cp_5_2p0)) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_10_2p0*sf[12]*cp_3_3p0*cp_4_2p0)) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cp_11_2p0*sf[12]*cp_2_3p0*cp_7_2p0 + d_em[8])) + mu_Gex[8];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ume_amp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of aug
*/
double obj_ume_aug(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ume_aug(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] +x[0]*x[4] - x[0] - x[1] - 0.5*x[3]*x[5] - 0.5*x[4]*x[5] - x[4] + 0.5*x[5] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[4] +x[0] + 0.5*x[3]*x[5] + 0.5*x[4]*x[5] - 0.5*x[5];
    sf[2]          =x[1] - x[2] +x[4];
    sf[3]          =x[2];
    sf[4]          =x[0]*x[3] +x[0]*x[4] - x[0] + 0.5*x[3]*x[5] - x[3] + 0.5*x[4]*x[5] - x[4] - 0.5*x[5] + 1.0;
    sf[5]          = -x[0]*x[3] - x[0]*x[4] +x[0] - 0.5*x[3]*x[5] - 0.5*x[4]*x[5] + 0.5*x[5];
    sf[6]          =x[3];
    sf[7]          =x[4];
    sf[8]          = -0.5*x[1] + 0.5*x[6] + 1.0;
    sf[9]          = 0.5*x[1] - 0.5*x[6];
    sf[10]          = -0.5*x[1] - 0.5*x[6] + 1.0;
    sf[11]          = 0.5*x[1] + 0.5*x[6];
    
    
    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cp_8_0p25 = cpow(sf[8], 0.25);
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cp_10_0p125 = cpow(sf[10], 0.125);
    double complex cp_11_0p125 = cpow(sf[11], 0.125);
    double complex cp_8_0p125 = cpow(sf[8], 0.125);
    double complex cp_9_0p125 = cpow(sf[9], 0.125);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_10_0p25*sf[6]*cp_8_0p25 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*cp_10_0p25*sf[4]*cp_8_0p25)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_10_0p25*sf[1]*sf[5]*cp_8_0p25)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_10_0p25*sf[2]*sf[7]*cp_8_0p25 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cp_10_0p25*sf[3]*sf[7]*cp_8_0p25 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((cp_11_0p25*sf[2]*sf[6]*cp_8_0p25 + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((1.4142*cp_10_0p125*cp_11_0p125*sf[2]*sf[6]*cp_8_0p125*cp_9_0p125 + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_10_0p25*sf[5]*cp_8_0p25)) + mu_Gex[7];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ume_aug(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}


/**
    Objective function of spl
*/
double obj_ume_spl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ume_spl(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -1.0/3.0*x[0] + 2.0/3.0*x[3] + 1.0/3.0;
    sf[1]          = 1.0/3.0*x[0] + 2.0/3.0*x[4];
    sf[2]          = 2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1] - 2.0/3.0*x[3] - 2.0/3.0*x[4] - 2.0/3.0*x[5] + 2.0/3.0;
    sf[3]          = -2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1] + 2.0/3.0*x[5];
    sf[4]          = -1.0/3.0*x[0] - 1.0/3.0*x[3] + 1.0/3.0;
    sf[5]          = 1.0/3.0*x[0] - 1.0/3.0*x[4];
    sf[6]          = 2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1] - x[2] + 1.0/3.0*x[3] + 1.0/3.0*x[4] + 1.0/3.0*x[5] + 2.0/3.0;
    sf[7]          = -2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1] - 1.0/3.0*x[5];
    sf[8]          =x[2];
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[6])) + mu_Gex[0];
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_7 = csqrt(sf[7]);
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[2]*cs_4*cs_6)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[6])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((2.0*sf[2]*cs_5*cs_6)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[1]*sf[7] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.0*sf[3]*cs_5*cs_7 + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*sf[8] + d_em[6])) + mu_Gex[6];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ume_spl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

//-----------------------p2x for ev------------------- 
//--------------------------------------------------- 

/**
    Endmember to xeos for fluid
*/
void p2x_um_fluid(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[0];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ol
*/
void p2x_um_ol(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}


/**
    Endmember to xeos for br
*/
void p2x_um_br(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ch
*/
void p2x_um_ch(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for atg
*/
void p2x_um_atg(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = (3.0*d->p[1] + d->p[2])/(d->p[0] + d->p[1] + d->p[2] + 2.0);
    d->iguess[1]  = d->p[3];
    d->iguess[2]  = d->p[4];
    d->iguess[3]  = d->iguess[0] - (d->p[1]+d->p[2])/(d->p[1]+d->p[2]+d->p[0]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for g
*/
void p2x_um_g(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ta
*/
void p2x_um_ta(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = (3*d->p[1]+2*d->p[2])/(1+2*(d->p[0]+d->p[1]+d->p[2])+d->p[3]+d->p[4]-d->p[5]);
    d->iguess[1]  = d->p[5]+0.5*d->p[3];
    d->iguess[2]  = 0.5*d->p[4];
    d->iguess[3]  = d->p[5];
    d->iguess[4]  = d->iguess[0]-d->p[1]/(1-d->p[5]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for chl
*/
void p2x_um_chl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]   = d->p[6];
    d->iguess[3] = d->p[0]/2.0 + d->p[3]/2.0;
    d->iguess[1]   = d->p[2] + d->iguess[3];
    d->iguess[0]  = (5.0*(d->p[3] + d->p[4]) + d->p[5])/(5.0 + d->p[1] - d->p[2] + d->p[4] + d->p[5]);
    d->iguess[5] = d->iguess[0] - d->p[4]/(d->p[1] + d->p[4] + d->p[5]);
    d->iguess[4] = d->iguess[0] - (d->p[3] + d->p[5])/(1 - d->p[2]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}


/**
    Endmember to xeos for anth
*/
void p2x_um_anth(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1] = d->p[1];
    d->iguess[0] = (2.0*(1.0-d->p[0]-d->p[1])+5.0*d->p[2]+2.0*d->p[3]+3.0*d->p[4])/(7.0-2.0*(d->p[1]));
    d->iguess[2] = d->iguess[0] - d->p[2] -d->p[4];
    d->iguess[3] = (d->p[3] - d->p[4] - d->iguess[2] + d->iguess[0]*d->iguess[1])/(d->iguess[1] - 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}



/**
    Endmember to xeos for spi
*/
void p2x_um_spi(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]  = d->p[0]+d->p[1];
    d->iguess[0]  = d->iguess[1] - d->p[1] + d->p[2];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for opx
*/
void p2x_um_opx(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = (2*d->p[1]+d->p[2])/(2-d->p[3]-d->p[4]);
    d->iguess[1]  = d->p[3];
    d->iguess[2]  = d->p[4];
    d->iguess[3]  = 2*(d->p[1]+d->p[2]-d->iguess[0]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for po
*/
void p2x_um_po(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = (1.0-d->p[1])/8.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for fsp_mp
*/
void p2x_ume_pl4tr(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
/**
    Endmember to xeos for amp
*/
void p2x_ume_amp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[5]   = d->p[8];
    d->iguess[2]   = d->iguess[5] + d->p[3];
    d->iguess[3]   = d->p[2];
    d->iguess[4]   = d->iguess[3] + d->p[0] + d->p[1];
    d->iguess[1]   = -0.5*d->iguess[3] + d->iguess[4] -d->iguess[5] -d->p[0] + d->iguess[2];
    d->iguess[0]   = 0.142857142857143*(5.0*d->iguess[4] + 5.0*d->p[4] - 2.0*d->p[5] + d->p[6] + 5.0*d->iguess[2] - 5.0)/(0.285714285714286*d->iguess[4] + 0.285714285714286*d->iguess[5] + 0.285714285714286*d->iguess[1] + 0.285714285714286*d->iguess[2] - 1);
    d->iguess[6]   = -0.4*d->iguess[4]*d->iguess[0] + 2.0*d->iguess[4] - 0.4*d->iguess[5]*d->iguess[0] + 2.0*d->p[4] - 0.4*d->p[5] + 1.2*d->p[6] - 0.4*d->iguess[0]*d->iguess[1] - 0.4*d->iguess[0]*d->iguess[2] + 2.4*d->iguess[0] + 2.0*d->iguess[2] - 2.0;
    d->iguess[7]   = 0.5*(-2.0*d->iguess[4]*d->iguess[0] + 5.0*d->iguess[4] + 5.0*d->p[4] + 3.0*d->p[6] - 2.0*d->iguess[0]*d->iguess[2] + 5.0*d->iguess[0] + 5.0*d->iguess[2] - 5.0)/(d->iguess[5] + d->iguess[1] - 1);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
/**
    Endmember to xeos for aug
*/
void p2x_ume_aug(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[6]   = d->p[5];
    d->iguess[1]   = d->p[6] + d->iguess[6];
    d->iguess[2]   = d->p[4];
    d->iguess[4]   = d->iguess[2] + d->p[3];
    d->iguess[3]   = d->p[0] + d->iguess[1];
    d->iguess[0]   = (2.0*d->iguess[4] + 2.0*d->p[1] + d->p[7] + 2.0*d->iguess[3] - 2.0)/(2.0*d->iguess[4] + d->iguess[1] + d->iguess[3] - 2.0);
    d->iguess[5]   = (4.0*d->iguess[4]*d->p[1] + 4.0*d->iguess[4]*d->p[2] + 2.0*d->iguess[4]*d->p[7] + 4.0*d->iguess[4]*d->iguess[1] + 4.0*d->iguess[4]*d->iguess[3] - 8.0*d->iguess[4] + 4.0*d->iguess[4]*d->iguess[4] + 4.0*d->p[1]*d->iguess[1] - 4.0*d->p[1] + 2.0*d->p[2]*d->iguess[1] + 2.0*d->p[2]*d->iguess[3] - 4.0*d->p[2] + 2.0*d->p[7]*d->iguess[1] - 2.0*d->p[7] + 4.0*d->iguess[1]*d->iguess[3] - 4.0*d->iguess[1] - 4.0*d->iguess[3] + 4.0)/(d->iguess[4]*d->iguess[1] + 3.0*d->iguess[4]*d->iguess[3] - 4.0*d->iguess[4] + 2.0*d->iguess[4]*d->iguess[4] + d->iguess[1]*d->iguess[3] -d->iguess[1] - 3.0*d->iguess[3] + d->iguess[3]*d->iguess[3] + 2.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for spl
*/
void p2x_ume_spl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[6];
    d->iguess[0]  = 1.0 - d->p[0] - d->p[1] - d->p[6];
    d->iguess[3]  = d->p[0] - 0.5*d->p[1] + d->p[6];
    d->iguess[1]  = (d->p[4] + d->p[5])/(1.0 - d->p[6]);
    d->iguess[5]  = 0.5*d->p[5] - d->p[4];
    d->iguess[4]  = 1.5*d->p[2] + 1.5*d->p[4] - 0.5*d->iguess[0];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}


/**************************************************************************************/
/**************************************************************************************/
/*********************METAPELITE DATABASE (White et al., 2014)*************************/
/**************************************************************************************/
/**************************************************************************************/
/**
    Update dpdx matrix of liq_mp
*/
void dpdx_mp_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 1.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 0.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = x[2];      dp_dx[1][2] = x[1];      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0 - x[2];      dp_dx[2][2] = -x[1];      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      
    dp_dx[4][0] = -1.0;      dp_dx[4][1] = -1.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = -1.0;      dp_dx[4][4] = -1.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = -1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 1.0 - x[5];      dp_dx[5][5] = -x[4];      dp_dx[5][6] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = x[5];      dp_dx[6][5] = x[4];      dp_dx[6][6] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 1.0;      
}


/**
    Update dpdx matrix of fsp_mp
*/
void dpdx_mp_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      
}


/**
    Update dpdx matrix of bi_mp
*/
void dpdx_mp_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[3] + 3.0*x[1] + x[4] + x[2] - 1.0;      dp_dx[0][1] = 3.0*x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = x[0] - 1.0;      dp_dx[0][4] = x[0] - 1.0;      dp_dx[0][5] = -2.0/3.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = -1.0/3.0;      
    dp_dx[2][0] = -x[3] - 3.0*x[1] - x[4] - x[2];      dp_dx[2][1] = -3.0*x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = -x[0];      dp_dx[2][4] = -x[0];      dp_dx[2][5] = 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      dp_dx[4][5] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 1.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 1.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      
}



/**
    Update dpdx matrix of g_mp
*/
void dpdx_mp_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = -1.0;      
    dp_dx[1][0] = -x[2] - x[1] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 1.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.0;      
}



/**
    Update dpdx matrix of ep_mp
*/
void dpdx_mp_ep(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 2.0;      
    dp_dx[2][0] = 1.0;      dp_dx[2][1] = -1.0;      
}

/**
    Update dpdx matrix of ma_mp
*/
void dpdx_mp_ma(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = -1.0;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 1.0 - x[1];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}

/**
    Update dpdx matrix of mu_mp
*/
void dpdx_mp_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = -1.0;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 1.0 - x[1];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}

/**
    Update dpdx matrix of opx_mp
*/
void dpdx_mp_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[4] + x[1] - 1.0;      dp_dx[0][1] = 0.5*x[5] + x[0] - 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = 0.5*x[5] + x[0] - 1.0;      dp_dx[0][5] = 0.5*x[4] + 0.5*x[1] - 0.5;      
    dp_dx[1][0] = -x[3] - x[1] - x[2] + 1.0;      dp_dx[1][1] = 0.5*x[5] - x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = -x[0];      dp_dx[1][4] = 0.5*x[5];      dp_dx[1][5] = 0.5*x[4] + 0.5*x[1] - 0.5;      
    dp_dx[2][0] = -x[4] + x[3] + x[2];      dp_dx[2][1] = -x[5];      dp_dx[2][2] = x[0];      dp_dx[2][3] = x[0];      dp_dx[2][4] = -x[5] - x[0];      dp_dx[2][5] = -x[4] - x[1] + 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 1.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 1.0;      dp_dx[6][5] = 0.0;      
}

/**
    Update dpdx matrix of sa_mp
*/
void dpdx_mp_sa(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -0.25;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = -x[2] - x[1] + 1.0;      dp_dx[2][1] = -x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = -0.75;      
    dp_dx[3][0] = x[2] + x[1];      dp_dx[3][1] = x[0];      dp_dx[3][2] = x[0];      dp_dx[3][3] = 1.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.0;      dp_dx[4][3] = 0.0;      
}

/**
    Update dpdx matrix of cd
*/
void dpdx_mp_cd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = -1.0;      
    dp_dx[1][0] = 1.0 -x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.00;      dp_dx[3][2] = 0.0;      
}

/**
    Update dpdx matrix of st_mp
*/
void dpdx_mp_st(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -4.0/3.0;      
    dp_dx[1][0] = 1.0 - x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 4.0/3.0;      
}

/**
    Update dpdx matrix of chl_mp
*/
void dpdx_mp_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -x[2] + x[3] - x[4] - x[1];      dp_dx[0][1] = 0.25*x[5] + 1.25*x[6] - x[0];      dp_dx[0][2] = 1.25*x[6] - x[0];      dp_dx[0][3] = 0.25*x[5] + x[0] - 1.0;      dp_dx[0][4] = -0.25*x[5] + 1.25*x[6] - x[0] + 2.0;      dp_dx[0][5] = 0.25*x[3] - 0.25*x[4] + 0.25*x[1] - 0.25;      dp_dx[0][6] = 1.25*x[2] + 1.25*x[4] + 1.25*x[1] - 1.25;      
    dp_dx[1][0] = 2.0*x[2] + x[4] + 3.0*x[1] - 2.0;      dp_dx[1][1] = -1.25*x[5] - 2.25*x[6] + 3.0*x[0] - 1.0;      dp_dx[1][2] = -2.25*x[6] + 2.0*x[0] - 1.0;      dp_dx[1][3] = -1.25*x[5];      dp_dx[1][4] = 1.25*x[5] - 2.25*x[6] + x[0] - 1.0;      dp_dx[1][5] = -1.25*x[3] + 1.25*x[4] - 1.25*x[1] + 1.25;      dp_dx[1][6] = -2.25*x[2] - 2.25*x[4] - 2.25*x[1] + 2.25;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = -1.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      
    dp_dx[3][0] = x[2] - x[3] + x[4] + x[1];      dp_dx[3][1] = -0.25*x[5] - 1.25*x[6] + x[0];      dp_dx[3][2] = -1.25*x[6] + x[0];      dp_dx[3][3] = -0.25*x[5] - x[0];      dp_dx[3][4] = 0.25*x[5] - 1.25*x[6] + x[0];      dp_dx[3][5] = -0.25*x[3] + 0.25*x[4] - 0.25*x[1] + 0.25;      dp_dx[3][6] = -1.25*x[2] - 1.25*x[4] - 1.25*x[1] + 1.25;      
    dp_dx[4][0] = -x[2] - x[4] - x[1] + 1.0;      dp_dx[4][1] = x[6] - x[0];      dp_dx[4][2] = x[6] - x[0];      dp_dx[4][3] = 0.0;      dp_dx[4][4] = x[6] - x[0];      dp_dx[4][5] = 0.0;      dp_dx[4][6] = x[2] + x[4] + x[1] - 1.0;      
    dp_dx[5][0] = -x[2] - 2.0*x[1] + 1.0;      dp_dx[5][1] = 1.25*x[5] + 1.25*x[6] - 2.0*x[0];      dp_dx[5][2] = 1.25*x[6] - x[0];      dp_dx[5][3] = 1.25*x[5];      dp_dx[5][4] = -1.25*x[5] + 1.25*x[6];      dp_dx[5][5] = 1.25*x[3] - 1.25*x[4] + 1.25*x[1] - 1.25;      dp_dx[5][6] = 1.25*x[2] + 1.25*x[4] + 1.25*x[1] - 1.25;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 1.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      
}
/**
    Update dpdx matrix of ctd_mp
*/
void dpdx_mp_ctd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = -1.0;      
    dp_dx[1][0] = 1.0 - x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      
}

/**
    Update dpdx matrix of sp_mp
*/
void dpdx_mp_sp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + 1.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = x[0] - 1.0;      
    dp_dx[1][0] = -x[2] - 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 1.0 - x[0];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = -1.0;      dp_dx[2][2] = -1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      
}

/**
    Update dpdx matrix of ilm
*/
void dpdx_mp_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = -1.00;      
    dp_dx[2][0] = -1.00;      dp_dx[2][1] = 0.0;      
}


/**
    Update dpdx matrix of ilmm_mp
*/
void dpdx_mp_ilmm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 1.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = -1.0;      dp_dx[1][2] = -1.0;      dp_dx[1][3] = -1.0;      
    dp_dx[2][0] = -1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.0;      dp_dx[4][3] = 0.0;      
}

/**
    Update dpdx matrix of mt_mp
*/
void dpdx_mp_mt(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -2.0;      dp_dx[0][1] = 3.0;      
    dp_dx[1][0] = 3.0;      dp_dx[1][1] = -3.0;      
    dp_dx[2][0] = -1.0;      dp_dx[2][1] = 0.0;      
}

/**
    Endmember fraction of liq_mp
*/
void px_mp_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0];
        p[1]           = x[1]*x[2];
        p[2]           = x[1]*(1.0 - x[2]);
        p[3]           = x[3];
        p[4]           = -x[3] - x[1] - x[6] - x[4] - x[0] + 1.0;
        p[5]           = x[4]*(1.0 - x[5]);
        p[6]           = x[4]*x[5];
        p[7]           = x[6];
}
    
/**
    Endmember fraction of fsp_mp
*/
void px_mp_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] - x[1] + 1.0;
        p[1]           = x[0];
        p[2]           = x[1];
}
/**
    Endmember fraction of bi_mp
*/
void px_mp_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[3]*x[0] - x[3] + 3.0*x[1]*x[0] - x[1] - 2.0/3.0*x[5] + x[4]*x[0] - x[4] + x[0]*x[2] - x[0] - x[2] + 1.0;
        p[1]           = -1.0/3.0*x[5] + x[0];
        p[2]           = -x[3]*x[0] - 3.0*x[1]*x[0] + x[5] - x[4]*x[0] - x[0]*x[2];
        p[3]           = x[2];
        p[4]           = x[4];
        p[5]           = x[3];
        p[6]           = x[1];
}
    
/**
    Endmember fraction of g_mp
*/
void px_mp_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[3] + x[2]*x[0] - x[2] + x[0]*x[1] - x[0] - x[1] + 1.0;
        p[1]           = -x[2]*x[0] - x[0]*x[1] + x[0];
        p[2]           = x[2];
        p[3]           = x[1];
        p[4]           = x[3];
}

/**
    Endmember fraction of ep_mp
*/
void px_mp_ep(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] - x[1] + 1.0;
        p[1]           = 2.0*x[1];
        p[2]           = x[0] - x[1];
}
    
/**
    Endmember fraction of ma_mp
*/
void px_mp_ma(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[4] - x[2] - x[3] + x[1];
        p[1]           = x[0]*x[1] - x[0] - x[1] + 1.0;
        p[2]           = -x[0]*x[1] + x[0];
        p[3]           = x[3];
        p[4]           = x[4];
        p[5]           = x[2];
}
    
/**
    Endmember fraction of mu_mp
*/
void px_mp_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[4] - x[2] - x[3] + x[1];
        p[1]           = x[0]*x[1] - x[0] - x[1] + 1.0;
        p[2]           = -x[0]*x[1] + x[0];
        p[3]           = x[3];
        p[4]           = x[4];
        p[5]           = x[2];
}
    
/**
    Endmember fraction of opx_mp
*/
void px_mp_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 0.5*x[4]*x[5] + x[4]*x[0] - x[4] - x[3] + 0.5*x[1]*x[5] + x[1]*x[0] - x[1] - 0.5*x[5] - x[0] - x[2] + 1.0;
        p[1]           = 0.5*x[4]*x[5] - x[3]*x[0] + 0.5*x[1]*x[5] - x[1]*x[0] - 0.5*x[5] - x[0]*x[2] + x[0];
        p[2]           = -x[4]*x[5] - x[4]*x[0] + x[3]*x[0] - x[1]*x[5] + x[5] + x[0]*x[2];
        p[3]           = x[2];
        p[4]           = x[3];
        p[5]           = x[1];
        p[6]           = x[4];
}
    
/**
    Endmember fraction of sa_mp
*/
void px_mp_sa(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[2] - 0.25*x[3] - x[0] - x[1] + 1.0;
        p[1]           = x[1];
        p[2]           = -x[2]*x[0] - 0.75*x[3] - x[0]*x[1] + x[0];
        p[3]           = x[2]*x[0] + x[3] + x[0]*x[1];
        p[4]           = x[2];
}
    
/**
    Endmember fraction of cd
*/
void px_mp_cd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] -x[0] -x[1] -x[2] + 1.0;
        p[1]           = -x[0]*x[1] + x[0];
        p[2]           = x[2];
        p[3]           = x[1];
}

    
/**
    Endmember fraction of st_mp
*/
void px_mp_st(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[2] + x[1]*x[0] - x[1] - 4.0/3.0*x[3] - x[0] + 1.0;
        p[1]           = -x[1]*x[0] + x[0];
        p[2]           = x[1];
        p[3]           = x[2];
        p[4]           = 4.0/3.0*x[3];
}

/**
    Endmember fraction of chl_mp
*/
void px_mp_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.25*x[2]*x[6] - x[2]*x[0] + 0.25*x[3]*x[5] + x[3]*x[0] - x[3] - 0.25*x[5]*x[4] + 0.25*x[5]*x[1] - 0.25*x[5] + 1.25*x[6]*x[4] + 1.25*x[6]*x[1] - 1.25*x[6] - x[4]*x[0] + 2.0*x[4] - x[0]*x[1];
        p[1]           = -2.25*x[2]*x[6] + 2.0*x[2]*x[0] - x[2] - 1.25*x[3]*x[5] + 1.25*x[5]*x[4] - 1.25*x[5]*x[1] + 1.25*x[5] - 2.25*x[6]*x[4] - 2.25*x[6]*x[1] + 2.25*x[6] + x[4]*x[0] - x[4] + 3.0*x[0]*x[1] - 2.0*x[0] - x[1] + 1.0;
        p[2]           = -x[4] + x[1];
        p[3]           = -1.25*x[2]*x[6] + x[2]*x[0] - 0.25*x[3]*x[5] - x[3]*x[0] + 0.25*x[5]*x[4] - 0.25*x[5]*x[1] + 0.25*x[5] - 1.25*x[6]*x[4] - 1.25*x[6]*x[1] + 1.25*x[6] + x[4]*x[0] + x[0]*x[1];
        p[4]           = x[2]*x[6] - x[2]*x[0] + x[6]*x[4] + x[6]*x[1] - x[6] - x[4]*x[0] - x[0]*x[1] + x[0];
        p[5]           = 1.25*x[2]*x[6] - x[2]*x[0] + 1.25*x[3]*x[5] - 1.25*x[5]*x[4] + 1.25*x[5]*x[1] - 1.25*x[5] + 1.25*x[6]*x[4] + 1.25*x[6]*x[1] - 1.25*x[6] - 2.0*x[0]*x[1] + x[0];
        p[6]           = x[2];
        p[7]           = x[3];
}
     
/**
    Endmember fraction of ctd_mp
*/
void px_mp_ctd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[2] + x[1]*x[0] - x[1] - x[0] + 1.0;
        p[1]           = -x[1]*x[0] + x[0];
        p[2]           = x[1];
        p[3]           = x[2];
}

/**
    Endmember fraction of sp_mp
*/
void px_mp_sp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1] + (x[0] - 1.0)*(x[2] + 1.0);
        p[1]           = (1.0 - x[0])*(x[2] + 1.0);
        p[2]           = -x[1] - x[2] + 1.0;
        p[3]           = x[2];
}

/**
    Endmember fraction of ilm
*/
void px_mp_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = x[0] -x[1];
        p[2]           = 1.0 -x[0];
}
 
/**
    Endmember fraction of ilmm_mp
*/
void px_mp_ilmm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[3];
        p[1]           = -x[1] + x[0] - x[2] - x[3];
        p[2]           = 1.0 - x[0];
        p[3]           = x[1];
        p[4]           = x[2];
}
    
/**
    Endmember fraction of mt_mp
*/
void px_mp_mt(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 3.0*x[1] - 2.0*x[0];
        p[1]           = -3.0*x[1] + 3.0*x[0];
        p[2]           = 1.0 - x[0];
}


/**
    Objective function of liq_mp
*/
double obj_mp_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_liq(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[6];
    sf[1]          = x[0];
    sf[2]          = x[1]*x[2];
    sf[3]          = x[1]*(1.0 - x[2]);
    sf[4]          = x[3];
    sf[5]          = -x[3] - x[1] - x[6] - x[4] - x[0] + 1.0;
    sf[6]          = x[4];
    sf[7]          = x[5];
    sf[8]          = 1.0 - x[5];
    sf[9]          = x[6];
    
    
    mu[0]          = R*T*rlog((sf[0]*sf[1])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[0]*sf[2] + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[0]*sf[3] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((sf[0]*sf[4] + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[0]*sf[5])) + gb[4] + mu_Gex[4];
    double complex cp_8_5p0 = cpow(sf[8], 5.0);
    double complex cp_7_5p0 = cpow(sf[7], 5.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    mu[5]          = R*T*rlog((sf[0]*sf[6]*cp_8_5p0)) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((sf[0]*sf[6]*cp_7_5p0)) + gb[6] + mu_Gex[6];
    mu[7]          = R*T*rlog((cp_9_2p0 + d_em[7])) + gb[7] + mu_Gex[7];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_liq(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of fsp_mp
*/
double obj_mp_fsp(unsigned n, const double *x, double *grad, void *SS_ref_db){

	SS_ref *d  = (SS_ref *) SS_ref_db;

	int n_em   = d->n_em;
	double P   = d->P;
	double T   = d->T;
	double R   = d->R;

	double *gb     = d->gb_lvl;
	double *mat_phi= d->mat_phi;
	double *mu_Gex = d->mu_Gex;
	double *sf     = d->sf;
	double *mu     = d->mu;
	double *d_em   = d->d_em;

	px_mp_fsp(SS_ref_db,x);

	d->sum_v = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->sum_v += d->p[i]*d->v[i];
	}
	for (int i = 0; i < d->n_em; i++){
		d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
	}

    mu_Gex_asym_n2(d, mu_Gex);
	
    sf[0]           = -x[0] - x[1] + 1.0;
    sf[1]           = x[0];
    sf[2]           = x[1];
    sf[3]           = 0.25*x[0] + 0.25;
    sf[4]           = 0.75 - 0.25*x[0];

	mu[0]          = R*T*rlog((1.7548*sf[0]*cpow(sf[3], 0.25)*cpow(sf[4], 0.75) + d_em[0])) 	+ gb[0] + mu_Gex[0];
	mu[1]          = R*T*rlog((2.0*sf[1]*csqrt(sf[3])*csqrt(sf[4]) + d_em[1])) 		+ gb[1] + mu_Gex[1];
	mu[2]          = R*T*rlog((1.7548*sf[2]*cpow(sf[3], 0.25)*cpow(sf[4], 0.75) + d_em[2])) 	+ gb[2] + mu_Gex[2];

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

	for (int k = 0; k < n_em; k++){
		d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
	}

	if (grad){
	double *dfx    = d->dfx;
	double **dp_dx = d->dp_dx;
		dpdx_mp_fsp(SS_ref_db,x);
		for (int i = 0; i < (d->n_xeos); i++){
		   dfx[i] = 0.0;
		   for (int j = 0; j < n_em; j++){
			   dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
			   dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
		   }
		   grad[i] = creal(dfx[i]);
		}
	}

	return d->df;
}

/**
    Objective function of bi_mp
*/
double obj_mp_bi(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_bi(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[3]*x[0] - x[3] + 3.0*x[1]*x[0] - x[1] - 2./3.*x[5] + x[4]*x[0] - x[4] + x[0]*x[2] - x[0] - x[2] + 1.0;
    sf[1]          = x[1];
    sf[2]          = -x[3]*x[0] - 3.0*x[1]*x[0] + 2./3.*x[5] - x[4]*x[0] - x[0]*x[2] + x[0];
    sf[3]          = x[3];
    sf[4]          = x[4];
    sf[5]          = x[2];
    sf[6]          = -x[1] + 1./3.*x[5] - x[0] + 1.0;
    sf[7]          = x[1];
    sf[8]          = -1./3.*x[5] + x[0];
    sf[9]          = -0.5*x[3] - 0.5*x[2] + 0.5;
    sf[10]          = 0.5*x[3] + 0.5*x[2] + 0.5;
    sf[11]          = 1.0 - x[4];
    sf[12]          = x[4];
    
    
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_12_2p0 = cpow(sf[12], 2.0);
    double complex cp_7_2p0 = cpow(sf[7], 2.0);
    mu[0]          = R*T*rlog((4.0*sf[10]*cp_6_2p0*sf[0]*cp_11_2p0*sf[9])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((4.0*sf[10]*cp_8_2p0*sf[2]*cp_11_2p0*sf[9] + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((4.0*sf[10]*sf[2]*cp_6_2p0*cp_11_2p0*sf[9] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((sf[5]*cp_10_2p0*cp_6_2p0*cp_11_2p0)) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((4.0*sf[10]*cp_6_2p0*cp_12_2p0*sf[9]*sf[4] + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((cp_10_2p0*sf[3]*cp_6_2p0*cp_11_2p0 + d_em[5])) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((4.0*sf[10]*cp_7_2p0*sf[1]*cp_11_2p0*sf[9] + d_em[6])) + gb[6] + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_bi(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    

/**
    Objective function of g_mp
*/
double obj_mp_g(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_g(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[2]*x[0] - x[2] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[2]*x[0] - x[0]*x[1] + x[0];
    sf[2]          = x[2];
    sf[3]          = x[1];
    sf[4]          = 1.0 - x[3];
    sf[5]          = x[3];
    
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_3_3p0 = cpow(sf[3], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    mu[0]          = R*T*rlog((cp_4_2p0*cp_0_3p0)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((cp_4_2p0*cp_1_3p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((cp_4_2p0*cp_2_3p0 + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_4_2p0*cp_3_3p0 + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((cp_5_2p0*cp_0_3p0 + d_em[4])) + gb[4] + mu_Gex[4];
    

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;
	
    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ep_mp
*/
double obj_mp_ep(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_ep(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0] - x[1];
    sf[1]          = -x[0] + x[1] + 1.0;
    sf[2]          = x[0] + x[1];
    sf[3]          = -x[0] - x[1] + 1.0;
    
    
    mu[0]          = R*T*rlog((sf[1]*sf[3])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[1]*sf[2] + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[0]*sf[2] + d_em[2])) + gb[2] + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_ep(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ma_mp
*/
double obj_mp_ma(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_ma(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[4] - x[3] + 1.0;
    sf[1]          = x[3];
    sf[2]          = x[4];
    sf[3]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[4]          = -x[0]*x[1] + x[0];
    sf[5]          = x[1];
    sf[6]          = 1.0 - x[2];
    sf[7]          = x[2];
    sf[8]          = -0.5*x[4] - 0.5*x[1] + 1.0;
    sf[9]          = 0.5*x[4] + 0.5*x[1];
    
    
    mu[0]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[0]*sf[8])) + gb[0] + mu_Gex[0];
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    mu[1]          = R*T*rlog((sf[6]*sf[0]*sf[3]*cp_8_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[6]*sf[4]*sf[0]*cp_8_2p0)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[1]*sf[8] + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[5]*sf[6]*cp_9_2p0*sf[2] + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((4.0*sf[5]*sf[9]*sf[7]*sf[0]*sf[8] + d_em[5])) + gb[5] + mu_Gex[5];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_ma(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of mu_mp
*/
double obj_mp_mu(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_mu(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[4] - x[3] + 1.0;
    sf[1]          = x[3];
    sf[2]          = x[4];
    sf[3]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[4]          = -x[0]*x[1] + x[0];
    sf[5]          = x[1];
    sf[6]          = 1.0 - x[2];
    sf[7]          = x[2];
    sf[8]          = -0.5*x[4] - 0.5*x[1] + 1.0;
    sf[9]          = 0.5*x[4] + 0.5*x[1];
    
    
    mu[0]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[0]*sf[8])) + gb[0] + mu_Gex[0];
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    mu[1]          = R*T*rlog((sf[6]*sf[0]*sf[3]*cp_8_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[6]*sf[4]*sf[0]*cp_8_2p0)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[1]*sf[8] + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[5]*sf[6]*cp_9_2p0*sf[2] + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((4.0*sf[5]*sf[9]*sf[7]*sf[0]*sf[8] + d_em[5])) + gb[5] + mu_Gex[5];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_mu(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of opx_mp
*/
double obj_mp_opx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_opx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -0.5*x[4]*x[5] + x[3]*x[0] - x[3] - 0.5*x[1]*x[5] + x[1]*x[0] - x[1] + 0.5*x[5] + x[0]*x[2] - x[0] - x[2] + 1.0;
    sf[1]          = 0.5*x[4]*x[5] - x[3]*x[0] + 0.5*x[1]*x[5] - x[1]*x[0] - 0.5*x[5] - x[0]*x[2] + x[0];
    sf[2]          = x[1];
    sf[3]          = x[3];
    sf[4]          = x[2];
    sf[5]          = 0.5*x[4]*x[5] + x[4]*x[0] - x[4] + 0.5*x[1]*x[5] + x[1]*x[0] - x[1] - 0.5*x[5] - x[0] + 1.0;
    sf[6]          = -0.5*x[4]*x[5] - x[4]*x[0] - 0.5*x[1]*x[5] - x[1]*x[0] + 0.5*x[5] + x[0];
    sf[7]          = x[1];
    sf[8]          = x[4];
    sf[9]          = 0.5*x[3] + 0.5*x[2];
    sf[10]         = -0.5*x[3] - 0.5*x[2] + 1.0;
    
    
    double complex cp_9_0p25 = cpow(sf[9], 0.25);
    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cs_10 = csqrt(sf[10]);
    mu[0]          = R*T*rlog((sf[0]*sf[5]*cs_10)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[1]*sf[6]*cs_10)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[6]*sf[0]*cs_10)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((1.4142*sf[4]*cp_9_0p25*sf[5]*cp_10_0p25)) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((1.4142*cp_9_0p25*sf[3]*sf[5]*cp_10_0p25 + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((sf[2]*sf[7]*cs_10 + d_em[5])) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((sf[8]*sf[0]*cs_10 + d_em[6])) + gb[6] + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of sa_mp
*/
double obj_mp_sa(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_sa(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[2]*x[0] - x[2] + 0.75*x[3] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[2]*x[0] - 0.75*x[3] - x[0]*x[1] + x[0];
    sf[2]          = x[2];
    sf[3]          = x[1];
    sf[4]          = -0.25*x[3] - x[0] + 1.0;
    sf[5]          = 0.25*x[3] + x[0];
    sf[6]          = -x[2] - x[1] + 1.0;
    sf[7]          = x[2] + x[1];
    
    
    double complex cp_4_3p0 = cpow(sf[4], 3.0);
    double complex cp_5_3p0 = cpow(sf[5], 3.0);
    mu[0]          = R*T*rlog((sf[0]*cp_4_3p0*sf[6])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[3]*sf[7]*cp_4_3p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[1]*cp_5_3p0*sf[6])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_5_3p0*sf[0]*sf[6])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[7]*sf[2]*cp_4_3p0 + d_em[4])) + gb[4] + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_sa(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of cd_mp
*/
double obj_mp_cd(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_cd(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = -x[0]*x[1] +x[0];
    sf[1]          =x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[2]          =x[1];
    sf[3]          =x[2];
    sf[4]          = 1.0 - x[2];
    
    
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_2_2p0 = cpow(sf[2], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_1_2p0*sf[4])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_0_2p0*sf[4])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_1_2p0*sf[3] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_2_2p0*sf[4] + d_em[3])) + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_cd(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of st_mp
*/
double obj_mp_st(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_st(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[1]*x[0] - x[1] - x[0] + 1.0;
    sf[1]          = -x[1]*x[0] + x[0];
    sf[2]          = x[1];
    sf[3]          = -x[2] - 1.33333333333333*x[3] + 1.0;
    sf[4]          = x[2];
    sf[5]          = x[3];
    sf[6]          = 1./3.*x[3];
    
    
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_0_4p0 = cpow(sf[0], 4.0);
    double complex cp_1_4p0 = cpow(sf[1], 4.0);
    double complex cp_2_4p0 = cpow(sf[2], 4.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_5_1p5 = cpow(sf[5], 1.5);
    double complex cs_6 = csqrt(sf[6]);
    mu[0]          = R*T*rlog((cp_3_2p0*cp_0_4p0)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((cp_3_2p0*cp_1_4p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((cp_3_2p0*cp_2_4p0 + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_4_2p0*cp_0_4p0 + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((3.0792*cp_0_4p0*cp_5_1p5*cs_6 + d_em[4])) + gb[4] + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_st(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of chl_mp
*/
double obj_mp_chl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_chl(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = -x[3]*x[5] + x[3]*x[0] - x[3] + x[5]*x[4] - x[5]*x[1] + x[5] - x[4]*x[0] + x[4] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = x[3]*x[5] - x[3]*x[0] - x[5]*x[4] + x[5]*x[1] - x[5] + x[4]*x[0] - x[0]*x[1] + x[0];
    sf[2]          = -x[4] + x[1];
    sf[3]          = 0.25*x[2]*x[6] + 0.25*x[3]*x[5] + x[3]*x[0] - x[3] - 0.25*x[5]*x[4] + 0.25*x[5]*x[1] - 0.25*x[5] + 0.25*x[6]*x[4] + 0.25*x[6]*x[1] - 0.25*x[6] - x[0] + 1.0;
    sf[4]          = x[3];
    sf[5]          = -0.25*x[2]*x[6] - 0.25*x[3]*x[5] - x[3]*x[0] + 0.25*x[5]*x[4] - 0.25*x[5]*x[1] + 0.25*x[5] - 0.25*x[6]*x[4] - 0.25*x[6]*x[1] + 0.25*x[6] + x[0];
    sf[6]          = -x[2]*x[6] + x[2]*x[0] - x[2] - x[6]*x[4] - x[6]*x[1] + x[6] + x[4]*x[0] - x[4] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[7]          = x[2]*x[6] - x[2]*x[0] + x[6]*x[4] + x[6]*x[1] - x[6] - x[4]*x[0] - x[0]*x[1] + x[0];
    sf[8]          = x[2];
    sf[9]          = x[4] + x[1];
    sf[10]          = -0.5*x[2] - x[1] + 1.0;
    sf[11]          = 0.5*x[2] + x[1];
    
    
    double complex cp_3_4p0 = cpow(sf[3], 4.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_5_4p0 = cpow(sf[5], 4.0);
    double complex cp_4_5p0 = cpow(sf[4], 5.0);
    mu[0]          = R*T*rlog((4.0*sf[9]*sf[11]*sf[0]*cp_3_4p0*sf[10])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[0]*cp_3_4p0*sf[6]*cp_10_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[2]*sf[9]*cp_11_2p0*cp_3_4p0)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((4.0*sf[9]*sf[11]*sf[1]*cp_5_4p0*sf[10])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((cp_5_4p0*sf[7]*sf[0]*cp_10_2p0)) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((sf[1]*cp_3_4p0*sf[6]*cp_10_2p0)) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((4.0*sf[11]*sf[8]*sf[0]*cp_3_4p0*sf[10] + d_em[6])) + gb[6] + mu_Gex[6];
    mu[7]          = R*T*rlog((4.0*sf[9]*sf[11]*cp_4_5p0*sf[10] + d_em[7])) + gb[7] + mu_Gex[7];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_chl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ctd_mp
*/
double obj_mp_ctd(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_ctd(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[2];
    sf[1]          = x[2];
    sf[2]          = -x[1]*x[0] + x[0];
    sf[3]          = x[1]*x[0] - x[1] - x[0] + 1.0;
    sf[4]          = x[1];
    
    
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    mu[0]          = R*T*rlog((cs_0*sf[3])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((cs_0*sf[2])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((cs_0*sf[4] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cs_1*sf[3] + d_em[3])) + gb[3] + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_ctd(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of sp_mp
*/
double obj_mp_sp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_sp(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[1];
    sf[1]          = -x[1] - x[2] + 1.0;
    sf[2]          = x[2];
    sf[3]          = 1.0 - x[0];
    sf[4]          = x[0];
    
    mu[0]          = R*T*rlog((sf[0]*sf[4])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[0]*sf[3])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[4]*sf[1] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((sf[4]*sf[2] + d_em[3])) + gb[3] + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        double dsf[5][3] = {{0.0,1.0,0.0},{0.0,-1.0,-1.0},{0.0,0.0,1.0},{-1.0,0.0,0.0},{1.0,0.0,0.0}};
        int    ia[4]    = {0, 0, 4, 4};
        int    ib[4]    = {4, 3, 1, 2};
        double de[4]    = {0.0, 0.0, d_em[2], d_em[3]};
        dpdx_mp_sp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            for (int j = 0; j < n_em; j++){
                dfx[i] += d->factor*R*T*d->p[j]*(sf[ib[j]]*dsf[ia[j]][i] + sf[ia[j]]*dsf[ib[j]][i])/(sf[ia[j]]*sf[ib[j]] + de[j]);
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

    
/**
    Objective function of ilm
*/
double obj_mp_ilm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_ilm(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 0.5*x[0] + 0.5*x[1];
    sf[1]          = 0.5*x[0] - 0.5*x[1];
    sf[2]          = 1.0 - x[0];
    sf[3]          = 0.5*x[0] - 0.5*x[1];
    sf[4]          = 0.5*x[0] + 0.5*x[1];
    sf[5]          = 1.0 - x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4] + d_em[0])) + mu_Gex[0];
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[1]          = gb[1] + R*T*rlog((4.0*cs_0*cs_1*cs_3*cs_4 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[2]*sf[5] + d_em[2])) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_ilm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}


/**
    Objective function of ilmm_mp
*/
double obj_mp_ilmm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_ilmm(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2] + 0.5*x[3];
    sf[1]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2] - 0.5*x[3];
    sf[2]          =x[1];
    sf[3]          =x[2];
    sf[4]          = 1.0 - x[0];
    sf[5]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2] - 0.5*x[3];
    sf[6]          = 0.5*x[0] + 0.5*x[1] + 0.5*x[2] + 0.5*x[3];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[6] + d_em[0])) + mu_Gex[0];
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_6 = csqrt(sf[6]);
    mu[1]          = gb[1] + R*T*rlog((4.0*cs_0*cs_1*cs_5*cs_6 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_4_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[2]*sf[6] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[3]*sf[6] + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_ilmm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of mt_mp
*/
double obj_mp_mt(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mp_mt(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 0.5 - 0.5*x[0];
    sf[1]          = -0.5*x[1] + x[0];
    sf[2]          = 0.5*x[1] - 0.5*x[0] + 0.5;
    sf[3]          = x[1];
    sf[4]          = 1.0 - x[1];
    
    
    mu[0]          = R*T*rlog((4.0*sf[1]*sf[3]*sf[2] + d_em[0])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((6.75*cpow(sf[1], 4.0/3.0)*cpow(sf[3], 2.0/3.0)*cpow(sf[2], 2.0/3.0)*cpow(sf[4], 1.0/3.0) + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((4.0*sf[2]*sf[4]*sf[0]+ d_em[2])) + gb[2] + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mp_mt(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
/**************************************************************************************/
/**************************************************************************************/
/*********************IGNEOUS DATABASE (Holland et al., 2018)**************************/
/**************************************************************************************/
/**************************************************************************************/
/**
    Endmember to xeos for fper_S11
*/
void p2x_ig_fper(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
/** 
  endmembers to xeos (biotite)
*/
void p2x_ig_bi(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[5];
    d->iguess[3]  = d->p[4];
    d->iguess[1]  = d->p[3];
    d->iguess[0]  = (-3.0*d->p[1] -d->p[2])/(d->iguess[2] + d->iguess[3] + d->iguess[1] - 3.0);
    d->iguess[4]  = 1.5*d->iguess[2]*d->iguess[0] - 1.5*d->iguess[2] - 1.5*d->p[0] + 1.5*d->iguess[3]*d->iguess[0] - 1.5*d->iguess[3] + 1.5*d->iguess[0]*d->iguess[1] - 1.5*d->iguess[0] - 1.5*d->iguess[1] + 1.5;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/** 
  endmembers to xeos (cordierite)
*/
void p2x_ig_cd(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	
	d->iguess[0]  = d->p[1];
	d->iguess[1]  = d->p[2];
	
	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (clinopyroxene)
*/
void p2x_ig_cpx(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = (2.0*d->p[1] + d->p[8])/(d->p[1] - d->p[2] - d->p[3] - d->p[4] - 0.5*d->p[5] - d->p[6] + d->p[7] + d->p[8] - d->p[9] + 1.0);	
	d->iguess[1]  = d->p[2] + d->p[3] + d->p[4] + d->p[5];
	d->iguess[2]  = d->p[1]+d->p[7]+d->p[8];
	d->iguess[3]  = d->p[6];
	d->iguess[4]  = (d->p[7] + ((2.0*d->p[1] + d->p[8])/(d->p[1] - d->p[2] - d->p[3] - d->p[4] - 0.5*d->p[5] - d->p[6] + d->p[7] + d->p[8] - d->p[9] + 1.0) - 1.0)*(d->p[1] + d->p[7] + d->p[8]))/(-d->p[2] - d->p[3] - d->p[4] - 0.5*d->p[5] - d->p[6] - d->p[9] + 1.0);
	d->iguess[5]  = d->p[4];
	d->iguess[6]  = d->p[3];
	d->iguess[7]  = d->p[5]/2.0;	
	d->iguess[8]  = d->p[9];	

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (epidote)
*/
void p2x_ig_ep(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = d->p[2] + d->p[1]/2.0;
	d->iguess[1]  = d->p[1]/2.0;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (fluid)
*/
void p2x_ig_fl(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	
	d->iguess[0]  = d->p[2];
	d->iguess[1]  = d->p[1];
	d->iguess[2]  = d->p[3];
	d->iguess[3]  = d->p[4];
	d->iguess[4]  = d->p[5];
	d->iguess[5]  = d->p[6];
	d->iguess[6]  = d->p[7];
	d->iguess[7]  = d->p[8];
	d->iguess[8]  = d->p[9];
	d->iguess[9]  = d->p[10];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (garnet)
*/
void p2x_ig_g(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[4]  = 0.25*d->p[5];
    d->iguess[3]  = d->p[4];
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = d->iguess[2] + d->p[2];
    d->iguess[0]  = (d->iguess[1] + d->iguess[3] + d->p[0] + 4.0*d->iguess[4] - 1.0)/(d->iguess[1] - 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/** 
  endmembers to xeos (hornblende)
*/
// void p2x_ig_amp(void *SS_ref_db, double eps){
// 	SS_ref *d  = (SS_ref *) SS_ref_db;

// 	d->iguess[0] = (-3.5*d->p[5] - 2.0*d->p[6] - 2.5*d->p[7])/(-0.5*d->p[0] + 0.5*d->p[1] + 0.5*d->p[10] + 0.5*d->p[3] - 1.5*d->p[4] - 1.5*d->p[5] - 1.5*d->p[6] - 1.5*d->p[7] + 0.5*d->p[8] - 2.0);
// 	d->iguess[1] = (d->p[1]-d->p[0] + 1.0-d->p[3]-d->p[8]-d->p[4]-d->p[6]-d->p[5]-d->p[7] -2*d->p[8] - d->p[10] + 2*(d->p[3] + d->p[8]))/2.0;
// 	d->iguess[2] = d->p[3] + d->p[8];
// 	d->iguess[3] = d->p[2] + d->p[9];
// 	d->iguess[4] = d->p[9]/(d->p[2]+d->p[9]);
// 	d->iguess[5] = 1.0-d->p[3]-d->p[8]-d->p[4]-d->p[6]-d->p[5]-d->p[7];
// 	d->iguess[6] = d->p[8];
// 	d->iguess[7] = d->p[10];
// 	d->iguess[8] = (-3.5*d->p[5] - 2.0*d->p[6] - 2.5*d->p[7])/(-0.5*d->p[0] + 0.5*d->p[1] + 0.5*d->p[10] + 0.5*d->p[3] - 1.5*d->p[4] - 1.5*d->p[5] - 1.5*d->p[6] - 1.5*d->p[7] + 0.5*d->p[8] - 2.0) -d->p[5] -d->p[7];
// 	d->iguess[9] = (d->p[5] + d->p[6] - (-3.5*d->p[5] - 2.0*d->p[6] - 2.5*d->p[7])*(0.5*d->p[0] - 0.5*d->p[1] - 0.5*d->p[10] - 0.5*d->p[3] + 0.5*d->p[4] + 0.5*d->p[5] + 0.5*d->p[6] + 0.5*d->p[7] - 0.5*d->p[8] + 0.5)/(-0.5*d->p[0] + 0.5*d->p[1] + 0.5*d->p[10] + 0.5*d->p[3] - 1.5*d->p[4] - 1.5*d->p[5] - 1.5*d->p[6] - 1.5*d->p[7] + 0.5*d->p[8] - 2.0))/(-0.5*d->p[0] + 0.5*d->p[1] + 0.5*d->p[10] + 0.5*d->p[3] - 0.5*d->p[4] - 0.5*d->p[5] - 0.5*d->p[6] - 0.5*d->p[7] + 0.5*d->p[8] - 0.5);

// 	if (d->z_em[8]  == 0){ d->iguess[6]  = eps;}
// 	if (d->z_em[10] == 0){ d->iguess[7]  = eps;}
		
// 	for (int i = 0; i < d->n_xeos; i++){
// 		if (d->iguess[i] < d->bounds[i][0]){
// 			d->iguess[i] = d->bounds[i][0];
// 		}
// 		if (d->iguess[i] > d->bounds[i][1]){
// 			d->iguess[i] = d->bounds[i][1];
// 		}
// 	}
// }

/**
    Endmember to xeos for amp
*/
void p2x_ig_amp(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	double *p  = d->p;

	double xNaA   = p[2];
	double xKA    = p[9];
	double xMgM13 = p[0] + p[1] + p[2] + p[3] + p[4] + p[6] + p[8] + p[9] + p[10];
	double xFeM13 = p[5] + p[7];
	double xMgM2  = p[0] + 0.5*p[2] + p[4] + p[7] + 0.5*p[9];
	double xFeM2  = p[5] + p[6];
	double xMgM4  = p[4];
	double xFeM4  = p[5] + p[6] + p[7];
	double num_x  = 3.0*xFeM13 + 2.0*xFeM2 + 2.0*xFeM4;
	double den_x  = num_x + 3.0*xMgM13 + 2.0*xMgM2 + 2.0*xMgM4;
	double x      = (den_x != 0.0) ? num_x/den_x : d->bounds[0][0];
	double den_a  = xKA + xNaA;
	double den_13 = xFeM13 + xMgM13;
	double den_2  = xFeM2 + xMgM2;

	d->iguess[0]  = x;
	d->iguess[1]  = p[1] + 0.5*p[2] + p[3] + 0.5*p[9];
	d->iguess[2]  = p[3] + p[8];
	d->iguess[3]  = den_a;
	d->iguess[4]  = (den_a != 0.0) ? xKA/den_a : d->bounds[4][0];
	d->iguess[5]  = p[0] + p[1] + p[2] + p[9] + p[10];
	d->iguess[6]  = p[8];
	d->iguess[7]  = p[10];
	d->iguess[8]  = (den_13 != 0.0) ? x - xFeM13/den_13 : 0.0;
	d->iguess[9]  = (den_2  != 0.0) ? x - xFeM2/den_2   : 0.0;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (ilm)
*/
void p2x_ig_ilm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[0];
    d->iguess[0]  = 1.0 - d->p[2];
    d->iguess[3]  = d->p[3] + d->iguess[2];
    d->iguess[1]  = -d->p[1]/d->iguess[0] - d->iguess[2]/d->iguess[0] + 1.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/** 
  endmembers to xeos (liquid)
*/
void p2x_ig_liq(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
		
	d->iguess[0]  = (d->p[2]+d->p[10])/(1.0+3./4.*d->p[10]);	
	d->iguess[1]  = (d->p[1]+d->p[10])/(1.0+3./4.*d->p[10]);
	d->iguess[2]  = d->p[3]/(1.0+3./4.*d->p[10]);
	d->iguess[3]  = d->p[4]/(1.0+3./4.*d->p[10]);
	d->iguess[4]  = d->p[5]/(1.0+3./4.*d->p[10]);
	d->iguess[5]  = d->p[6]/(1.0+3./4.*d->p[10]);
	d->iguess[6]  = d->p[7]/(1.0+3./4.*d->p[10]);
	d->iguess[7]  = d->p[8]/(1.0+3./4.*d->p[10]);
	d->iguess[8]  = d->p[9]/(1.0+3./4.*d->p[10]);
	d->iguess[9]  = d->p[10];
	d->iguess[10] = d->p[11]/(1.0+3./4.*d->p[10]);

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_igmn_liq(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
		
	d->iguess[0]  = (d->p[2]+d->p[10])/(1.0+3./4.*d->p[10]);	
	d->iguess[1]  = (d->p[1]+d->p[10])/(1.0+3./4.*d->p[10]);
	d->iguess[2]  = d->p[3]/(1.0+3./4.*d->p[10]);
	d->iguess[3]  = d->p[4]/(1.0+3./4.*d->p[10]);
	d->iguess[4]  = d->p[5]/(1.0+3./4.*d->p[10]);
	d->iguess[5]  = d->p[6]/(1.0+3./4.*d->p[10]);
	d->iguess[6]  = d->p[7]/(1.0+3./4.*d->p[10]);
	d->iguess[7]  = d->p[8]/(1.0+3./4.*d->p[10]);
	d->iguess[8]  = d->p[9]/(1.0+3./4.*d->p[10]);
	d->iguess[9]  = d->p[10];
	d->iguess[10] = d->p[11]/(1.0+3./4.*d->p[10]);
	d->iguess[11] = d->p[12]/(1.0+3./4.*d->p[10]);

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (muscovite)
*/
void p2x_ig_mu(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = d->p[2]/(1-(d->p[0]+d->p[4]+d->p[5]+d->p[3]));
	d->iguess[1]  = d->p[0]+d->p[4]+d->p[5]+d->p[3];
	d->iguess[2]  = d->p[5];
	d->iguess[3]  = d->p[3];
	d->iguess[4]  = d->p[4];
	
	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (olivine)
*/
void p2x_ig_ol(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = (2.0*d->p[1]+d->p[3])/(2.0-d->p[0]);
	d->iguess[1]  = d->p[0];
	d->iguess[2]  = -d->p[0] - d->p[2] + 1.0 + (d->p[0] - 1.0)*(2.0*d->p[1] + d->p[3])/(2.0 - d->p[0]);
	
	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (orthopyroxene)
*/
void p2x_ig_opx(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0] = (2.0*d->p[1] + d->p[2])/(d->p[0] + d->p[1] + d->p[2] + 0.5*d->p[6] - d->p[8] + 1.0);
	d->iguess[1] = 1.0 - d->p[3] - d->p[8] - d->p[0] - d->p[1] - d->p[2];
	d->iguess[2] = d->p[3];
	d->iguess[3] = (d->p[1] + d->p[2] + (2.0*d->p[1] + d->p[2])*(d->p[3] + d->p[8] - 1.0)/(d->p[0] + d->p[1] + d->p[2] + 0.5*d->p[6] - d->p[8] + 1.0))/(-d->p[0] - d->p[1] - d->p[2] - d->p[3] - 0.5*d->p[6]);
	d->iguess[4] = d->p[7];
	d->iguess[5] = d->p[6]/2.0;
	d->iguess[6] = d->p[5];
	d->iguess[7] = d->p[8];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (plagioclase)
*/
void p2x_ig_fsp(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	
	d->iguess[0] = d->p[1];
	d->iguess[1] = d->p[2];
		
	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (spinel)
*/
void p2x_ig_spl(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	double *p  = d->p;

	double xMgT  = p[0] + p[6];
	double xFeT  = p[2] + p[4] + p[7];
	double xAlT  = p[1] + p[3];
	double xFe3T = p[5];
	double xMgM  = 0.5*p[1];
	double xFeM  = 0.5*(p[3] + p[5] + p[7]);
	double xAlM  = p[0] + 0.5*p[1] + p[2] + 0.5*p[3];
	double xFe3M = p[4] + 0.5*p[5];
	double den_x = 2.0*xFeM + xFeT + 2.0*xMgM + xMgT;
	double den_y = 2.0*xAlM + xAlT + 2.0*xFe3M + xFe3T;

	d->iguess[0]  = (den_x != 0.0) ? (2.0*xFeM + xFeT)/den_x : d->bounds[0][0];
	d->iguess[1]  = (den_y != 0.0) ? (2.0*xFe3M + xFe3T)/den_y : d->bounds[1][0];
	d->iguess[2]  = p[6];
	d->iguess[3]  = p[7];
	d->iguess[4]  = xMgT - xMgM;
	d->iguess[5]  = xFeT - xFeM;
	d->iguess[6]  = xFe3T - xFe3M;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/**
    Endmember to xeos for chl
*/
void p2x_ig_chl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[6];
    d->iguess[3]  = 0.5*d->p[0] + 0.5*d->p[3];
    d->iguess[1]  = d->p[2] + d->iguess[3];
    d->iguess[5]  = (5.0*d->iguess[2]*d->p[0] + d->iguess[2]*d->p[1] - 3.0*d->iguess[2]*d->p[4] - 8.0*d->iguess[2]*d->iguess[3] + 2.0*d->iguess[2]*d->iguess[1] - 2.0*d->iguess[2] + d->iguess[2]*d->iguess[2] + 5.0*d->p[0]*d->iguess[3] + 5.0*d->p[0]*d->iguess[1] - 5.0*d->p[0] + d->p[1]*d->iguess[3] + d->p[1]*d->iguess[1] -d->p[1] - 4.0*d->p[4]*d->iguess[3] - 2.0*d->p[4]*d->iguess[1] - 2.0*d->p[4] - 8.0*d->iguess[3]*d->iguess[1] + 8.0*d->iguess[3] - 9.0*d->iguess[3]*d->iguess[3] - 2.0*d->iguess[1] + d->iguess[1]*d->iguess[1] + 1.0)/(d->iguess[2]*d->iguess[3] + 3.0*d->iguess[2]*d->iguess[1] - 7.0*d->iguess[2] + d->iguess[2]*d->iguess[2] + 2.0*d->iguess[3]*d->iguess[1] - 6.0*d->iguess[3] - 8.0*d->iguess[1] + 2.0*d->iguess[1]*d->iguess[1] + 6.0);
    d->iguess[0]  = (d->iguess[2]*d->iguess[5] -d->p[4] + d->iguess[5]*d->iguess[3] + d->iguess[5]*d->iguess[1] -d->iguess[5])/(d->iguess[2] + d->iguess[3] + d->iguess[1] - 1.0);
    d->iguess[4]  = (d->iguess[2]*d->iguess[5] - 0.8*d->iguess[2]*d->iguess[0] - 0.8*d->p[5] + d->iguess[5]*d->iguess[3] + d->iguess[5]*d->iguess[1] -d->iguess[5] - 1.6*d->iguess[0]*d->iguess[1] + 0.8*d->iguess[0])/(d->iguess[3] -d->iguess[1] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for bi_mp
*/
void p2x_mp_bi(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]  = d->p[6];
    d->iguess[3]  = d->p[5];
    d->iguess[4]  = d->p[4];
    d->iguess[2]  = d->p[3];
    d->iguess[5]  = 3.0*(-d->iguess[3]*d->p[1] + d->iguess[3] - 3.0*d->iguess[1]*d->p[1] + d->iguess[1] + d->p[0] - d->p[1]*d->iguess[4] - d->p[1]*d->iguess[2] + d->p[1] + d->iguess[4] + d->iguess[2] - 1.0)/(d->iguess[3] + 3.0*d->iguess[1] + d->iguess[4] + d->iguess[2] - 3.0);
    d->iguess[0]  = (-d->p[2] + d->iguess[5])/(d->iguess[3] + 3.0*d->iguess[1] + d->iguess[4] + d->iguess[2]);
    
    if (fabs(d->iguess[3] + 3.0*d->iguess[1] + d->iguess[4] + d->iguess[2]) < 1e-8){ d->iguess[0] = d->p[1] + d->iguess[5]/3.0; }
    if (d->bounds_ref[0][1] - d->bounds_ref[0][0] <= 1e-14 && (!isfinite(d->iguess[0]) || fabs(d->iguess[0] - d->bounds_ref[0][0]) < 1e-7)){ d->iguess[0] = d->bounds_ref[0][0]; }
    if (d->bounds_ref[5][1] - d->bounds_ref[5][0] <= 1e-14 && (!isfinite(d->iguess[5]) || fabs(d->iguess[5] - d->bounds_ref[5][0]) < 1e-7)){ d->iguess[5] = d->bounds_ref[5][0]; }
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for cd_mp
*/
void p2x_mp_cd(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;

    d->iguess[1]  = d->p[3];
    d->iguess[2]  = d->p[2];
    d->iguess[0] = d->p[1]/(1.0 - d->p[3]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for chl_mp
*/
void p2x_mp_chl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]   =  d->p[6];
    d->iguess[3]   =  d->p[7];
    d->iguess[4] = (d->iguess[3] + 1.0 - d->iguess[2] -(d->p[1] - d->p[3]+d->p[5]-d->p[0] + d->p[2]+d->p[4]))/4.0;
    d->iguess[1]   =  d->p[2] + d->iguess[4];
    d->iguess[0]  = (-2.0*d->iguess[4] + d->iguess[3] + d->p[0] - 4.0*d->p[3] - 5.0*d->p[4] - d->p[5])/(d->iguess[2] + 5.0*d->iguess[3] + 2.0*d->iguess[1] - 6.0);
    d->iguess[6]  = (-2.0*pow(d->iguess[4],2.0) - 2.0*d->iguess[4]*d->iguess[2] + d->iguess[4]*d->iguess[3] + d->iguess[4]*d->p[0] - 4.0*d->iguess[4]*d->p[3] - 5.0*d->iguess[4]*d->p[4] - d->iguess[4]*d->p[5] - 2.0*d->iguess[4]*d->iguess[1] + 2.0*d->iguess[4] + d->iguess[2]*d->iguess[3] + d->iguess[2]*d->p[0] - 4.0*d->iguess[2]*d->p[3] - 4.0*d->iguess[2]*d->p[4] - d->iguess[2]*d->p[5] + 5.0*d->iguess[3]*d->p[4] + d->iguess[3]*d->iguess[1] - d->iguess[3] + d->p[0]*d->iguess[1] - d->p[0] - 4.0*d->p[3]*d->iguess[1] + 4.0*d->p[3] - 3.0*d->p[4]*d->iguess[1] - d->p[4] - d->p[5]*d->iguess[1] + d->p[5])/(d->iguess[4]*d->iguess[2] + 5.0*d->iguess[4]*d->iguess[3] + 2.0*d->iguess[4]*d->iguess[1] - 6.0*d->iguess[4] + pow(d->iguess[2],2.0) + 5.0*d->iguess[2]*d->iguess[3] + 3.0*d->iguess[2]*d->iguess[1] - 7.0*d->iguess[2] + 5.0*d->iguess[3]*d->iguess[1] - 5.0*d->iguess[3] + 2.0*pow(d->iguess[1],2.0) - 8.0*d->iguess[1] + 6.0);
    d->iguess[5]  = (10.0*pow(d->iguess[4],2.0) - 2.0*d->iguess[4]*d->iguess[2] - 25.0*d->iguess[4]*d->iguess[3] - 5.0*d->iguess[4]*d->p[0] + 20.0*d->iguess[4]*d->p[3] + 25.0*d->iguess[4]*d->p[4] + 5.0*d->iguess[4]*d->p[5] - 14.0*d->iguess[4]*d->iguess[1] + 22.0*d->iguess[4] - 4.0*pow(d->iguess[2],2.0) - 21.0*d->iguess[2]*d->iguess[3] - d->iguess[2]*d->p[0] - 4.0*d->iguess[2]*d->p[1] + 4.0*d->iguess[2]*d->p[3] - 4.0*d->iguess[2]*d->p[4] + d->iguess[2]*d->p[5] - 12.0*d->iguess[2]*d->iguess[1] + 28.0*d->iguess[2] - 20.0*d->iguess[3]*d->p[1] - 45.0*d->iguess[3]*d->p[4] - 17.0*d->iguess[3]*d->iguess[1] + 21.0*d->iguess[3] + 3.0*d->p[0]*d->iguess[1] + d->p[0] - 8.0*d->p[1]*d->iguess[1] + 24.0*d->p[1] - 12.0*d->p[3]*d->iguess[1] - 4.0*d->p[3] - 33.0*d->p[4]*d->iguess[1] + 49.0*d->p[4] - 3.0*d->p[5]*d->iguess[1] - d->p[5] - 8.0*pow(d->iguess[1],2.0) + 32.0*d->iguess[1] - 24.0)/(5.0*(-d->iguess[4]*d->iguess[2] - 5.0*d->iguess[4]*d->iguess[3] - 2.0*d->iguess[4]*d->iguess[1] + 6.0*d->iguess[4] + d->iguess[2]*d->iguess[3] + d->iguess[2]*d->iguess[1] - d->iguess[2] + 5.0*pow(d->iguess[3],2.0) + 7.0*d->iguess[3]*d->iguess[1] - 11.0*d->iguess[3] + 2.0*pow(d->iguess[1],2.0) - 8.0*d->iguess[1] + 6.0));
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ctd_mp
*/
void p2x_mp_ctd(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = d->p[2];
    d->iguess[0] = d->p[1]/(1.0 - d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ep_mp
*/
void p2x_mp_ep(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]   =  d->p[1]/2.0;
    d->iguess[0]   =  d->p[2] + d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for g_mp
*/
void p2x_mp_g(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]   =  d->p[4];
    d->iguess[1]   =  d->p[3];
    d->iguess[2]   =  d->p[2];
    d->iguess[0]  =  d->p[1]/(1.0 - d->iguess[2] - d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ilm
*/
void p2x_mp_ilm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]   = d->p[0];
    d->iguess[0]  = d->p[1] + d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ilmm_mp
*/
void p2x_mp_ilmm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[4];
    d->iguess[1]  = d->p[3];
    d->iguess[3]  = d->p[0];
    d->iguess[0]  = 1.0 - d->p[2];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
 
/**
    Endmember to xeos for liq_mp
*/
void p2x_mp_liq(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]   = d->p[0];
    d->iguess[3]  = d->p[3];
    d->iguess[6] = d->p[7];
    d->iguess[1] = d->p[1] + d->p[2];
    d->iguess[2]  = d->p[1]/d->iguess[1];
    d->iguess[4]  = 1.0 - d->iguess[0] - d->iguess[1] - d->iguess[3] - d->iguess[6] - d->p[4];
    d->iguess[5]   = d->p[6]/d->iguess[4];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
 
/**
    Endmember to xeos for ma_mp
*/
void p2x_mp_ma(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[5];
    d->iguess[4]  = d->p[4];
    d->iguess[3]  = d->p[3];
    d->iguess[1]  = d->p[0] + d->iguess[4] + d->iguess[3] + d->iguess[2];
    d->iguess[0] = d->p[2]/(1.0-d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
 
/**
    Endmember to xeos for mt_mp
*/
void p2x_mp_mt(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = 1.0 - d->p[2];
    d->iguess[1]   = (3.0*d->iguess[0] - d->p[1])/3.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
  
/**
    Endmember to xeos for mu_mp
*/
void p2x_mp_mu(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[5];
    d->iguess[4]  = d->p[4];
    d->iguess[3]  = d->p[3];
    d->iguess[1]  = d->p[0] + d->iguess[4] + d->iguess[3] + d->iguess[2];
    d->iguess[0] = d->p[2]/(1.0-d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for opx_mp
*/
void p2x_mp_opx(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[4]  = d->p[6];
    d->iguess[1]  = d->p[5];
    d->iguess[3]  = d->p[4];
    d->iguess[2]  = d->p[3];
    d->iguess[0] = (-2.0*d->p[1] - d->p[2])/(d->iguess[4] + d->iguess[3] + 2.0*d->iguess[1] + d->iguess[2] - 2.0);
    d->iguess[5]  = 2.0*(pow(d->iguess[4], 2) + 2.0*d->iguess[4]*d->iguess[3] + 3.0*d->iguess[4]*d->iguess[1] + d->iguess[4]*d->p[0] + 2.0*d->iguess[4]*d->p[1] + d->iguess[4]*d->p[2] + 2.0*d->iguess[4]*d->iguess[2] - 3.0*d->iguess[4] + pow(d->iguess[3], 2) + 3.0*d->iguess[3]*d->iguess[1] + d->iguess[3]*d->p[0] + 2.0*d->iguess[3]*d->iguess[2] - 3.0*d->iguess[3] + 2.0*pow(d->iguess[1], 2) + 2.0*d->iguess[1]*d->p[0] + 2.0*d->iguess[1]*d->p[1] + d->iguess[1]*d->p[2] + 3.0*d->iguess[1]*d->iguess[2] - 4.0*d->iguess[1] + d->p[0]*d->iguess[2] - 2.0*d->p[0] - 2.0*d->p[1] - d->p[2] + pow(d->iguess[2], 2) - 3.0*d->iguess[2] + 2.0)/(pow(d->iguess[4], 2) + d->iguess[4]*d->iguess[3] + 3.0*d->iguess[4]*d->iguess[1] + d->iguess[4]*d->iguess[2] - 3.0*d->iguess[4] + d->iguess[3]*d->iguess[1] - d->iguess[3] + 2.0*pow(d->iguess[1], 2) + d->iguess[1]*d->iguess[2] - 4.0*d->iguess[1] - d->iguess[2] + 2.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
    
/**
    Endmember to xeos for fsp_mp
*/
void p2x_mp_fsp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]   = d->p[2];
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for sa_mp
*/
void p2x_mp_sa(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[4];
    d->iguess[1]  = d->p[1];
    d->iguess[0] = (4.0*d->iguess[2] + 4.0*d->p[0] + d->p[3] + 4.0*d->iguess[1] - 4.0)/(d->iguess[2] + d->iguess[1] - 4.0);
    d->iguess[3]  = 4.0/3.0*(-4.0*pow(d->iguess[2], 2) - 4.0*d->iguess[2]*d->p[0] - d->iguess[2]*d->p[2] - d->iguess[2]*d->p[3] - 8.0*d->iguess[2]*d->iguess[1] + 8.0*d->iguess[2] - 4.0*d->p[0]*d->iguess[1] + 4.0*d->p[0] - d->p[2]*d->iguess[1] + 4.0*d->p[2] - d->p[3]*d->iguess[1] + d->p[3] - 4.0*pow(d->iguess[1], 2) + 8.0*d->iguess[1] - 4.0)/(d->iguess[2] + d->iguess[1] - 4.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}


/**
    Endmember to xeos for sp_mp
*/
void p2x_mp_sp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = 1.0 - d->p[2] - d->iguess[2];
    d->iguess[0] = (-d->p[1] + d->iguess[2] + 1.0)/(d->iguess[2] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for st_mp
*/
void p2x_mp_st(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]  = d->p[4]/(4.0/3.0);
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = d->p[2];
    d->iguess[0] = d->p[1]/(1.0 - d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Update dpdx matrix of fper_S11
*/
void dpdx_ig_fper(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      
    dp_dx[1][0] = 1.0;      
}


/** 
  update dpdpx matrix (biotite)
*/
void dpdx_ig_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + x[3] + x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = x[0] - 1.0;      dp_dx[0][4] = -2.0/3.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = -1.0/3.0;      
    dp_dx[2][0] = -x[2] - x[3] - x[1];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = -x[0];      dp_dx[2][4] = 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.0;      dp_dx[4][4] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}

/** 
  update dpdpx matrix (cordierite)
*/
void dpdx_ig_cd(void *SS_ref_db, const double *x){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	double **dp_dx = d->dp_dx;
   
	dp_dx[0][0]  = -1.;	   dp_dx[0][1]   = -1.;	   
	dp_dx[1][0]  =  1.;	   dp_dx[1][1]   =  0.;	   
	dp_dx[2][0]  =  0.;	   dp_dx[2][1]   =  1.;	   
}

/** 
  update dpdpx matrix (clinopyroxene)
*/
void dpdx_ig_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      dp_dx[0][7] = 0.0;      dp_dx[0][8] = -1.0;      
    dp_dx[1][0] = -x[8] - x[3] + x[7] - x[1] + 1.0;      dp_dx[1][1] = -x[4] - x[0];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[4] - x[0];      dp_dx[1][4] = -x[8] - x[3] + x[7] - x[1] + 1.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = x[4] + x[0];      dp_dx[1][8] = -x[4] - x[0];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -1.0;      dp_dx[2][6] = -1.0;      dp_dx[2][7] = -2.0;      dp_dx[2][8] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 1.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 1.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 2.0;      dp_dx[5][8] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 1.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      
    dp_dx[7][0] = -x[2];      dp_dx[7][1] = -x[4];      dp_dx[7][2] = 1.0 - x[0];      dp_dx[7][3] = -x[4];      dp_dx[7][4] = -x[8] - x[3] + x[7] - x[1] + 1.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      dp_dx[7][7] = x[4];      dp_dx[7][8] = -x[4];      
    dp_dx[8][0] = x[8] + x[3] + x[2] - x[7] + x[1] - 1.0;      dp_dx[8][1] = 2.0*x[4] + x[0];      dp_dx[8][2] = x[0];      dp_dx[8][3] = 2.0*x[4] + x[0];      dp_dx[8][4] = 2.0*x[8] + 2.0*x[3] - 2.0*x[7] + 2.0*x[1] - 2.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = -2.0*x[4] - x[0];      dp_dx[8][8] = 2.0*x[4] + x[0];      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 1.0;      
}

/** 
  update dpdpx matrix (epidote)
*/
void dpdx_ig_ep(void *SS_ref_db, const double *x){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	double **dp_dx = d->dp_dx;
	
	dp_dx[0][0] = -1.0;         dp_dx[0][1] = -1.0;     
	dp_dx[1][0] =  0.0;         dp_dx[1][1] =  2.0;     
	dp_dx[2][0] =  1.0;         dp_dx[2][1] = -1.0;     
}

/** 
  update dpdpx matrix (fluid)
*/
void dpdx_ig_fl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = -1.00;      dp_dx[0][4] = -1.00;      dp_dx[0][5] = -1.00;      dp_dx[0][6] = -1.00;      dp_dx[0][7] = -1.00;      dp_dx[0][8] = -1.00;      dp_dx[0][9] = -1.00;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.00;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = 0.0;      
    dp_dx[2][0] = 1.00;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.00;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      dp_dx[4][9] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 1.00;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 0.0;      dp_dx[5][8] = 0.0;      dp_dx[5][9] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 1.00;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      dp_dx[6][9] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 1.00;      dp_dx[7][7] = 0.0;      dp_dx[7][8] = 0.0;      dp_dx[7][9] = 0.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 1.00;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = 0.0;      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 1.00;      dp_dx[9][9] = 0.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 0.0;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 1.00;      
}


/** 
  update dpdpx matrix (garnet)
*/
void dpdx_ig_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = -4.0;      
    dp_dx[1][0] = 1.0 - x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = -1.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.0;      dp_dx[4][4] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 4.0;      
}

/** 
  update dpdpx matrix (hornblende)
*/
void dpdx_ig_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = 1.0;      dp_dx[0][3] = -0.50;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 1.0;      dp_dx[0][6] = -1.0;      dp_dx[0][7] = -1.0;      dp_dx[0][8] = 0.0;      dp_dx[0][9] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.0;      dp_dx[1][2] = -1.0;      dp_dx[1][3] = -0.50;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 1.0;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 1.0 - x[4];      dp_dx[2][4] = -x[3];      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = -1.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = 0.0;      
    dp_dx[4][0] = x[5] + x[2] - 1.0;      dp_dx[4][1] = x[9];      dp_dx[4][2] = x[0] - 1.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = x[0] - 1.0;      dp_dx[4][6] = x[9];      dp_dx[4][7] = x[9];      dp_dx[4][8] = -1.5;      dp_dx[4][9] = x[6] + x[7] + x[1] - 1.0;      
    dp_dx[5][0] = x[5] - x[6] - x[7] - x[1] + x[2] + 1.0;      dp_dx[5][1] = 2.0*x[9] - x[0];      dp_dx[5][2] = x[0];      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = x[0];      dp_dx[5][6] = 2.0*x[9] - x[0];      dp_dx[5][7] = 2.0*x[9] - x[0];      dp_dx[5][8] = -2.5;      dp_dx[5][9] = 2.0*x[6] + 2.0*x[7] + 2.0*x[1] - 2.0;      
    dp_dx[6][0] = -x[5] - x[2];      dp_dx[6][1] = -x[9];      dp_dx[6][2] = -x[0];      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = -x[0];      dp_dx[6][6] = -x[9];      dp_dx[6][7] = -x[9];      dp_dx[6][8] = 2.5;      dp_dx[6][9] = -x[6] - x[7] - x[1] + 1.0;      
    dp_dx[7][0] = -x[5] + x[6] + x[7] + x[1] - x[2];      dp_dx[7][1] = -2.0*x[9] + x[0];      dp_dx[7][2] = -x[0];      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = -x[0];      dp_dx[7][6] = -2.0*x[9] + x[0];      dp_dx[7][7] = -2.0*x[9] + x[0];      dp_dx[7][8] = 1.5;      dp_dx[7][9] = -2.0*x[6] - 2.0*x[7] - 2.0*x[1] + 2.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 1.0;      dp_dx[8][7] = 0.0;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = 0.0;      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = x[4];      dp_dx[9][4] = x[3];      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 0.0;      dp_dx[9][9] = 0.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 1.0;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 0.0;      
}


/** 
  update dpdpx matrix (ilm)
*/
void dpdx_ig_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 1.0;      dp_dx[0][3] = 0.0;      
    dp_dx[1][0] = 1.0 -x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -1.0;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = -1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = -1.0;      dp_dx[3][3] = 1.0;      
    dp_dx[4][0] = x[1];      dp_dx[4][1] = x[0];      dp_dx[4][2] = 1.0;      dp_dx[4][3] = -1.0;      
}



/**
    Update dpdx matrix of liqHw
*/
void dpdx_ig_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -0.75*x[9] - 1.0;      dp_dx[0][1] = -0.75*x[9] - 1.0;      dp_dx[0][2] = -0.75*x[9] - 1.0;      dp_dx[0][3] = -0.75*x[9] - 1.0;      dp_dx[0][4] = -0.75*x[9] - 1.0;      dp_dx[0][5] = -0.75*x[9] - 1.0;      dp_dx[0][6] = -0.75*x[9] - 1.0;      dp_dx[0][7] = -0.75*x[9] - 1.0;      dp_dx[0][8] = -0.75*x[9] - 1.0;      dp_dx[0][9] = -0.75*x[6] - 0.75*x[3] - 0.75*x[2] - 0.75*x[10] - 0.75*x[5] - 0.75*x[4] - 0.75*x[8] - 0.75*x[1] - 0.75*x[7] - 0.75*x[0] + 1.0;      dp_dx[0][10] = -0.75*x[9] - 1.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 0.75*x[9] + 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = 0.75*x[1] - 1.0;      dp_dx[1][10] = 0.0;      
    dp_dx[2][0] = 0.75*x[9] + 1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = 0.75*x[0] - 1.0;      dp_dx[2][10] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.75*x[9] + 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = 0.75*x[2];      dp_dx[3][10] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.75*x[9] + 1.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      dp_dx[4][9] = 0.75*x[3];      dp_dx[4][10] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.75*x[9] + 1.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 0.0;      dp_dx[5][8] = 0.0;      dp_dx[5][9] = 0.75*x[4];      dp_dx[5][10] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.75*x[9] + 1.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      dp_dx[6][9] = 0.75*x[5];      dp_dx[6][10] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.75*x[9] + 1.0;      dp_dx[7][7] = 0.0;      dp_dx[7][8] = 0.0;      dp_dx[7][9] = 0.75*x[6];      dp_dx[7][10] = 0.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 0.75*x[9] + 1.0;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = 0.75*x[7];      dp_dx[8][10] = 0.0;      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 0.75*x[9] + 1.0;      dp_dx[9][9] = 0.75*x[8];      dp_dx[9][10] = 0.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 0.0;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 1.0;      dp_dx[10][10] = 0.0;      
    dp_dx[11][0] = 0.0;      dp_dx[11][1] = 0.0;      dp_dx[11][2] = 0.0;      dp_dx[11][3] = 0.0;      dp_dx[11][4] = 0.0;      dp_dx[11][5] = 0.0;      dp_dx[11][6] = 0.0;      dp_dx[11][7] = 0.0;      dp_dx[11][8] = 0.0;      dp_dx[11][9] = 0.75*x[10];      dp_dx[11][10] = 0.75*x[9] + 1.0;      
}

void dpdx_igmn_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -0.75*x[9] - 1.0;      dp_dx[0][1] = -0.75*x[9] - 1.0;      dp_dx[0][2] = -0.75*x[9] - 1.0;      dp_dx[0][3] = -0.75*x[9] - 1.0;      dp_dx[0][4] = -0.75*x[9] - 1.0;      dp_dx[0][5] = -0.75*x[9] - 1.0;      dp_dx[0][6] = -0.75*x[9] - 1.0;      dp_dx[0][7] = -0.75*x[9] - 1.0;      dp_dx[0][8] = -0.75*x[9] - 1.0;      dp_dx[0][9] = -0.75*x[0] - 0.75*x[10] - 0.75*x[11] - 0.75*x[1] - 0.75*x[2] - 0.75*x[3] - 0.75*x[4] - 0.75*x[5] - 0.75*x[6] - 0.75*x[7] - 0.75*x[8] + 1.0;      dp_dx[0][10] = -0.75*x[9] - 1.0;      dp_dx[0][11] = -0.75*x[9] - 1.0;      
    dp_dx[1][0] = 0;      dp_dx[1][1] = 0.75*x[9] + 1.0;      dp_dx[1][2] = 0;      dp_dx[1][3] = 0;      dp_dx[1][4] = 0;      dp_dx[1][5] = 0;      dp_dx[1][6] = 0;      dp_dx[1][7] = 0;      dp_dx[1][8] = 0;      dp_dx[1][9] = 0.75*x[1] - 1.0;      dp_dx[1][10] = 0;      dp_dx[1][11] = 0;      
    dp_dx[2][0] = 0.75*x[9] + 1.0;      dp_dx[2][1] = 0;      dp_dx[2][2] = 0;      dp_dx[2][3] = 0;      dp_dx[2][4] = 0;      dp_dx[2][5] = 0;      dp_dx[2][6] = 0;      dp_dx[2][7] = 0;      dp_dx[2][8] = 0;      dp_dx[2][9] = 0.75*x[0] - 1.0;      dp_dx[2][10] = 0;      dp_dx[2][11] = 0;      
    dp_dx[3][0] = 0;      dp_dx[3][1] = 0;      dp_dx[3][2] = 0.75*x[9] + 1.0;      dp_dx[3][3] = 0;      dp_dx[3][4] = 0;      dp_dx[3][5] = 0;      dp_dx[3][6] = 0;      dp_dx[3][7] = 0;      dp_dx[3][8] = 0;      dp_dx[3][9] = 0.75*x[2];      dp_dx[3][10] = 0;      dp_dx[3][11] = 0;      
    dp_dx[4][0] = 0;      dp_dx[4][1] = 0;      dp_dx[4][2] = 0;      dp_dx[4][3] = 0.75*x[9] + 1.0;      dp_dx[4][4] = 0;      dp_dx[4][5] = 0;      dp_dx[4][6] = 0;      dp_dx[4][7] = 0;      dp_dx[4][8] = 0;      dp_dx[4][9] = 0.75*x[3];      dp_dx[4][10] = 0;      dp_dx[4][11] = 0;      
    dp_dx[5][0] = 0;      dp_dx[5][1] = 0;      dp_dx[5][2] = 0;      dp_dx[5][3] = 0;      dp_dx[5][4] = 0.75*x[9] + 1.0;      dp_dx[5][5] = 0;      dp_dx[5][6] = 0;      dp_dx[5][7] = 0;      dp_dx[5][8] = 0;      dp_dx[5][9] = 0.75*x[4];      dp_dx[5][10] = 0;      dp_dx[5][11] = 0;      
    dp_dx[6][0] = 0;      dp_dx[6][1] = 0;      dp_dx[6][2] = 0;      dp_dx[6][3] = 0;      dp_dx[6][4] = 0;      dp_dx[6][5] = 0.75*x[9] + 1.0;      dp_dx[6][6] = 0;      dp_dx[6][7] = 0;      dp_dx[6][8] = 0;      dp_dx[6][9] = 0.75*x[5];      dp_dx[6][10] = 0;      dp_dx[6][11] = 0;      
    dp_dx[7][0] = 0;      dp_dx[7][1] = 0;      dp_dx[7][2] = 0;      dp_dx[7][3] = 0;      dp_dx[7][4] = 0;      dp_dx[7][5] = 0;      dp_dx[7][6] = 0.75*x[9] + 1.0;      dp_dx[7][7] = 0;      dp_dx[7][8] = 0;      dp_dx[7][9] = 0.75*x[6];      dp_dx[7][10] = 0;      dp_dx[7][11] = 0;      
    dp_dx[8][0] = 0;      dp_dx[8][1] = 0;      dp_dx[8][2] = 0;      dp_dx[8][3] = 0;      dp_dx[8][4] = 0;      dp_dx[8][5] = 0;      dp_dx[8][6] = 0;      dp_dx[8][7] = 0.75*x[9] + 1.0;      dp_dx[8][8] = 0;      dp_dx[8][9] = 0.75*x[7];      dp_dx[8][10] = 0;      dp_dx[8][11] = 0;      
    dp_dx[9][0] = 0;      dp_dx[9][1] = 0;      dp_dx[9][2] = 0;      dp_dx[9][3] = 0;      dp_dx[9][4] = 0;      dp_dx[9][5] = 0;      dp_dx[9][6] = 0;      dp_dx[9][7] = 0;      dp_dx[9][8] = 0.75*x[9] + 1.0;      dp_dx[9][9] = 0.75*x[8];      dp_dx[9][10] = 0;      dp_dx[9][11] = 0;      
    dp_dx[10][0] = 0;      dp_dx[10][1] = 0;      dp_dx[10][2] = 0;      dp_dx[10][3] = 0;      dp_dx[10][4] = 0;      dp_dx[10][5] = 0;      dp_dx[10][6] = 0;      dp_dx[10][7] = 0;      dp_dx[10][8] = 0;      dp_dx[10][9] = 1.0;      dp_dx[10][10] = 0;      dp_dx[10][11] = 0;      
    dp_dx[11][0] = 0;      dp_dx[11][1] = 0;      dp_dx[11][2] = 0;      dp_dx[11][3] = 0;      dp_dx[11][4] = 0;      dp_dx[11][5] = 0;      dp_dx[11][6] = 0;      dp_dx[11][7] = 0;      dp_dx[11][8] = 0;      dp_dx[11][9] = 0.75*x[10];      dp_dx[11][10] = 0.75*x[9] + 1.0;      dp_dx[11][11] = 0;      
    dp_dx[12][0] = 0;      dp_dx[12][1] = 0;      dp_dx[12][2] = 0;      dp_dx[12][3] = 0;      dp_dx[12][4] = 0;      dp_dx[12][5] = 0;      dp_dx[12][6] = 0;      dp_dx[12][7] = 0;      dp_dx[12][8] = 0;      dp_dx[12][9] = 0.75*x[11];      dp_dx[12][10] = 0;      dp_dx[12][11] = 0.75*x[9] + 1.0;      
}
/** 
  update dpdpx matrix (muscovite)
*/ 
void dpdx_ig_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = -1.0;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 1.0 - x[1];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}

/** 
  update dpdpx matrix (olivine)
*/
void dpdx_ig_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = 0.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = -1.0;      
    dp_dx[2][0] = x[1] - 1.0;      dp_dx[2][1] = x[0] - 1.0;      dp_dx[2][2] = -1.0;      
    dp_dx[3][0] = -x[1];      dp_dx[3][1] = -x[0];      dp_dx[3][2] = 2.0;      
}

/** 
  update dpdpx matrix (orthopyroxene)
*/
void dpdx_ig_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + x[7] - 1.0;      dp_dx[0][1] = -x[3] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = -x[7] + x[5] - x[1] + 1.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = x[3];      dp_dx[0][6] = 0.0;      dp_dx[0][7] = -x[3] + x[0] - 1.0;      
    dp_dx[1][0] = -x[7] + x[5] - x[1] + 1.0;      dp_dx[1][1] = -x[3] - x[0];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[7] + x[5] - x[1] + 1.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = x[3] + x[0];      dp_dx[1][6] = 0.0;      dp_dx[1][7] = -x[3] - x[0];      
    dp_dx[2][0] = -x[2] - x[5] + x[1];      dp_dx[2][1] = 2.0*x[3] + x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = 2.0*x[7] - 2.0*x[5] + 2.0*x[1] - 2.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -2.0*x[3] - x[0];      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 2.0*x[3];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 1.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = -1.0;      dp_dx[4][5] = -2.0;      dp_dx[4][6] = -1.0;      dp_dx[4][7] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 1.0;      dp_dx[5][7] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 2.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 1.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      dp_dx[7][7] = 0.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 1.0;      
}

/** 
  update dpdpx matrix (plagioclase)
*/
void dpdx_ig_fsp(void *SS_ref_db, const double *x){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	double **dp_dx = d->dp_dx;

	dp_dx[0][0] = -1.0;         dp_dx[0][1] = -1.0;      
	dp_dx[1][0] =  1.0;         dp_dx[1][1] =  0.0;      
	dp_dx[2][0] =  0.0;         dp_dx[2][1] =  1.0;  
}

/** 
  update dpdpx matrix (spinel)
*/
void dpdx_ig_spl(void *SS_ref_db, const double *x){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	
	double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1./3.*x[3] - 1./3.;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = 1./3. - 1./3.*x[0];      dp_dx[0][4] = 2./3.;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = -2./3.*x[3] - 2./3.;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 2./3. - 2./3.*x[0];      dp_dx[1][4] = -2./3.;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = 1./3.*x[3] + 1./3.;      dp_dx[2][1] = 1./3.*x[2] + 1./3.*x[3] - 1./3.;      dp_dx[2][2] = 1./3.*x[1];      dp_dx[2][3] = 1./3.*x[0] + 1./3.*x[1] - 1.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 2./3.;      dp_dx[2][6] = 2./3.;      
    dp_dx[3][0] = 2./3.*x[3] + 2./3.;      dp_dx[3][1] = 2./3.*x[2] + 2./3.*x[3] - 2./3.;      dp_dx[3][2] = 2./3.*x[1];      dp_dx[3][3] = 2./3.*x[0] + 2./3.*x[1] - 1.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = -2./3.;      dp_dx[3][6] = -2./3.;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = -1./3.*x[2] - 1./3.*x[3] + 1./3.;      dp_dx[4][2] = -1./3.*x[1];      dp_dx[4][3] = -1./3.*x[1];      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = -2./3.;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = -2./3.*x[2] - 2./3.*x[3] + 2./3.;      dp_dx[5][2] = -2./3.*x[1];      dp_dx[5][3] = -2./3.*x[1];      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 2./3.;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 1.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      
}


/**
    Update dpdx matrix of chl
*/
void dpdx_ig_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -x[1] -x[2] -x[3];      dp_dx[0][1] = -x[0] + 0.25*x[4] + 1.25*x[5];      dp_dx[0][2] = -x[0] + 1.25*x[5];      dp_dx[0][3] = -x[0] - 0.25*x[4] + 1.25*x[5] + 2.0;      dp_dx[0][4] = 0.25*x[1] - 0.25*x[3] - 0.25;      dp_dx[0][5] = 1.25*x[1] + 1.25*x[2] + 1.25*x[3] - 1.25;      
    dp_dx[1][0] = 3.0*x[1] + 2.0*x[2] + x[3] - 2.0;      dp_dx[1][1] = 3.0*x[0] - 1.25*x[4] - 2.25*x[5] - 1.0;      dp_dx[1][2] = 2.0*x[0] - 2.25*x[5] - 1.0;      dp_dx[1][3] = x[0] + 1.25*x[4] - 2.25*x[5] - 1.0;      dp_dx[1][4] = -1.25*x[1] + 1.25*x[3] + 1.25;      dp_dx[1][5] = -2.25*x[1] - 2.25*x[2] - 2.25*x[3] + 2.25;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = -1.00;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      
    dp_dx[3][0] = x[1] + x[2] + x[3];      dp_dx[3][1] = x[0] - 0.25*x[4] - 1.25*x[5];      dp_dx[3][2] = x[0] - 1.25*x[5];      dp_dx[3][3] = x[0] + 0.25*x[4] - 1.25*x[5];      dp_dx[3][4] = -0.25*x[1] + 0.25*x[3] + 0.25;      dp_dx[3][5] = -1.25*x[1] - 1.25*x[2] - 1.25*x[3] + 1.25;      
    dp_dx[4][0] = -x[1] -x[2] -x[3] + 1.0;      dp_dx[4][1] = -x[0] + x[5];      dp_dx[4][2] = -x[0] + x[5];      dp_dx[4][3] = -x[0] + x[5];      dp_dx[4][4] = 0.0;      dp_dx[4][5] = x[1] + x[2] + x[3] - 1.0;      
    dp_dx[5][0] = -2.0*x[1] -x[2] + 1.0;      dp_dx[5][1] = -2.0*x[0] + 1.25*x[4] + 1.25*x[5];      dp_dx[5][2] = -x[0] + 1.25*x[5];      dp_dx[5][3] = -1.25*x[4] + 1.25*x[5];      dp_dx[5][4] = 1.25*x[1] - 1.25*x[3] - 1.25;      dp_dx[5][5] = 1.25*x[1] + 1.25*x[2] + 1.25*x[3] - 1.25;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.00;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      
}


/**
    Endmember fraction of fper_S11
*/
void px_ig_fper(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

/** 
  update dpdpx matrix (biotite)
*/
void px_ig_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -2.*x[4]/3.0 + x[2]*x[0] - x[2] + x[3]*x[0] - x[3] + x[0]*x[1] - x[0] - x[1] + 1.0;
        p[1]           = -x[4]/3.0 + x[0];
        p[2]           = x[4] - x[2]*x[0] - x[3]*x[0] - x[0]*x[1];
        p[3]           = x[1];
        p[4]           = x[3];
        p[5]           = x[2];
}

/** 
  update px matrix (cordierite)
*/
void px_ig_cd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] - x[0] + 1.0;
        p[1]           = x[0];
        p[2]           = x[1];
}

/** 
  update px matrix (clinopyroxene)
*/
void px_ig_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = - x[8] - x[3] - x[2] - x[1] + 1.0;
        p[1]           = - x[4]*x[8] - x[4]*x[3] + x[4]*x[7] - x[4]*x[1] + x[4] - x[8]*x[0] - x[3]*x[0] + x[7]*x[0] - x[0]*x[1] + x[0];
        p[2]           = - x[6] - x[5] - 2.0*x[7] + x[1];
        p[3]           = x[6];
        p[4]           = x[5];
        p[5]           = 2.0*x[7];
        p[6]           = x[3];
        p[7]           = - x[4]*x[8] - x[4]*x[3] + x[4]*x[7] - x[4]*x[1] + x[4] - x[2]*x[0] + x[2];
        p[8]           = 2.0*x[4]*x[8] + 2.0*x[4]*x[3] - 2.0*x[4]*x[7] + 2.0*x[4]*x[1] - 2.0*x[4] + x[8]*x[0] + x[3]*x[0] + x[2]*x[0] - x[7]*x[0] + x[0]*x[1] - x[0];
        p[9]           = x[8];
}

/** 
  update px matrix (epidote)
*/
void px_ig_ep(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = - x[1] - x[0] + 1.0;
        p[1]           = 2.0*x[1];
        p[2]           = - x[1] + x[0];
}

/** 
  update px matrix (fluid)
*/
void px_ig_fl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = - x[0] - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] - x[9] + 1.0;
        p[1]           = x[1];
        p[2]           = x[0];
        p[3]           = x[2];
        p[4]           = x[3];
        p[5]           = x[4];
        p[6]           = x[5];
        p[7]           = x[6];
        p[8]           = x[7];
        p[9]           = x[8];
        p[10]           = x[9];
}


/** 
  update px matrix (garnet)
*/
void px_ig_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1]*x[0] - x[1] - x[3] - 4.0*x[4] - x[0] + 1.0;
        p[1]           = - x[1]*x[0] + x[0];
        p[2]           = x[1] - x[2];
        p[3]           = x[2];
        p[4]           = x[3];
        p[5]           = 4.0*x[4];
}

/** 
  update px matrix (hornblende)
*/
void px_ig_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -0.5*x[3] + x[5] - x[6] - x[7] - x[1] + x[2];
        p[1]           = -0.5*x[3] + x[6] + x[1] - x[2];
        p[2]           = - x[3]*x[4] + x[3];
        p[3]           = - x[6] + x[2];
        p[4]           = -1.5*x[8] + x[9]*x[6] + x[9]*x[7] + x[9]*x[1] - x[9] + x[5]*x[0] - x[5] + x[0]*x[2] - x[0] - x[2] + 1.0;
        p[5]           = -2.5*x[8] + 2.0*x[9]*x[6] + 2.0*x[9]*x[7] + 2.0*x[9]*x[1] - 2.0*x[9] + x[5]*x[0] - x[6]*x[0] - x[7]*x[0] - x[0]*x[1] + x[0]*x[2] + x[0];
        p[6]           = 2.5*x[8] - x[9]*x[6] - x[9]*x[7] - x[9]*x[1] + x[9] - x[5]*x[0] - x[0]*x[2];
        p[7]           = 1.5*x[8] - 2.0*x[9]*x[6] - 2.0*x[9]*x[7] - 2.0*x[9]*x[1] + 2.0*x[9] - x[5]*x[0] + x[6]*x[0] + x[7]*x[0] + x[0]*x[1] - x[0]*x[2];
        p[8]           = x[6];
        p[9]           = x[3]*x[4];
        p[10]           = x[7];
}


/** 
  update px matrix (ilm)
*/
void px_ig_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[2];
        p[1]           = -x[0]*x[1] + x[0] -x[2];
        p[2]           = 1.0 -x[0];
        p[3]           = -x[2] + x[3];
        p[4]           = x[0]*x[1] + x[2] -x[3];
}
  
/**
    Endmember fraction of liqHw
*/
void px_ig_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = - x[6] - x[3] - x[2] - x[10] - x[5] - x[4] - x[8] - x[1] - x[7] - x[0] + 0.25*x[9]*(-3.0*x[6] - 3.0*x[3] - 3.0*x[2] - 3.0*x[10] - 3.0*x[5] - 3.0*x[4] - 3.0*x[8] - 3.0*x[1] - 3.0*x[7] - 3.0*x[0] + 4.0) + 1.0;
        p[1]           = 0.75*x[1]*x[9] + x[1] - x[9];
        p[2]           = 0.75*x[0]*x[9] + x[0] - x[9];
        p[3]           = 0.75*x[2]*x[9] + x[2];
        p[4]           = 0.75*x[3]*x[9] + x[3];
        p[5]           = 0.75*x[4]*x[9] + x[4];
        p[6]           = 0.75*x[5]*x[9] + x[5];
        p[7]           = 0.75*x[6]*x[9] + x[6];
        p[8]           = 0.75*x[7]*x[9] + x[7];
        p[9]           = 0.75*x[8]*x[9] + x[8];
        p[10]           = x[9];
        p[11]           = 0.75*x[10]*x[9] + x[10];
}

void px_igmn_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -0.75*x[0]*x[9] - 1.0*x[0] - 0.75*x[10]*x[9] - 1.0*x[10] - 0.75*x[11]*x[9] - 1.0*x[11] - 0.75*x[1]*x[9] - 1.0*x[1] - 0.75*x[2]*x[9] - 1.0*x[2] - 0.75*x[3]*x[9] - 1.0*x[3] - 0.75*x[4]*x[9] - 1.0*x[4] - 0.75*x[5]*x[9] - 1.0*x[5] - 0.75*x[6]*x[9] - 1.0*x[6] - 0.75*x[7]*x[9] - 1.0*x[7] - 0.75*x[8]*x[9] - 1.0*x[8] + 1.0*x[9] + 1.0;
        p[1]           = 0.75*x[1]*x[9] + 1.0*x[1] - 1.0*x[9];
        p[2]           = 0.75*x[0]*x[9] + 1.0*x[0] - 1.0*x[9];
        p[3]           = 0.75*x[2]*x[9] + 1.0*x[2];
        p[4]           = 0.75*x[3]*x[9] + 1.0*x[3];
        p[5]           = 0.75*x[4]*x[9] + 1.0*x[4];
        p[6]           = 0.75*x[5]*x[9] + 1.0*x[5];
        p[7]           = 0.75*x[6]*x[9] + 1.0*x[6];
        p[8]           = 0.75*x[7]*x[9] + 1.0*x[7];
        p[9]           = 0.75*x[8]*x[9] + 1.0*x[8];
        p[10]           = 1.0*x[9];
        p[11]           = 0.75*x[10]*x[9] + 1.0*x[10];
        p[12]           = 0.75*x[11]*x[9] + 1.0*x[11];
}
/** 
  update px matrix (muscovite)
*/
void px_ig_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = - x[4] - x[2] - x[3] + x[1];
        p[1]           = x[0]*x[1] - x[0] - x[1] + 1.0;
        p[2]           = - x[0]*x[1] + x[0];
        p[3]           = x[3];
        p[4]           = x[4];
        p[5]           = x[2];
}

/** 
  update px matrix (olivine)
*/
void px_ig_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = - x[2] + x[0];
        p[2]           = - x[2] + x[1]*x[0] - x[1] - x[0] + 1.0;
        p[3]           = 2.0*x[2] - x[1]*x[0];
}

/** 
  update px matrix (orthopyroxene)
*/
void px_ig_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = - x[3]*x[7] + x[3]*x[5] - x[3]*x[1] + x[3] + x[2]*x[0] - x[2] + x[7]*x[0] - x[7] - x[0] - x[1] + 1.0;
        p[1]           = - x[3]*x[7] + x[3]*x[5] - x[3]*x[1] + x[3] - x[7]*x[0] + x[5]*x[0] - x[0]*x[1] + x[0];
        p[2]           = 2.0*x[3]*x[7] - 2.0*x[3]*x[5] + 2.0*x[3]*x[1] - 2.0*x[3] - x[2]*x[0] - x[5]*x[0] + x[0]*x[1];
        p[3]           = x[2];
        p[4]           = - x[6] - x[4] - 2.0*x[5] + x[1];
        p[5]           = x[6];
        p[6]           = 2.0*x[5];
        p[7]           = x[4];
        p[8]           = x[7];
}

/** 
  update px matrix (plagioclase 4T)
*/
void px_ig_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = - x[0] - x[1] + 1.0;
        p[1]           = x[0];
        p[2]           = x[1];
}

/** 
  update px matrix (spinel)
*/
void px_ig_spl(void *SS_ref_db, const double *x){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	double *p = d->p;

        p[0]           = -1./3.*x[0]*x[3] - 1./3.*x[0] -x[2] + 1./3.*x[3] + 2./3.*x[4] + 1./3.;
        p[1]           = -2./3.*x[0]*x[3] - 2./3.*x[0] + 2./3.*x[3] - 2./3.*x[4] + 2./3.;
        p[2]           = 1./3.*x[0]*x[3] + 1./3.*x[0] + 1./3.*x[1]*x[2] + 1./3.*x[1]*x[3] - 1./3.*x[1] -x[3] + 2./3.*x[5] + 2./3.*x[6];
        p[3]           = 2./3.*x[0]*x[3] + 2./3.*x[0] + 2./3.*x[1]*x[2] + 2./3.*x[1]*x[3] - 2./3.*x[1] -x[3] - 2./3.*x[5] - 2./3.*x[6];
        p[4]           = -1./3.*x[1]*x[2] - 1./3.*x[1]*x[3] + 1./3.*x[1] - 2./3.*x[6];
        p[5]           = -2./3.*x[1]*x[2] - 2./3.*x[1]*x[3] + 2./3.*x[1] + 2./3.*x[6];
        p[6]           = x[2];
        p[7]           = x[3];
}

 /**
    Endmember fraction of chl
*/
void px_ig_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + 0.25*x[1]*x[4] + 1.25*x[1]*x[5] + 1.25*x[2]*x[5] - 0.25*x[3]*x[4] + 1.25*x[3]*x[5] + 2.0*x[3] - 0.25*x[4] - 1.25*x[5];
        p[1]           = 3.0*x[0]*x[1] + 2.0*x[0]*x[2] + x[0]*x[3] - 2.0*x[0] - 1.25*x[1]*x[4] - 2.25*x[1]*x[5] -x[1] - 2.25*x[2]*x[5] -x[2] + 1.25*x[3]*x[4] - 2.25*x[3]*x[5] -x[3] + 1.25*x[4] + 2.25*x[5] + 1.0;
        p[2]           = x[1] -x[3];
        p[3]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] - 0.25*x[1]*x[4] - 1.25*x[1]*x[5] - 1.25*x[2]*x[5] + 0.25*x[3]*x[4] - 1.25*x[3]*x[5] + 0.25*x[4] + 1.25*x[5];
        p[4]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + x[0] + x[1]*x[5] + x[2]*x[5] + x[3]*x[5] -x[5];
        p[5]           = -2.0*x[0]*x[1] -x[0]*x[2] + x[0] + 1.25*x[1]*x[4] + 1.25*x[1]*x[5] + 1.25*x[2]*x[5] - 1.25*x[3]*x[4] + 1.25*x[3]*x[5] - 1.25*x[4] - 1.25*x[5];
        p[6]           = x[2];
}

  

 
/**
    Objective function of fper_S11
*/
double obj_ig_fper(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_ig_fper(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);

    sf[0]          =x[0];
    sf[1]          = 1.0 - x[0];

    mu[0]          = gb[0] + R*T*rlog((sf[1])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0])) + mu_Gex[1];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_fper(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/** 
  objective function of biotite
*/
double obj_ig_bi(unsigned  n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_bi(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] - x[0] - x[1] - x[2] - x[3] - 2.0/3.0*x[4] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[2] - x[0]*x[3] + x[0] + 2.0/3.0*x[4];
    sf[2]          = x[2];
    sf[3]          = x[3];
    sf[4]          = x[1];
    sf[5]          = -x[0] + 1.0/3.0*x[4] + 1.0;
    sf[6]          = x[0] - 1.0/3.0*x[4];
    sf[7]          = -0.5*x[1] - 0.5*x[2] + 0.5;
    sf[8]          = 0.5*x[1] + 0.5*x[2] + 0.5;
    sf[9]          = 1.0 - x[3];
    sf[10]          = x[3];
    
    
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    mu[0]          = gb[0] + R*T*rlog((4.0*sf[0]*cp_5_2p0*sf[7]*sf[8]*cp_9_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((4.0*sf[1]*cp_6_2p0*sf[7]*sf[8]*cp_9_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((4.0*sf[1]*cp_5_2p0*sf[7]*sf[8]*cp_9_2p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[4]*cp_5_2p0*cp_8_2p0*cp_9_2p0)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((4.0*cp_10_2p0*sf[3]*cp_5_2p0*sf[7]*sf[8] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[2]*cp_5_2p0*cp_8_2p0*cp_9_2p0 + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_bi(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
};

/** 
  objective function of cordierite
*/
double obj_ig_cd(unsigned  n, const double *x, double *grad, void *SS_ref_db) {

	SS_ref *d  = (SS_ref *) SS_ref_db;


	int n_em   = d->n_em;
	double P   = d->P;
	double T   = d->T;
	double R   = d->R;

	double *gb     = d->gb_lvl;
	double *mu_Gex = d->mu_Gex;
	double *sf     = d->sf;
	double *mu     = d->mu;

	px_ig_cd(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
	
    sf[0]           = x[0];
    sf[1]           = 1.0 - x[0];
    sf[2]           = x[1];
    sf[3]           = 1.0 - x[1];
    
	mu[0]            = R*T*rlog(( pow(sf[1], 2.0)*sf[3])) + gb[0]  + mu_Gex[0];
	mu[1]            = R*T*rlog(( pow(sf[0], 2.0)*sf[3])) + gb[1]  + mu_Gex[1];
	mu[2]            = R*T*rlog(( pow(sf[1], 2.0)*sf[2])) + gb[2]  + mu_Gex[2];

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

	if (grad){
	double *dfx    = d->dfx;
	double **dp_dx = d->dp_dx;
		dpdx_ig_cd(SS_ref_db,x);
		for (int i = 0; i < (d->n_xeos); i++){
		   dfx[i] = 0.0;
		   for (int j = 0; j < n_em; j++){
			   dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
		   }
		   grad[i] = creal(dfx[i]);
		}
	}

	return d->df;
};

/** 
  objective function of clinopyroxene
*/
double obj_ig_cpx(unsigned n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_cpx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] + x[0]*x[3] - x[0]*x[7] + x[0]*x[8] - x[0] + x[1]*x[4] - x[1] + x[3]*x[4] - x[3] - x[4]*x[7] + x[4]*x[8] - x[4] + x[7] - x[8] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[3] + x[0]*x[7] - x[0]*x[8] + x[0] - x[1]*x[4] - x[3]*x[4] + x[4]*x[7] - x[4]*x[8] + x[4];
    sf[2]          = x[1] + x[3] - x[5] - x[6] - 2.0*x[7] + x[8];
    sf[3]          = x[5];
    sf[4]          = x[6];
    sf[5]          = x[7];
    sf[6]          = -x[0]*x[2] - x[1]*x[4] + x[2] - x[3]*x[4] + x[4]*x[7] - x[4]*x[8] + x[4];
    sf[7]          = x[0]*x[2] + x[1]*x[4] + x[3]*x[4] - x[4]*x[7] + x[4]*x[8] - x[4];
    sf[8]          = -x[2] - x[3] - x[8] + 1.0;
    sf[9]          = x[3];
    sf[10]          = x[8];
    sf[11]          = 1.0 - 0.5*x[1];
    sf[12]          = 0.5*x[1];
    
    
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cp_12_0p25 = cpow(sf[12], 0.25);
    double complex cs_11 = csqrt(sf[11]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cs_11*sf[8])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_11*sf[1]*sf[7])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[2]*sf[8])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[4]*sf[8] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[3]*sf[8] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.8284*cs_0*cp_11_0p25*cp_12_0p25*cs_5*sf[8] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((cs_11*sf[2]*sf[9] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cs_11*sf[6])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cs_11*sf[7])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((sf[10]*cs_11*sf[2] + d_em[9])) + mu_Gex[9];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

	for (int k = 0; k < n_em; k++){
		d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
	}

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_cpx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
				dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/** 
  objective function of epidote
*/
double obj_ig_ep(unsigned  n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_ep(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0] - x[1];
    sf[1]          = -x[0] + x[1] + 1.0;
    sf[2]          = x[0] + x[1];
    sf[3]          = -x[0] - x[1] + 1.0;
    
    mu[0]          = gb[0] + R*T*rlog((sf[1]*sf[3])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[2] + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[2] + d_em[2])) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_ep(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
};

/** 
  objective function of fluid
*/
double obj_ig_fl(unsigned  n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_fl(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = -x[0] - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] - x[9] + 1.0;
    sf[1]          = x[1];
    sf[2]          = x[0];
    sf[3]          = x[2];
    sf[4]          = x[3];
    sf[5]          = x[4];
    sf[6]          = x[5];
    sf[7]          = x[6];
    sf[8]          = x[7];
    sf[9]          = x[8];
    sf[10]          = x[9];
    sf[11]          = 1.0 - x[9];
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[11])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[11]*sf[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[11]*sf[2] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[11]*sf[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[11]*sf[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[11]*sf[5] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[11]*sf[6]+d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[11]*sf[7]+d_em[7])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[11]*sf[8]+d_em[8])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((sf[11]*sf[9]+d_em[9])) + mu_Gex[9];
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    mu[10]          = gb[10] + R*T*rlog((cp_10_2p0)) + mu_Gex[10];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_fl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/** 
  objective function of garnet
*/
double obj_ig_g(unsigned   n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_g(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[0]*x[1] + x[0];
    sf[2]          = x[1];
    sf[3]          = -x[2] - x[3] - 2.0*x[4] + 1.0;
    sf[4]          = x[3];
    sf[5]          = x[2];
    sf[6]          = x[4];
    sf[7]          = x[4];
    
    
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_7 = csqrt(sf[7]);
    mu[0]          = gb[0] + R*T*rlog((cp_0_3p0*cp_3_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_3p0*cp_3_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_2_3p0*cp_3_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_2_3p0*cp_5_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cp_0_3p0*cp_4_2p0 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((8.0*cp_0_3p0*sf[3]*cs_6*cs_7 + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/** 
  objective function of hornblende
*/
double obj_ig_amp(unsigned  n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_amp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[3];
    sf[1]          = -x[3]*x[4] + x[3];
    sf[2]          = x[3]*x[4];
    sf[3]          = -x[0] + x[8] + 1.0;
    sf[4]          = x[0] - x[8];
    sf[5]          = x[0]*x[1] + x[0]*x[6] + x[0]*x[7] - x[0] - x[1]*x[9] - x[1] - x[6]*x[9] - x[6] - x[7]*x[9] - x[7] + x[9] + 1.0;
    sf[6]          = -x[0]*x[1] - x[0]*x[6] - x[0]*x[7] + x[0] + x[1]*x[9] + x[6]*x[9] + x[7]*x[9] - x[9];
    sf[7]          = x[1];
    sf[8]          = x[6];
    sf[9]          = x[7];
    sf[10]          = x[5];
    sf[11]          = x[0]*x[2] + x[0]*x[5] - x[0] + x[1]*x[9] - x[2] - x[5] + x[6]*x[9] + x[7]*x[9] - 1.5*x[8] - x[9] + 1.0;
    sf[12]          = -x[0]*x[2] - x[0]*x[5] + x[0] - x[1]*x[9] - x[6]*x[9] - x[7]*x[9] + 1.5*x[8] + x[9];
    sf[13]          = x[2];
    sf[14]          = -0.5*x[1] + 0.5*x[2] - 0.25*x[3] - 0.5*x[6] - 0.5*x[7] + 1.0;
    sf[15]          = 0.5*x[1] - 0.5*x[2] + 0.25*x[3] + 0.5*x[6] + 0.5*x[7];
    sf[16]          = 1.0 - x[7];
    sf[17]          = x[7];
    
    
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_16_2p0 = cpow(sf[16], 2.0);
    double complex cp_3_3p0 = cpow(sf[3], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_7_2p0 = cpow(sf[7], 2.0);
    double complex cp_13_2p0 = cpow(sf[13], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_12_2p0 = cpow(sf[12], 2.0);
    double complex cp_4_3p0 = cpow(sf[4], 3.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_17_2p0 = cpow(sf[17], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cs_14 = csqrt(sf[14]);
    double complex cs_15 = csqrt(sf[15]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_10_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_5_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[0]*cp_10_2p0*cs_14*cs_15*cp_16_2p0*cp_3_3p0*cp_7_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((8.0*cp_10_2p0*cs_14*cs_15*cp_16_2p0*sf[1]*cp_3_3p0*sf[5]*sf[7])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cp_13_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_7_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*cp_11_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_5_2p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_4_3p0*cp_6_2p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_6_2p0)) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_4_3p0*cp_5_2p0)) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cp_13_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_8_2p0 + d_em[8])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((8.0*cp_10_2p0*cs_14*cs_15*cp_16_2p0*sf[2]*cp_3_3p0*sf[5]*sf[7] + d_em[9])) + mu_Gex[9];
    mu[10]         = gb[10] + R*T*rlog((2.0*sf[0]*cp_10_2p0*cs_14*cs_15*cp_17_2p0*cp_3_3p0*cp_9_2p0 + d_em[10])) + mu_Gex[10];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

	for (int k = 0; k < n_em; k++){
		d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
	}

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_amp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
				dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

 
  
/** 
  objective function of ilmenite
*/
double obj_ig_ilm(unsigned n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_ilm(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = -0.5*x[0]*x[1] + 0.5*x[0] + 0.5*x[2];
    sf[1]          = 0.5*x[0] - 0.5*x[3];
    sf[2]          = 1.0 - x[0];
    sf[3]          = 0.5*x[0]*x[1] - 0.5*x[2] + 0.5*x[3];
    sf[4]          = -0.5*x[0]*x[1] + 0.5*x[0] - 0.5*x[2];
    sf[5]          = 0.5*x[0] + 0.5*x[3];
    sf[6]          = 1.0 - x[0];
    sf[7]          = 0.5*x[0]*x[1] + 0.5*x[2] - 0.5*x[3];
    
    double complex cp_0_0p25 = cpow(sf[0], 0.25);
    double complex cp_1_0p25 = cpow(sf[1], 0.25);
    double complex cp_4_0p25 = cpow(sf[4], 0.25);
    double complex cp_5_0p25 = cpow(sf[5], 0.25);
    double complex cp_3_0p25 = cpow(sf[3], 0.25);
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_2 = csqrt(sf[2]);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_3 = csqrt(sf[3]);
    mu[0]          = gb[0] + R*T*rlog((cs_0*cs_5 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*cp_0_0p25*cp_1_0p25*cp_4_0p25*cp_5_0p25 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cs_2*cs_6 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cs_3*cs_5 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((2.0*cp_1_0p25*cp_3_0p25*cp_5_0p25*cp_7_0p25 + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_ilm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
   

   
/**
    Objective function of liqHw
*/
double obj_ig_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_liq(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = - x[6] - x[3] - x[2] - x[10] - x[5] - x[4] - x[8] - x[1] - x[7] - x[0] + 0.25*x[9]*(-3.0*x[6] - 3.0*x[3] - 3.0*x[2] - 3.0*x[10] - 3.0*x[5] - 3.0*x[4] - 3.0*x[8] - 3.0*x[1] - 3.0*x[7] - 3.0*x[0] + 4.0) + 1.0;
    sf[1]          = 0.75*x[1]*x[9] + x[1] - x[9];
    sf[2]          = 0.75*x[0]*x[9] + x[0] - x[9];
    sf[3]          = 0.75*x[4]*x[9] + x[4];
    sf[4]          = 0.75*x[5]*x[9] + x[5];
    sf[5]          = 0.75*x[6]*x[9] + x[6];
    sf[6]          = 0.75*x[7]*x[9] + x[7];
    sf[7]          = 0.75*x[8]*x[9] + x[8];
    sf[8]          = x[9];
    sf[9]          = x[3] + x[2] + 0.75*x[9]*(x[3] + x[2]);
    sf[10]          = -0.75*x[10]*x[9] - x[10] + 1.0;
    sf[11]          = 4.0*x[2]*(0.75*x[9] + 1.0);
    sf[12]          = 4.0*x[3]*(0.75*x[9] + 1.0);
    sf[13]          = x[0]*(0.75*x[9] + 1.0) - x[9];
    sf[14]          = x[1]*(0.75*x[9] + 1.0) - x[9];
    sf[15]          = -2.0*x[9] + (0.75*x[9] + 1.0)*(4.0*x[3] + 4.0*x[2] + x[1] + x[0]);
    sf[16]          = x[10]*(0.75*x[9] + 1.0);
    sf[17]          = -0.75*x[10]*x[9] - x[10] + 1.0;

    
    double complex cp_17_2p0 = cpow(sf[17], 2.0);
    double complex cp_11_4p0 = cpow(sf[11], 4.0);
    double complex cp_15_m4p0 = cpow(sf[15], -4.0);
    double complex cp_12_4p0 = cpow(sf[12], 4.0);
    double complex cp_16_2p0 = cpow(sf[16], 2.0);
    mu[0]          = R*T*rlog((sf[0]*1.0/sf[10]*cp_17_2p0)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[14]*sf[1]*1.0/sf[15]*1.0/sf[10]*cp_17_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[13]*sf[2]*1.0/sf[15]*1.0/sf[10]*cp_17_2p0 + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_11_4p0*sf[9]*cp_15_m4p0*1.0/sf[10]*cp_17_2p0)) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((cp_12_4p0*sf[9]*cp_15_m4p0*1.0/sf[10]*cp_17_2p0)) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((sf[3]*1.0/sf[10]*cp_17_2p0 + d_em[5])) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((sf[4]*1.0/sf[10]*cp_17_2p0 + d_em[6])) + gb[6] + mu_Gex[6];
    mu[7]          = R*T*rlog((sf[5]*1.0/sf[10]*cp_17_2p0 + d_em[7])) + gb[7] + mu_Gex[7];
    mu[8]          = R*T*rlog((sf[6]*1.0/sf[10]*cp_17_2p0 + d_em[8])) + gb[8] + mu_Gex[8];
    mu[9]          = R*T*rlog((sf[7]*1.0/sf[10]*cp_17_2p0 + d_em[9])) + gb[9] + mu_Gex[9];
    mu[10]          = R*T*rlog((sf[8]*1.0/sf[10]*cp_17_2p0 + d_em[10])) + gb[10] + mu_Gex[10];
    mu[11]          = R*T*rlog((cp_16_2p0 +  d_em[11])) + gb[11] + mu_Gex[11];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_liq(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

double obj_igmn_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igmn_liq(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -0.75*x[0]*x[9] - 1.0*x[0] - 0.75*x[10]*x[9] - 1.0*x[10] - 0.75*x[11]*x[9] - 1.0*x[11] - 0.75*x[1]*x[9] - 1.0*x[1] - 0.75*x[2]*x[9] - 1.0*x[2] - 0.75*x[3]*x[9] - 1.0*x[3] - 0.75*x[4]*x[9] - 1.0*x[4] - 0.75*x[5]*x[9] - 1.0*x[5] - 0.75*x[6]*x[9] - 1.0*x[6] - 0.75*x[7]*x[9] - 1.0*x[7] - 0.75*x[8]*x[9] - 1.0*x[8] + 1.0*x[9] + 1.0;
    sf[1]          = 0.75*x[1]*x[9] + 1.0*x[1] - 1.0*x[9];
    sf[2]          = 0.75*x[0]*x[9] + 1.0*x[0] - 1.0*x[9];
    sf[3]          = 0.75*x[4]*x[9] + 1.0*x[4];
    sf[4]          = 0.75*x[5]*x[9] + 1.0*x[5];
    sf[5]          = 0.75*x[6]*x[9] + 1.0*x[6];
    sf[6]          = 0.75*x[7]*x[9] + 1.0*x[7];
    sf[7]          = 0.75*x[8]*x[9] + 1.0*x[8];
    sf[8]          = 1.0*x[9];
    sf[9]          = 0.75*x[11]*x[9] + 1.0*x[11] + 0.75*x[2]*x[9] + 1.0*x[2] + 0.75*x[3]*x[9] + 1.0*x[3];
    sf[10]          = -0.75*x[10]*x[9] - 1.0*x[10] + 1.0;
    sf[11]          = 3.0*x[2]*x[9] + 4.0*x[2];
    sf[12]          = 3.0*x[3]*x[9] + 4.0*x[3];
    sf[13]          = 0.75*x[0]*x[9] + 1.0*x[0] - 1.0*x[9];
    sf[14]          = 0.75*x[1]*x[9] + 1.0*x[1] - 1.0*x[9];
    sf[15]          = 0.75*x[0]*x[9] + 1.0*x[0] + 3.0*x[11]*x[9] + 4.0*x[11] + 0.75*x[1]*x[9] + 1.0*x[1] + 3.0*x[2]*x[9] + 4.0*x[2] + 3.0*x[3]*x[9] + 4.0*x[3] - 2.0*x[9];
    sf[16]          = 0.75*x[10]*x[9] + 1.0*x[10];
    sf[17]          = -0.75*x[10]*x[9] - 1.0*x[10] + 1.0;
    sf[18]          = 3.0*x[11]*x[9] + 4.0*x[11];

    
    double complex cp_17_2p0 = cpow(sf[17], 2.0);
    double complex cp_11_4p0 = cpow(sf[11], 4.0);
    double complex cp_15_m4p0 = cpow(sf[15], -4.0);
    double complex cp_12_4p0 = cpow(sf[12], 4.0);
    double complex cp_16_2p0 = cpow(sf[16], 2.0);
    double complex cp_18_4p0 = cpow(sf[18], 4.0);
    mu[0]          = R*T*rlog((sf[0]*1.0/sf[10]*cp_17_2p0)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[14]*sf[1]*1.0/sf[15]*1.0/sf[10]*cp_17_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[13]*sf[2]*1.0/sf[15]*1.0/sf[10]*cp_17_2p0 + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_11_4p0*sf[9]*cp_15_m4p0*1.0/sf[10]*cp_17_2p0)) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((cp_12_4p0*sf[9]*cp_15_m4p0*1.0/sf[10]*cp_17_2p0)) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((sf[3]*1.0/sf[10]*cp_17_2p0 + d_em[5])) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((sf[4]*1.0/sf[10]*cp_17_2p0 + d_em[6])) + gb[6] + mu_Gex[6];
    mu[7]          = R*T*rlog((sf[5]*1.0/sf[10]*cp_17_2p0 + d_em[7])) + gb[7] + mu_Gex[7];
    mu[8]          = R*T*rlog((sf[6]*1.0/sf[10]*cp_17_2p0 + d_em[8])) + gb[8] + mu_Gex[8];
    mu[9]          = R*T*rlog((sf[7]*1.0/sf[10]*cp_17_2p0 + d_em[9])) + gb[9] + mu_Gex[9];
    mu[10]          = R*T*rlog((sf[8]*1.0/sf[10]*cp_17_2p0 + d_em[10])) + gb[10] + mu_Gex[10];
    mu[11]          = R*T*rlog((cp_16_2p0 +  d_em[11])) + gb[11] + mu_Gex[11];
    mu[12]          = R*T*rlog((cp_18_4p0*sf[9]*cp_15_m4p0*1.0/sf[10]*cp_17_2p0 + d_em[12])) + gb[12] + mu_Gex[12];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igmn_liq(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

void p2x_igaw_liq(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[10]  = d->p[10];
    d->iguess[11]  = d->p[11];
    d->iguess[12]  = d->p[12];
    d->iguess[13]  = d->p[13];
    d->iguess[3]   = 1.0*d->p[4]/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[2]   = 0.25*(2.0*d->p[12] + 4.0*d->p[3])/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[6]   = 1.0*d->p[7]/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[5]   = 1.0*d->p[6]/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[4]   = 0.25*(4.0*d->p[11] + 4.0*d->p[5])/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[7]   = 1.0*d->p[8]/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[8]   = 0.25*(4.0*d->p[9] + 4.0*d->p[13])/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[0]   = 0.25*(4.0*d->p[10] + 4.0*d->p[2])/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[1]   = 0.25*(4.0*d->p[10] + 2.0*d->p[11] + 2.0*d->p[13] + 4.0*d->p[1])/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    d->iguess[9]  = 1.0*d->p[14]/(0.75*d->p[10] + 0.75*d->p[11] - 0.25*d->p[12] + 0.75*d->p[13] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

void px_igaw_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -1.0*x[0] + 0.25*x[10]*(-3.0*x[0] - 3.0*x[1] - 3.0*x[2] - 3.0*x[3] - 3.0*x[4] - 3.0*x[5] - 3.0*x[6] - 3.0*x[7] - 3.0*x[8] - 3.0*x[9] + 4.0) + 0.25*x[11]*(-3.0*x[0] - 3.0*x[1] - 3.0*x[2] - 3.0*x[3] - 3.0*x[4] - 3.0*x[5] - 3.0*x[6] - 3.0*x[7] - 3.0*x[8] - 3.0*x[9] + 2.0) + 0.25*x[12]*(x[0] + x[1] + x[2] + x[3] + x[4] + x[5] + x[6] + x[7] + x[8] + x[9] - 2.0) + 0.25*x[13]*(-3.0*x[0] - 3.0*x[1] - 3.0*x[2] - 3.0*x[3] - 3.0*x[4] - 3.0*x[5] - 3.0*x[6] - 3.0*x[7] - 3.0*x[8] - 3.0*x[9] + 2.0) - 1.0*x[1] - 1.0*x[2] - 1.0*x[3] - 1.0*x[4] - 1.0*x[5] - 1.0*x[6] - 1.0*x[7] - 1.0*x[8] - 1.0*x[9] + 1.0;
        p[1]           = 0.75*x[10]*x[1] - 1.0*x[10] + 0.75*x[11]*x[1] - 0.5*x[11] - 0.25*x[12]*x[1] + 0.75*x[13]*x[1] - 0.5*x[13] + x[1];
        p[2]           = 0.75*x[0]*x[10] + 0.75*x[0]*x[11] - 0.25*x[0]*x[12] + 0.75*x[0]*x[13] + x[0] - 1.0*x[10];
        p[3]           = 0.75*x[10]*x[2] + 0.75*x[11]*x[2] - 0.25*x[12]*x[2] - 0.5*x[12] + 0.75*x[13]*x[2] + x[2];
        p[4]           = 0.75*x[10]*x[3] + 0.75*x[11]*x[3] - 0.25*x[12]*x[3] + 0.75*x[13]*x[3] + x[3];
        p[5]           = 0.75*x[10]*x[4] + 0.75*x[11]*x[4] - 1.0*x[11] - 0.25*x[12]*x[4] + 0.75*x[13]*x[4] + x[4];
        p[6]           = 0.75*x[10]*x[5] + 0.75*x[11]*x[5] - 0.25*x[12]*x[5] + 0.75*x[13]*x[5] + x[5];
        p[7]           = 0.75*x[10]*x[6] + 0.75*x[11]*x[6] - 0.25*x[12]*x[6] + 0.75*x[13]*x[6] + x[6];
        p[8]           = 0.75*x[10]*x[7] + 0.75*x[11]*x[7] - 0.25*x[12]*x[7] + 0.75*x[13]*x[7] + x[7];
        p[9]           = 0.75*x[10]*x[8] + 0.75*x[11]*x[8] - 0.25*x[12]*x[8] + 0.75*x[13]*x[8] - 1.0*x[13] + x[8];
        p[10]           = x[10];
        p[11]           = x[11];
        p[12]           = x[12];
        p[13]           = x[13];
        p[14]           = 0.75*x[10]*x[9] + 0.75*x[11]*x[9] - 0.25*x[12]*x[9] + 0.75*x[13]*x[9] + x[9];
}

void dpdx_igaw_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][1] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][2] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][3] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][4] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][5] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][6] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][7] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][8] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][9] = -0.75*x[10] - 0.75*x[11] + 0.25*x[12] - 0.75*x[13] - 1.0;      dp_dx[0][10] = -0.75*x[0] - 0.75*x[1] - 0.75*x[2] - 0.75*x[3] - 0.75*x[4] - 0.75*x[5] - 0.75*x[6] - 0.75*x[7] - 0.75*x[8] - 0.75*x[9] + 1.0;      dp_dx[0][11] = -0.75*x[0] - 0.75*x[1] - 0.75*x[2] - 0.75*x[3] - 0.75*x[4] - 0.75*x[5] - 0.75*x[6] - 0.75*x[7] - 0.75*x[8] - 0.75*x[9] + 0.5;      dp_dx[0][12] = 0.25*x[0] + 0.25*x[1] + 0.25*x[2] + 0.25*x[3] + 0.25*x[4] + 0.25*x[5] + 0.25*x[6] + 0.25*x[7] + 0.25*x[8] + 0.25*x[9] - 0.5;      dp_dx[0][13] = -0.75*x[0] - 0.75*x[1] - 0.75*x[2] - 0.75*x[3] - 0.75*x[4] - 0.75*x[5] - 0.75*x[6] - 0.75*x[7] - 0.75*x[8] - 0.75*x[9] + 0.5;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = 0.0;      dp_dx[1][10] = 0.75*x[1] - 1.0;      dp_dx[1][11] = 0.75*x[1] - 0.5;      dp_dx[1][12] = -0.25*x[1];      dp_dx[1][13] = 0.75*x[1] - 0.5;      
    dp_dx[2][0] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = 0.0;      dp_dx[2][10] = 0.75*x[0] - 1.0;      dp_dx[2][11] = 0.75*x[0];      dp_dx[2][12] = -0.25*x[0];      dp_dx[2][13] = 0.75*x[0];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = 0.0;      dp_dx[3][10] = 0.75*x[2];      dp_dx[3][11] = 0.75*x[2];      dp_dx[3][12] = -0.25*x[2] - 0.5;      dp_dx[3][13] = 0.75*x[2];      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      dp_dx[4][9] = 0.0;      dp_dx[4][10] = 0.75*x[3];      dp_dx[4][11] = 0.75*x[3];      dp_dx[4][12] = -0.25*x[3];      dp_dx[4][13] = 0.75*x[3];      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 0.0;      dp_dx[5][8] = 0.0;      dp_dx[5][9] = 0.0;      dp_dx[5][10] = 0.75*x[4];      dp_dx[5][11] = 0.75*x[4] - 1.0;      dp_dx[5][12] = -0.25*x[4];      dp_dx[5][13] = 0.75*x[4];      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      dp_dx[6][9] = 0.0;      dp_dx[6][10] = 0.75*x[5];      dp_dx[6][11] = 0.75*x[5];      dp_dx[6][12] = -0.25*x[5];      dp_dx[6][13] = 0.75*x[5];      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[7][7] = 0.0;      dp_dx[7][8] = 0.0;      dp_dx[7][9] = 0.0;      dp_dx[7][10] = 0.75*x[6];      dp_dx[7][11] = 0.75*x[6];      dp_dx[7][12] = -0.25*x[6];      dp_dx[7][13] = 0.75*x[6];      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = 0.0;      dp_dx[8][10] = 0.75*x[7];      dp_dx[8][11] = 0.75*x[7];      dp_dx[8][12] = -0.25*x[7];      dp_dx[8][13] = 0.75*x[7];      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[9][9] = 0.0;      dp_dx[9][10] = 0.75*x[8];      dp_dx[9][11] = 0.75*x[8];      dp_dx[9][12] = -0.25*x[8];      dp_dx[9][13] = 0.75*x[8] - 1.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 0.0;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 0.0;      dp_dx[10][10] = 1.00000000000000;      dp_dx[10][11] = 0.0;      dp_dx[10][12] = 0.0;      dp_dx[10][13] = 0.0;      
    dp_dx[11][0] = 0.0;      dp_dx[11][1] = 0.0;      dp_dx[11][2] = 0.0;      dp_dx[11][3] = 0.0;      dp_dx[11][4] = 0.0;      dp_dx[11][5] = 0.0;      dp_dx[11][6] = 0.0;      dp_dx[11][7] = 0.0;      dp_dx[11][8] = 0.0;      dp_dx[11][9] = 0.0;      dp_dx[11][10] = 0.0;      dp_dx[11][11] = 1.00000000000000;      dp_dx[11][12] = 0.0;      dp_dx[11][13] = 0.0;      
    dp_dx[12][0] = 0.0;      dp_dx[12][1] = 0.0;      dp_dx[12][2] = 0.0;      dp_dx[12][3] = 0.0;      dp_dx[12][4] = 0.0;      dp_dx[12][5] = 0.0;      dp_dx[12][6] = 0.0;      dp_dx[12][7] = 0.0;      dp_dx[12][8] = 0.0;      dp_dx[12][9] = 0.0;      dp_dx[12][10] = 0.0;      dp_dx[12][11] = 0.0;      dp_dx[12][12] = 1.00000000000000;      dp_dx[12][13] = 0.0;      
    dp_dx[13][0] = 0.0;      dp_dx[13][1] = 0.0;      dp_dx[13][2] = 0.0;      dp_dx[13][3] = 0.0;      dp_dx[13][4] = 0.0;      dp_dx[13][5] = 0.0;      dp_dx[13][6] = 0.0;      dp_dx[13][7] = 0.0;      dp_dx[13][8] = 0.0;      dp_dx[13][9] = 0.0;      dp_dx[13][10] = 0.0;      dp_dx[13][11] = 0.0;      dp_dx[13][12] = 0.0;      dp_dx[13][13] = 1.00000000000000;      
    dp_dx[14][0] = 0.0;      dp_dx[14][1] = 0.0;      dp_dx[14][2] = 0.0;      dp_dx[14][3] = 0.0;      dp_dx[14][4] = 0.0;      dp_dx[14][5] = 0.0;      dp_dx[14][6] = 0.0;      dp_dx[14][7] = 0.0;      dp_dx[14][8] = 0.0;      dp_dx[14][9] = 0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0;      dp_dx[14][10] = 0.75*x[9];      dp_dx[14][11] = 0.75*x[9];      dp_dx[14][12] = -0.25*x[9];      dp_dx[14][13] = 0.75*x[9];      
}

double obj_igaw_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igaw_liq(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);

    sf[0]          = -x[0] + 0.25*x[10]*(-3.0*x[0] - 3.0*x[1] - 3.0*x[2] - 3.0*x[3] - 3.0*x[4] - 3.0*x[5] - 3.0*x[6] - 3.0*x[7] - 3.0*x[8] - 3.0*x[9] + 4.0) + 0.25*x[11]*(-3.0*x[0] - 3.0*x[1] - 3.0*x[2] - 3.0*x[3] - 3.0*x[4] - 3.0*x[5] - 3.0*x[6] - 3.0*x[7] - 3.0*x[8] - 3.0*x[9] + 2.0) + 0.25*x[12]*(x[0] + x[1] + x[2] + x[3] + x[4] + x[5] + x[6] + x[7] + x[8] + x[9] - 2.0) + 0.25*x[13]*(-3.0*x[0] - 3.0*x[1] - 3.0*x[2] - 3.0*x[3] - 3.0*x[4] - 3.0*x[5] - 3.0*x[6] - 3.0*x[7] - 3.0*x[8] - 3.0*x[9] + 2.0) - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] - x[9] + 1.0;
    sf[1]          = 0.75*x[10]*x[1] - x[10] + 0.75*x[11]*x[1] - 0.5*x[11] - 0.25*x[12]*x[1] + 0.75*x[13]*x[1] - 0.5*x[13] + 1.0*x[1];
    sf[2]          = 0.75*x[0]*x[10] + 0.75*x[0]*x[11] - 0.25*x[0]*x[12] + 0.75*x[0]*x[13] + 1.0*x[0] - x[10];
    sf[3]          = 0.75*x[10]*x[4] + 0.75*x[11]*x[4] - x[11] - 0.25*x[12]*x[4] + 0.75*x[13]*x[4] + 1.0*x[4];
    sf[4]          = 0.75*x[10]*x[5] + 0.75*x[11]*x[5] - 0.25*x[12]*x[5] + 0.75*x[13]*x[5] + 1.0*x[5];
    sf[5]          = 0.75*x[10]*x[6] + 0.75*x[11]*x[6] - 0.25*x[12]*x[6] + 0.75*x[13]*x[6] + 1.0*x[6];
    sf[6]          = 0.75*x[10]*x[7] + 0.75*x[11]*x[7] - 0.25*x[12]*x[7] + 0.75*x[13]*x[7] + 1.0*x[7];
    sf[7]          = 0.75*x[10]*x[8] + 0.75*x[11]*x[8] - 0.25*x[12]*x[8] + 0.75*x[13]*x[8] - x[13] + 1.0*x[8];
    sf[8]          = 1.0*x[11];
    sf[9]          = 1.0*x[10];
    sf[10]          = 1.0*x[12];
    sf[11]          = 1.0*x[13];
    sf[12]          = 0.75*x[10]*(x[2] + x[3]) + 0.75*x[11]*(x[2] + x[3]) - 0.25*x[12]*(x[2] + x[3]) - 0.5*x[12] + 0.75*x[13]*(x[2] + x[3]) + 1.0*x[2] + 1.0*x[3];
    sf[13]          = -0.75*x[10]*x[9] - 0.75*x[11]*x[9] + 0.25*x[12]*x[9] - 0.75*x[13]*x[9] - x[9] + 1.0;
    sf[14]          = 0.75*x[10]*x[9] + 0.75*x[11]*x[9] - 0.25*x[12]*x[9] + 0.75*x[13]*x[9] + 1.0*x[9];
    sf[15]          = -0.75*x[10]*x[9] - 0.75*x[11]*x[9] + 0.25*x[12]*x[9] - 0.75*x[13]*x[9] - x[9] + 1.0;
    sf[16]          = -2.0*x[12] + 4.0*x[2]*(0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0);
    sf[17]          = 4.0*x[3]*(0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0);
    sf[18]          = 1.0*x[0]*(0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0) - x[10];
    sf[19]          = -x[10] - 0.5*x[11] - 0.5*x[13] + 1.0*x[1]*(0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0);
    sf[20]          = -2.0*x[10] - 0.5*x[11] - 2.0*x[12] - 0.5*x[13] + 1.0*(x[0] + x[1] + 4.0*x[2] + 4.0*x[3])*(0.75*x[10] + 0.75*x[11] - 0.25*x[12] + 0.75*x[13] + 1.0);
    
    
    double complex cp_15_2p0 = cpow(sf[15], 2.0);
    double complex cp_16_4p0 = cpow(sf[16], 4.0);
    double complex cp_20_m4p0 = cpow(sf[20], -4.0);
    double complex cp_17_4p0 = cpow(sf[17], 4.0);
    double complex cp_14_2p0 = cpow(sf[14], 2.0);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*1.0/sf[13]*cp_15_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[19]*sf[1]*1.0/sf[20])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[18]*1.0/sf[20]*sf[2] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[12]*1.0/sf[13]*cp_15_2p0*cp_16_4p0*cp_20_m4p0)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[12]*1.0/sf[13]*cp_15_2p0*cp_17_4p0*cp_20_m4p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[3] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[4]  + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[5]  + d_em[7])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[6]  + d_em[8])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[7]  + d_em[9])) + mu_Gex[9];
    mu[10]          = gb[10] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[9] + d_em[10])) + mu_Gex[10];
    mu[11]          = gb[11] + R*T*rlog((1.0/sf[13]*cp_15_2p0*sf[8] + d_em[11])) + mu_Gex[11];
    mu[12]          = gb[12] + R*T*rlog((sf[10]*1.0/sf[13]*cp_15_2p0)) + mu_Gex[12];
    mu[13]          = gb[13] + R*T*rlog((sf[11]*1.0/sf[13]*cp_15_2p0  + d_em[13])) + mu_Gex[13];
    mu[14]          = gb[14] + R*T*rlog((cp_14_2p0  + d_em[14])) + mu_Gex[14];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igaw_liq(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}


/** 
  objective function of muscovite
*/
double obj_ig_mu(unsigned  n, const double *x, double *grad, void *SS_ref_db) {

	SS_ref *d  = (SS_ref *) SS_ref_db;


	int n_em   = d->n_em;
	double P   = d->P;
	double T   = d->T;
	double R   = d->R;

	double *gb     = d->gb_lvl;
	double *mat_phi= d->mat_phi;
	double *mu_Gex = d->mu_Gex;
	double *sf     = d->sf;
	double *mu     = d->mu;
	double *d_em   = d->d_em;

	px_ig_mu(SS_ref_db,x);

	d->sum_v = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->sum_v += d->p[i]*d->v[i];
	}
	for (int i = 0; i < d->n_em; i++){
		d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
	}

    mu_Gex_asym_n2(d, mu_Gex);
	
    sf[0]           = -x[4] - x[3] + 1.0;
    sf[1]           = x[3];
    sf[2]           = x[4];
    sf[3]           = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[4]           = -x[0]*x[1] + x[0];
    sf[5]           = x[1];
    sf[6]           = 1.0 - x[2];
    sf[7]           = x[2];
    sf[8]           = -0.5*x[4] - 0.5*x[1] + 1.0;
    sf[9]           = 0.5*x[4] + 0.5*x[1];
	
	mu[0]          = R*T*rlog((4.0*sf[0]*sf[5]*sf[6]*sf[8]*sf[9]))  + gb[0] + mu_Gex[0];
	mu[1]          = R*T*rlog((sf[0]*sf[3]*sf[6]*cpow(sf[8], 2.0))) + gb[1] + mu_Gex[1];
	mu[2]          = R*T*rlog((sf[0]*sf[4]*sf[6]*cpow(sf[8], 2.0))) + gb[2] + mu_Gex[2];
	mu[3]          = R*T*rlog((4.0*sf[1]*sf[5]*sf[6]*sf[8]*sf[9] + d_em[3]))  + gb[3] + mu_Gex[3];
	mu[4]          = R*T*rlog((sf[2]*sf[5]*sf[6]*cpow(sf[9], 2.0) + d_em[4])) + gb[4] + mu_Gex[4];
	mu[5]          = R*T*rlog((4.0*sf[0]*sf[5]*sf[7]*sf[8]*sf[9]))  + gb[5] + mu_Gex[5];

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

	if (grad){
	double *dfx    = d->dfx;
	double **dp_dx = d->dp_dx;
		dpdx_ig_mu(SS_ref_db,x);
		for (int i = 0; i < (d->n_xeos); i++){
		   dfx[i] = 0.0;
		   for (int j = 0; j < n_em; j++){
			   dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
		   }
		   grad[i] = creal(dfx[i]);
		}
	}

	return d->df;
};

/** 
  objective function of olivine
*/
double obj_ig_ol(unsigned  n, const double *x, double *grad, void *SS_ref_db) {

	SS_ref *d  = (SS_ref *) SS_ref_db;


	int n_em   = d->n_em;
	double P   = d->P;
	double T   = d->T;
	double R   = d->R;

	double *gb     = d->gb_lvl;
	double *mat_phi= d->mat_phi;
	double *mu_Gex = d->mu_Gex;
	double *sf     = d->sf;
	double *mu     = d->mu;
	double *d_em   = d->d_em;

	px_ig_ol(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);

    sf[0]          =  x[2] - x[0] + 1.0;
    sf[1]          = -x[2] + x[0];
    sf[2]          =  x[1]*x[0] - x[1] - x[2] - x[0] + 1.0;
    sf[3]          = -x[1]*x[0] + x[2] + x[0];
    sf[4]          =  x[1];
    
	mu[0]          = R*T*rlog((sf[0]*sf[4] + d_em[0])) + gb[0] + mu_Gex[0];
	mu[1]          = R*T*rlog((sf[1]*sf[3])) + gb[1] + mu_Gex[1];
	mu[2]          = R*T*rlog((sf[0]*sf[2])) + gb[2] + mu_Gex[2];
	mu[3]          = R*T*rlog((sf[0]*sf[3])) + gb[3] + mu_Gex[3];

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

	if (grad){
	double *dfx    = d->dfx;
	double **dp_dx = d->dp_dx;
		dpdx_ig_ol(SS_ref_db,x);
		for (int i = 0; i < (d->n_xeos); i++){
		   dfx[i] = 0.0;
		   for (int j = 0; j < n_em; j++){
			   dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
		   }
		   grad[i] = creal(dfx[i]);
		}
	}

	return d->df;
};

/**
  objective function of orthopyroxene
*/
double obj_ig_opx(unsigned n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_opx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] - x[0]*x[5] + x[0]*x[7] - x[0] + x[1]*x[3] - x[1] - x[3]*x[5] + x[3]*x[7] - x[3] + x[5] - x[7] + 1.0;
    sf[1]          = -x[0]*x[1] + x[0]*x[5] - x[0]*x[7] + x[0] - x[1]*x[3] + x[3]*x[5] - x[3]*x[7] + x[3];
    sf[2]          = x[1] - x[4] - 2.0*x[5] - x[6] + x[7];
    sf[3]          = x[4];
    sf[4]          = x[6];
    sf[5]          = x[5];
    sf[6]          = x[0]*x[2] + x[0]*x[7] - x[0] - x[1]*x[3] - x[2] + x[3]*x[5] - x[3]*x[7] + x[3] - x[7] + 1.0;
    sf[7]          = -x[0]*x[2] - x[0]*x[7] + x[0] + x[1]*x[3] - x[3]*x[5] + x[3]*x[7] - x[3];
    sf[8]          = x[2];
    sf[9]          = x[7];
    sf[10]          = 1.0 - 0.5*x[1];
    sf[11]          = 0.5*x[1];
    
    
    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cs_10 = csqrt(sf[10]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cs_10*sf[6])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_10*sf[1]*sf[7])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*cs_10*sf[7])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cs_10*sf[8] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[2]*sf[6])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[4]*sf[6] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((2.8284*cs_0*cp_10_0p25*cp_11_0p25*cs_5*sf[6] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[3]*sf[6] + d_em[7])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((cs_10*sf[2]*sf[9] + d_em[8])) + mu_Gex[8];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/** 
  objective function of plagioclase 4T
*/
double obj_ig_fsp(unsigned  n, const double *x, double *grad, void *SS_ref_db) {

	SS_ref *d  = (SS_ref *) SS_ref_db;


	int n_em   = d->n_em;
	double P   = d->P;
	double T   = d->T;
	double R   = d->R;

	double *gb     = d->gb_lvl;
	double *mat_phi= d->mat_phi;
	double *mu_Gex = d->mu_Gex;
	double *sf     = d->sf;
	double *mu     = d->mu;
	double *d_em   = d->d_em;
	px_ig_fsp(SS_ref_db,x);

	d->sum_v = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->sum_v += d->p[i]*d->v[i];
	}
	for (int i = 0; i < d->n_em; i++){
		d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
	}

    mu_Gex_asym_n2(d, mu_Gex);
	
    sf[0]           = -x[0] - x[1] + 1.0;
    sf[1]           = x[0];
    sf[2]           = x[1];
    sf[3]           = 0.25*x[0] + 0.25;
    sf[4]           = 0.75 - 0.25*x[0];

	mu[0]          = R*T*rlog((1.7548*sf[0]*cpow(sf[3], 0.25)*cpow(sf[4], 0.75) + d_em[0])) 	+ gb[0] + mu_Gex[0];
	mu[1]          = R*T*rlog((2.0*sf[1]*csqrt(sf[3])*csqrt(sf[4]) + d_em[1])) 	+ gb[1] + mu_Gex[1];
	mu[2]          = R*T*rlog((1.7548*sf[2]*cpow(sf[3], 0.25)*cpow(sf[4], 0.75) + d_em[2])) 	+ gb[2] + mu_Gex[2];

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

	for (int k = 0; k < n_em; k++){
		d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
	}
	
	if (grad){
	double *dfx    = d->dfx;
	double **dp_dx = d->dp_dx;
		dpdx_ig_fsp(SS_ref_db,x);
		for (int i = 0; i < (d->n_xeos); i++){
		   dfx[i] = 0.0;
		   for (int j = 0; j < n_em; j++){
			   dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
				dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
		   }
		   grad[i] = creal(dfx[i]);
		}
	}

	return d->df;
};
/** 
  objective function of spinel
*/
double obj_ig_spl(unsigned n, const double *x, double *grad, void *SS_ref_db) {
     SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_spl(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] + 1.0/3.0*x[3] + 2.0/3.0*x[4] + 1.0/3.0;
    sf[1]          = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] + 2.0/3.0*x[5];
    sf[2]          = 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] - 1.0/3.0*x[3] - 2.0/3.0*x[4] - 2.0/3.0*x[5] - 2.0/3.0*x[6] + 2.0/3.0;
    sf[3]          = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] + 2.0/3.0*x[6];
    sf[4]          = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] + 1.0/3.0*x[3] - 1.0/3.0*x[4] + 1.0/3.0;
    sf[5]          = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] - 1.0/3.0*x[5];
    sf[6]          = 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] - x[2] - 5.0/6.0*x[3] + 1.0/3.0*x[4] + 1.0/3.0*x[5] + 1.0/3.0*x[6] + 2.0/3.0;
    sf[7]          = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] - 1.0/3.0*x[6];
    sf[8]          = x[2];
    sf[9]          = 0.5*x[3];

    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[6])) + mu_Gex[0];
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_7 = csqrt(sf[7]);
    double complex cs_9 = csqrt(sf[9]);
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[2]*cs_4*cs_6)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[6])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((2.0*sf[2]*cs_5*cs_6)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[1]*sf[7] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.0*sf[3]*cs_5*cs_7 + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*sf[8] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((2.0*sf[1]*cs_5*cs_9 + d_em[7])) + mu_Gex[7];
  
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_spl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}


/**
    Objective function of chl
*/
double obj_ig_chl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_ig_chl(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] - x[0]*x[3] - x[0] - x[1]*x[4] - x[1] +x[3]*x[4] +x[3] +x[4] + 1.0;
    sf[1]          = -x[0]*x[1] +x[0]*x[3] +x[0] +x[1]*x[4] - x[3]*x[4] - x[4];
    sf[2]          =x[1] - x[3];
    sf[3]          = -x[0] + 0.25*x[1]*x[4] + 0.25*x[1]*x[5] + 0.25*x[2]*x[5] - 0.25*x[3]*x[4] + 0.25*x[3]*x[5] - 0.25*x[4] - 0.25*x[5] + 1.0;
    sf[4]          =x[0] - 0.25*x[1]*x[4] - 0.25*x[1]*x[5] - 0.25*x[2]*x[5] + 0.25*x[3]*x[4] - 0.25*x[3]*x[5] + 0.25*x[4] + 0.25*x[5];
    sf[5]          =x[0]*x[1] +x[0]*x[2] +x[0]*x[3] - x[0] - x[1]*x[5] - x[1] - x[2]*x[5] - x[2] - x[3]*x[5] - x[3] +x[5] + 1.0;
    sf[6]          = -x[0]*x[1] - x[0]*x[2] - x[0]*x[3] +x[0] +x[1]*x[5] +x[2]*x[5] +x[3]*x[5] - x[5];
    sf[7]          =x[2];
    sf[8]          =x[1] +x[3];
    sf[9]          = -x[1] - 0.5*x[2] + 1.0;
    sf[10]          =x[1] + 0.5*x[2];
    
    
    double complex cp_3_4p0 = cpow(sf[3], 4.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_4_4p0 = cpow(sf[4], 4.0);
    mu[0]          = gb[0] + R*T*rlog((4.0*sf[0]*sf[10]*cp_3_4p0*sf[8]*sf[9])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*cp_3_4p0*sf[5]*cp_9_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_10_2p0*sf[2]*cp_3_4p0*sf[8])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((4.0*sf[10]*sf[1]*cp_4_4p0*sf[8]*sf[9])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*cp_4_4p0*sf[6]*cp_9_2p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[1]*cp_3_4p0*sf[5]*cp_9_2p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((4.0*sf[0]*sf[10]*cp_3_4p0*sf[7]*sf[9] + d_em[6])) + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_ig_chl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}


/**************************************************************************************/
/**************************************************************************************/
/*******************IGNEOUS ALKALINE DRY DATABASE (Weller et al., 2023)****************/
/**************************************************************************************/
/**************************************************************************************/


/**
    Endmember to xeos for nph
*/
void p2x_igad_nph(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]  = d->p[5];
    d->iguess[4]  = 1.0/3.0*d->p[4];
    d->iguess[2]  = d->p[3];
    d->iguess[0]  = 3.0*d->iguess[4] + d->p[1];
    d->iguess[1]  = (4.0*d->iguess[3] + 4.0*d->p[0] + 3.0*d->iguess[2] + 4.0*d->iguess[0] - 4.0)/(3.0*d->iguess[4] + d->iguess[0] - 4.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for kals
*/
void p2x_igad_kals(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for lct
*/
void p2x_igad_lct(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[0];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for mel
*/
void p2x_igad_mel(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]  = d->p[4];
    d->iguess[1]  = 0.5*d->p[3];
    d->iguess[2]  = 2.0*d->iguess[1] + d->p[0];
    d->iguess[0]  = (d->iguess[3] + d->p[1] + d->iguess[2] - 1.0)/(d->iguess[3] + d->iguess[2] - 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for liq
*/
void p2x_igad_liq(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[9]  = d->p[10];
    d->iguess[10]  = d->p[11];
    d->iguess[11]  = d->p[12];
    d->iguess[12]  = d->p[13];
    d->iguess[8]  = (6.0*d->p[9] + 6.0*d->iguess[12])/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[7]  = 6.0*d->p[8]/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[6]  = 6.0*d->p[7]/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[5]  = 6.0*d->p[6]/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[4]  = (6.0*d->p[5] + 6.0*d->iguess[10])/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[3]  = 6.0*d->p[4]/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[2]  = (6.0*d->p[3] + 3.0*d->iguess[11])/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[0]  = (6.0*d->p[2] + 6.0*d->iguess[9])/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    d->iguess[1]  = (6.0*d->p[1] + 6.0*d->iguess[9] + 3.0*d->iguess[10] + 3.0*d->iguess[12])/(6.0*d->iguess[9] + 7.0*d->iguess[10] - d->iguess[11] + 7.0*d->iguess[12] + 6.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/** 
  endmembers to xeos (clinopyroxene)
*/
void p2x_igad_cpx(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = (2.0*d->p[1] + d->p[8])/(d->p[1] - d->p[2] - d->p[3] - d->p[4] - 0.5*d->p[5] - d->p[6] + d->p[7] + d->p[8] - d->p[9] + 1.0);	
	d->iguess[1]  = d->p[2] + d->p[3] + d->p[4] + d->p[5];
	d->iguess[2]  = d->p[1]+d->p[7]+d->p[8];
	d->iguess[3]  = d->p[6];
	d->iguess[4]  = (d->p[7] + ((2.0*d->p[1] + d->p[8])/(d->p[1] - d->p[2] - d->p[3] - d->p[4] - 0.5*d->p[5] - d->p[6] + d->p[7] + d->p[8] - d->p[9] + 1.0) - 1.0)*(d->p[1] + d->p[7] + d->p[8]))/(-d->p[2] - d->p[3] - d->p[4] - 0.5*d->p[5] - d->p[6] - d->p[9] + 1.0);
	d->iguess[5]  = d->p[4];
	d->iguess[6]  = d->p[3];
	d->iguess[7]  = d->p[5]/2.0;	
	d->iguess[8]  = d->p[9];	

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (garnet)
*/
void p2x_igad_g(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[4]  = 0.25*d->p[5];
    d->iguess[3]  = d->p[4];
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = d->iguess[2] + d->p[2];
    d->iguess[0]  = (d->iguess[1] + d->iguess[3] + d->p[0] + 4.0*d->iguess[4] - 1.0)/(d->iguess[1] - 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ilm_W23
*/
void p2x_igad_ilm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[0];
    d->iguess[0]  = 1.0 - d->p[2];
    d->iguess[3]  = d->p[3] + d->iguess[2];
    d->iguess[1]  = -d->p[1]/d->iguess[0] - d->iguess[2]/d->iguess[0] + 1.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/** 
  endmembers to xeos (olivine)
*/
void p2x_igad_ol(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = (2.0*d->p[1]+d->p[3])/(2.0-d->p[0]);
	d->iguess[1]  = d->p[0];
	d->iguess[2]  = -d->p[0] - d->p[2] + 1.0 + (d->p[0] - 1.0)*(2.0*d->p[1] + d->p[3])/(2.0 - d->p[0]);
	
	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (orthopyroxene)
*/
void p2x_igad_opx(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0] = (2.0*d->p[1] + d->p[2])/(d->p[0] + d->p[1] + d->p[2] + 0.5*d->p[6] - d->p[8] + 1.0);
	d->iguess[1] = 1.0 - d->p[3] - d->p[8] - d->p[0] - d->p[1] - d->p[2];
	d->iguess[2] = d->p[3];
	d->iguess[3] = (d->p[1] + d->p[2] + (2.0*d->p[1] + d->p[2])*(d->p[3] + d->p[8] - 1.0)/(d->p[0] + d->p[1] + d->p[2] + 0.5*d->p[6] - d->p[8] + 1.0))/(-d->p[0] - d->p[1] - d->p[2] - d->p[3] - 0.5*d->p[6]);
	d->iguess[4] = d->p[7];
	d->iguess[5] = d->p[6]/2.0;
	d->iguess[6] = d->p[5];
	d->iguess[7] = d->p[8];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (plagioclase)
*/
void p2x_igad_fsp(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	
	d->iguess[0] = d->p[1];
	d->iguess[1] = d->p[2];
		
	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/** 
  endmembers to xeos (spinel)
*/
void p2x_igad_spl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2] = d->p[6];
    d->iguess[3] = d->p[7];
    d->iguess[1] = (-d->p[4] - d->p[5])/(d->iguess[2] + d->iguess[3] - 1.0);
    d->iguess[0] = (-d->iguess[2] - d->p[0] - d->p[1] + d->iguess[3] + 1.0)/(d->iguess[3] + 1.0);
    d->iguess[4] = -3.0*d->p[1]/2.0 - d->iguess[3]*d->iguess[0] + d->iguess[3] - d->iguess[0] + 1.0;
    d->iguess[6] = d->iguess[2]*d->iguess[1] + 3.0*d->p[5]/2.0 + d->iguess[3]*d->iguess[1] - d->iguess[1];
    d->iguess[5] = -d->iguess[6] + d->iguess[2]*d->iguess[1] - 3.0*d->p[3]/2.0 + d->iguess[3]*d->iguess[0] + d->iguess[3]*d->iguess[1] - 3.0*d->iguess[3]/2.0 + d->iguess[0] - d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}



/**
    Update dpdx matrix of liq
*/
void dpdx_igad_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][1] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][2] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][3] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][4] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][5] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][6] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][7] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][8] = -7.0/6.0*x[10] + 1.0/6.0*x[11] - 7.0/6.0*x[12] - x[9] - 1.0;      dp_dx[0][9] = -x[0] - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] + 1.0;      dp_dx[0][10] = -7.0/6.0*x[0] - 7.0/6.0*x[1] - 7.0/6.0*x[2] - 7.0/6.0*x[3] - 7.0/6.0*x[4] - 7.0/6.0*x[5] - 7.0/6.0*x[6] - 7.0/6.0*x[7] - 7.0/6.0*x[8] + 0.5;      dp_dx[0][11] = 1.0/6.0*x[0] + 1.0/6.0*x[1] + 1.0/6.0*x[2] + 1.0/6.0*x[3] + 1.0/6.0*x[4] + 1.0/6.0*x[5] + 1.0/6.0*x[6] + 1.0/6.0*x[7] + 1.0/6.0*x[8] - 0.5;      dp_dx[0][12] = -7.0/6.0*x[0] - 7.0/6.0*x[1] - 7.0/6.0*x[2] - 7.0/6.0*x[3] - 7.0/6.0*x[4] - 7.0/6.0*x[5] - 7.0/6.0*x[6] - 7.0/6.0*x[7] - 7.0/6.0*x[8] + 0.5;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = x[1] - 1.0;      dp_dx[1][10] = 7.0/6.0*x[1] - 0.5;      dp_dx[1][11] = -1.0/6.0*x[1];      dp_dx[1][12] = 7.0/6.0*x[1] - 0.5;      
    dp_dx[2][0] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = x[0] - 1.0;      dp_dx[2][10] = 7.0/6.0*x[0];      dp_dx[2][11] = -1.0/6.0*x[0];      dp_dx[2][12] = 7.0/6.0*x[0];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = x[2];      dp_dx[3][10] = 7.0/6.0*x[2];      dp_dx[3][11] = -1.0/6.0*x[2] - 0.5;      dp_dx[3][12] = 7.0/6.0*x[2];      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      dp_dx[4][9] = x[3];      dp_dx[4][10] = 7.0/6.0*x[3];      dp_dx[4][11] = -1.0/6.0*x[3];      dp_dx[4][12] = 7.0/6.0*x[3];      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 0.0;      dp_dx[5][8] = 0.0;      dp_dx[5][9] = x[4];      dp_dx[5][10] = 7.0/6.0*x[4] - 1.0;      dp_dx[5][11] = -1.0/6.0*x[4];      dp_dx[5][12] = 7.0/6.0*x[4];      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      dp_dx[6][9] = x[5];      dp_dx[6][10] = 7.0/6.0*x[5];      dp_dx[6][11] = -1.0/6.0*x[5];      dp_dx[6][12] = 7.0/6.0*x[5];      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[7][7] = 0.0;      dp_dx[7][8] = 0.0;      dp_dx[7][9] = x[6];      dp_dx[7][10] = 7.0/6.0*x[6];      dp_dx[7][11] = -1.0/6.0*x[6];      dp_dx[7][12] = 7.0/6.0*x[6];      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = x[7];      dp_dx[8][10] = 7.0/6.0*x[7];      dp_dx[8][11] = -1.0/6.0*x[7];      dp_dx[8][12] = 7.0/6.0*x[7];      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0;      dp_dx[9][9] = x[8];      dp_dx[9][10] = 7.0/6.0*x[8];      dp_dx[9][11] = -1.0/6.0*x[8];      dp_dx[9][12] = 7.0/6.0*x[8] - 1.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 0.0;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 1.0;      dp_dx[10][10] = 0.0;      dp_dx[10][11] = 0.0;      dp_dx[10][12] = 0.0;      
    dp_dx[11][0] = 0.0;      dp_dx[11][1] = 0.0;      dp_dx[11][2] = 0.0;      dp_dx[11][3] = 0.0;      dp_dx[11][4] = 0.0;      dp_dx[11][5] = 0.0;      dp_dx[11][6] = 0.0;      dp_dx[11][7] = 0.0;      dp_dx[11][8] = 0.0;      dp_dx[11][9] = 0.0;      dp_dx[11][10] = 1.0;      dp_dx[11][11] = 0.0;      dp_dx[11][12] = 0.0;      
    dp_dx[12][0] = 0.0;      dp_dx[12][1] = 0.0;      dp_dx[12][2] = 0.0;      dp_dx[12][3] = 0.0;      dp_dx[12][4] = 0.0;      dp_dx[12][5] = 0.0;      dp_dx[12][6] = 0.0;      dp_dx[12][7] = 0.0;      dp_dx[12][8] = 0.0;      dp_dx[12][9] = 0.0;      dp_dx[12][10] = 0.0;      dp_dx[12][11] = 1.0;      dp_dx[12][12] = 0.0;      
    dp_dx[13][0] = 0.0;      dp_dx[13][1] = 0.0;      dp_dx[13][2] = 0.0;      dp_dx[13][3] = 0.0;      dp_dx[13][4] = 0.0;      dp_dx[13][5] = 0.0;      dp_dx[13][6] = 0.0;      dp_dx[13][7] = 0.0;      dp_dx[13][8] = 0.0;      dp_dx[13][9] = 0.0;      dp_dx[13][10] = 0.0;      dp_dx[13][11] = 0.0;      dp_dx[13][12] = 1.0;      
}


/**
    Update dpdx matrix of fsp
*/
void dpdx_igad_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = -1.00;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      
}


/**
    Update dpdx matrix of spl
*/
void dpdx_igad_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0/3.0*x[3] - 1.0/3.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = 1.0/3.0 - 1.0/3.0*x[0];      dp_dx[0][4] = 2.0/3.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = -2.0/3.0*x[3] - 2.0/3.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 2.0/3.0 - 2.0/3.0*x[0];      dp_dx[1][4] = -2.0/3.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = 1.0/3.0*x[3] + 1.0/3.0;      dp_dx[2][1] = 1.0/3.0*x[2] + 1.0/3.0*x[3] - 1.0/3.0;      dp_dx[2][2] = 1.0/3.0*x[1];      dp_dx[2][3] = 1.0/3.0*x[0] + 1.0/3.0*x[1] - 1.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 2.0/3.0;      dp_dx[2][6] = 2.0/3.0;      
    dp_dx[3][0] = 2.0/3.0*x[3] + 2.0/3.0;      dp_dx[3][1] = 2.0/3.0*x[2] + 2.0/3.0*x[3] - 2.0/3.0;      dp_dx[3][2] = 2.0/3.0*x[1];      dp_dx[3][3] = 2.0/3.0*x[0] + 2.0/3.0*x[1] - 1.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = -2.0/3.0;      dp_dx[3][6] = -2.0/3.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = -1.0/3.0*x[2] - 1.0/3.0*x[3] + 1.0/3.0;      dp_dx[4][2] = -1.0/3.0*x[1];      dp_dx[4][3] = -1.0/3.0*x[1];      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = -2.0/3.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = -2.0/3.0*x[2] - 2.0/3.0*x[3] + 2.0/3.0;      dp_dx[5][2] = -2.0/3.0*x[1];      dp_dx[5][3] = -2.0/3.0*x[1];      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 2.0/3.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.00;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 1.00;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      
}


/**
    Update dpdx matrix of g
*/
void dpdx_igad_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = -1.00;      dp_dx[0][4] = -4.00;      
    dp_dx[1][0] = 1.0 - x[1];      dp_dx[1][1] =-x[0];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      dp_dx[2][2] = -1.00;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.00;      dp_dx[4][4] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 4.00;      
}


/**
    Update dpdx matrix of ol
*/
void dpdx_igad_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00;      dp_dx[0][2] = 0.0;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = -1.00;      
    dp_dx[2][0] = x[1] - 1.0;      dp_dx[2][1] = x[0] - 1.0;      dp_dx[2][2] = -1.00;      
    dp_dx[3][0] =-x[1];      dp_dx[3][1] =-x[0];      dp_dx[3][2] = 2.00;      
}


/**
    Update dpdx matrix of opx
*/
void dpdx_igad_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + x[7] - 1.0;      dp_dx[0][1] = -x[3] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = -x[1] + x[5] -x[7] + 1.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = x[3];      dp_dx[0][6] = 0.0;      dp_dx[0][7] = x[0] -x[3] - 1.0;      
    dp_dx[1][0] = -x[1] + x[5] -x[7] + 1.0;      dp_dx[1][1] = -x[0] -x[3];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[1] + x[5] -x[7] + 1.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = x[0] + x[3];      dp_dx[1][6] = 0.0;      dp_dx[1][7] = -x[0] -x[3];      
    dp_dx[2][0] = x[1] -x[2] -x[5];      dp_dx[2][1] = x[0] + 2.0*x[3];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = 2.0*x[1] - 2.0*x[5] + 2.0*x[7] - 2.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -x[0] - 2.0*x[3];      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 2.0*x[3];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      dp_dx[3][7] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 1.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = -1.0;      dp_dx[4][5] = -2.0;      dp_dx[4][6] = -1.0;      dp_dx[4][7] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 1.0;      dp_dx[5][7] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 2.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 1.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      dp_dx[7][7] = 0.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = 1.0;      
}

/**
    Update dpdx matrix of cpx
*/
void dpdx_igad_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      dp_dx[0][7] = 0.0;      dp_dx[0][8] = -1.0;      
    dp_dx[1][0] = -x[1] -x[3] + x[7] -x[8] + 1.0;      dp_dx[1][1] = -x[0] -x[4];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[0] -x[4];      dp_dx[1][4] = -x[1] -x[3] + x[7] -x[8] + 1.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      dp_dx[1][7] = x[0] + x[4];      dp_dx[1][8] = -x[0] -x[4];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -1.0;      dp_dx[2][6] = -1.0;      dp_dx[2][7] = -2.0;      dp_dx[2][8] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 1.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 1.0;      dp_dx[4][6] = 0.0;      dp_dx[4][7] = 0.0;      dp_dx[4][8] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 0.0;      dp_dx[5][7] = 2.0;      dp_dx[5][8] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 1.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      dp_dx[6][7] = 0.0;      dp_dx[6][8] = 0.0;      
    dp_dx[7][0] = -x[2];      dp_dx[7][1] = -x[4];      dp_dx[7][2] = 1.0 -x[0];      dp_dx[7][3] = -x[4];      dp_dx[7][4] = -x[1] -x[3] + x[7] -x[8] + 1.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      dp_dx[7][7] = x[4];      dp_dx[7][8] = -x[4];      
    dp_dx[8][0] = x[1] + x[2] + x[3] -x[7] + x[8] - 1.0;      dp_dx[8][1] = x[0] + 2.0*x[4];      dp_dx[8][2] = x[0];      dp_dx[8][3] = x[0] + 2.0*x[4];      dp_dx[8][4] = 2.0*x[1] + 2.0*x[3] - 2.0*x[7] + 2.0*x[8] - 2.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 0.0;      dp_dx[8][7] = -x[0] - 2.0*x[4];      dp_dx[8][8] = x[0] + 2.0*x[4];      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = 0.0;      dp_dx[9][4] = 0.0;      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 1.0;      
}

/**
    Update dpdx matrix of ilm
*/
void dpdx_igad_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 1.00;      dp_dx[0][3] = 0.0;      
    dp_dx[1][0] = 1.0 - x[1];      dp_dx[1][1] =-x[0];      dp_dx[1][2] = -1.00;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = -1.00;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = -1.00;      dp_dx[3][3] = 1.00;      
    dp_dx[4][0] = x[1];      dp_dx[4][1] = x[0];      dp_dx[4][2] = 1.00;      dp_dx[4][3] = -1.00;      
}


/**
    Update dpdx matrix of nph
*/
void dpdx_igad_nph(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.25*x[1] - 1.0;      dp_dx[0][1] = 0.25*x[0] + 0.75*x[4] - 1.0;      dp_dx[0][2] = -0.750;      dp_dx[0][3] = -1.00;      dp_dx[0][4] = 0.75*x[1];      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = -3.00;      
    dp_dx[2][0] = -0.25*x[1];      dp_dx[2][1] = -0.25*x[0] - 0.75*x[4] + 1.0;      dp_dx[2][2] = -0.250;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = -0.75*x[1];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 3.00;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 1.00;      dp_dx[5][4] = 0.0;      
}


/**
    Update dpdx matrix of lct
*/
void dpdx_igad_lct(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 1.00;      
    dp_dx[1][0] = -1.00;      
}


/**
    Update dpdx matrix of kals
*/
void dpdx_igad_kals(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of mel
*/
void dpdx_igad_mel(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -2.00;      dp_dx[0][2] = 1.00;      dp_dx[0][3] = 0.0;      
    dp_dx[1][0] = x[2] + x[3] - 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = x[0] - 1.0;      dp_dx[1][3] = x[0] - 1.0;      
    dp_dx[2][0] =-x[2] - x[3] + 1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] =-x[0];      dp_dx[2][3] =-x[0];      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 2.00;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.00;      
}


/**
    Endmember fraction of liq
*/
void px_igad_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] + 1.0/6.0*x[10]*(-7.0*x[0] - 7.0*x[1] - 7.0*x[2] - 7.0*x[3] - 7.0*x[4] - 7.0*x[5] - 7.0*x[6] - 7.0*x[7] - 7.0*x[8] + 3.0) + 1.0/6.0*x[11]*(x[0] + x[1] + x[2] + x[3] + x[4] + x[5] + x[6] + x[7] + x[8] - 3.0) + 1.0/6.0*x[12]*(-7.0*x[0] - 7.0*x[1] - 7.0*x[2] - 7.0*x[3] - 7.0*x[4] - 7.0*x[5] - 7.0*x[6] - 7.0*x[7] - 7.0*x[8] + 3.0) - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] + x[9]*(-x[0] - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] + 1.0) + 1.0;
        p[1]           = 7.0/6.0*x[10]*x[1] - 0.5*x[10] - 1.0/6.0*x[11]*x[1] + 7.0/6.0*x[12]*x[1] - 0.5*x[12] + x[1]*x[9] + x[1] - x[9];
        p[2]           = 7.0/6.0*x[0]*x[10] - 1.0/6.0*x[0]*x[11] + 7.0/6.0*x[0]*x[12] + x[0]*x[9] + x[0] - x[9];
        p[3]           = 7.0/6.0*x[10]*x[2] - 1.0/6.0*x[11]*x[2] - 0.5*x[11] + 7.0/6.0*x[12]*x[2] + x[2]*x[9] + x[2];
        p[4]           = 7.0/6.0*x[10]*x[3] - 1.0/6.0*x[11]*x[3] + 7.0/6.0*x[12]*x[3] + x[3]*x[9] + x[3];
        p[5]           = 7.0/6.0*x[10]*x[4] - x[10] - 1.0/6.0*x[11]*x[4] + 7.0/6.0*x[12]*x[4] + x[4]*x[9] + x[4];
        p[6]           = 7.0/6.0*x[10]*x[5] - 1.0/6.0*x[11]*x[5] + 7.0/6.0*x[12]*x[5] + x[5]*x[9] + x[5];
        p[7]           = 7.0/6.0*x[10]*x[6] - 1.0/6.0*x[11]*x[6] + 7.0/6.0*x[12]*x[6] + x[6]*x[9] + x[6];
        p[8]           = 7.0/6.0*x[10]*x[7] - 1.0/6.0*x[11]*x[7] + 7.0/6.0*x[12]*x[7] + x[7]*x[9] + x[7];
        p[9]           = 7.0/6.0*x[10]*x[8] - 1.0/6.0*x[11]*x[8] + 7.0/6.0*x[12]*x[8] - x[12] + x[8]*x[9] + x[8];
        p[10]           = x[9];
        p[11]           = x[10];
        p[12]           = x[11];
        p[13]           = x[12];
}
    
/**
    Endmember fraction of fsp
*/
void px_igad_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           =-x[0] - x[1] + 1.0;
        p[1]           = x[0];
        p[2]           = x[1];
}

    
/**
    Endmember fraction of spl
*/
void px_igad_spl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] - x[2] + 1.0/3.0*x[3] + 2.0/3.0*x[4] + 1.0/3.0;
        p[1]           = -2.0/3.0*x[0]*x[3] - 2.0/3.0*x[0] + 2.0/3.0*x[3] - 2.0/3.0*x[4] + 2.0/3.0;
        p[2]           = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] + 1.0/3.0*x[1]*x[2] + 1.0/3.0*x[1]*x[3] - 1.0/3.0*x[1] - x[3] + 2.0/3.0*x[5] + 2.0/3.0*x[6];
        p[3]           = 2.0/3.0*x[0]*x[3] + 2.0/3.0*x[0] + 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] - x[3] - 2.0/3.0*x[5] - 2.0/3.0*x[6];
        p[4]           = -1.0/3.0*x[1]*x[2] - 1.0/3.0*x[1]*x[3] + 1.0/3.0*x[1] - 2.0/3.0*x[6];
        p[5]           = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] + 2.0/3.0*x[6];
        p[6]           = x[2];
        p[7]           = x[3];
}

    
/**
    Endmember fraction of g
*/
void px_igad_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] - x[0] - x[1] - x[3] - 4.0*x[4] + 1.0;
        p[1]           =-x[0]*x[1] + x[0];
        p[2]           = x[1] - x[2];
        p[3]           = x[2];
        p[4]           = x[3];
        p[5]           = 4.0*x[4];
}

    
/**
    Endmember fraction of ol
*/
void px_igad_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = x[0] - x[2];
        p[2]           = x[0]*x[1] - x[0] - x[1] - x[2] + 1.0;
        p[3]           =-x[0]*x[1] + 2.0*x[2];
}

    
/**
    Endmember fraction of opx
*/
void px_igad_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[2] + x[0]*x[7] -x[0] -x[1]*x[3] -x[1] -x[2] + x[3]*x[5] -x[3]*x[7] + x[3] -x[7] + 1.0;
        p[1]           = -x[0]*x[1] + x[0]*x[5] -x[0]*x[7] + x[0] -x[1]*x[3] + x[3]*x[5] -x[3]*x[7] + x[3];
        p[2]           = x[0]*x[1] -x[0]*x[2] -x[0]*x[5] + 2.0*x[1]*x[3] - 2.0*x[3]*x[5] + 2.0*x[3]*x[7] - 2.0*x[3];
        p[3]           = x[2];
        p[4]           = x[1] -x[4] - 2.0*x[5] -x[6];
        p[5]           = x[6];
        p[6]           = 2.0*x[5];
        p[7]           = x[4];
        p[8]           = x[7];
}


    
/**
    Endmember fraction of cpx
*/
void px_igad_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] -x[2] -x[3] -x[8] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[3] + x[0]*x[7] -x[0]*x[8] + x[0] -x[1]*x[4] -x[3]*x[4] + x[4]*x[7] -x[4]*x[8] + x[4];
        p[2]           = x[1] -x[5] -x[6] - 2.0*x[7];
        p[3]           = x[6];
        p[4]           = x[5];
        p[5]           = 2.0*x[7];
        p[6]           = x[3];
        p[7]           = -x[0]*x[2] -x[1]*x[4] + x[2] -x[3]*x[4] + x[4]*x[7] -x[4]*x[8] + x[4];
        p[8]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] -x[0]*x[7] + x[0]*x[8] -x[0] + 2.0*x[1]*x[4] + 2.0*x[3]*x[4] - 2.0*x[4]*x[7] + 2.0*x[4]*x[8] - 2.0*x[4];
        p[9]           = x[8];
}


    
/**
    Endmember fraction of ilm
*/
void px_igad_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[2];
        p[1]           =-x[0]*x[1] + x[0] - x[2];
        p[2]           = 1.0 - x[0];
        p[3]           =-x[2] + x[3];
        p[4]           = x[0]*x[1] + x[2] - x[3];
}

    
/**
    Endmember fraction of nph
*/
void px_igad_nph(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 0.25*x[0]*x[1] - x[0] + 0.75*x[1]*x[4] - x[1] - 0.75*x[2] - x[3] + 1.0;
        p[1]           = x[0] - 3.0*x[4];
        p[2]           = -0.25*x[0]*x[1] - 0.75*x[1]*x[4] + x[1] - 0.25*x[2];
        p[3]           = x[2];
        p[4]           = 3.0*x[4];
        p[5]           = x[3];
}

    
/**
    Endmember fraction of lct
*/
void px_igad_lct(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0];
        p[1]           = 1.0 - x[0];
}

    
/**
    Endmember fraction of kals
*/
void px_igad_kals(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 - x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of mel
*/
void px_igad_mel(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -2.0*x[1] + x[2];
        p[1]           = x[0]*x[2] + x[0]*x[3] - x[0] - x[2] - x[3] + 1.0;
        p[2]           =-x[0]*x[2] - x[0]*x[3] + x[0];
        p[3]           = 2.0*x[1];
        p[4]           = x[3];
}

/**
    Objective function of liq
*/
double obj_igad_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_liq(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] + 1.0/6.0*x[10]*(-7.0*x[0] - 7.0*x[1] - 7.0*x[2] - 7.0*x[3] - 7.0*x[4] - 7.0*x[5] - 7.0*x[6] - 7.0*x[7] - 7.0*x[8] + 3.0) + 1.0/6.0*x[11]*(x[0] + x[1] + x[2] + x[3] + x[4] + x[5] + x[6] + x[7] + x[8] - 3.0) + 1.0/6.0*x[12]*(-7.0*x[0] - 7.0*x[1] - 7.0*x[2] - 7.0*x[3] - 7.0*x[4] - 7.0*x[5] - 7.0*x[6] - 7.0*x[7] - 7.0*x[8] + 3.0) - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] + x[9]*(-x[0] - x[1] - x[2] - x[3] - x[4] - x[5] - x[6] - x[7] - x[8] + 1.0) + 1.0;
    sf[1]          = 7.0/6.0*x[10]*x[1] - 0.5*x[10] - 1.0/6.0*x[11]*x[1] + 7.0/6.0*x[12]*x[1] - 0.5*x[12] + x[1]*x[9] + x[1] - x[9];
    sf[2]          = 7.0/6.0*x[0]*x[10] - 1.0/6.0*x[0]*x[11] + 7.0/6.0*x[0]*x[12] + x[0]*x[9] + x[0] - x[9];
    sf[3]          = 7.0/6.0*x[10]*x[4] - x[10] - 1.0/6.0*x[11]*x[4] + 7.0/6.0*x[12]*x[4] + x[4]*x[9] + x[4];
    sf[4]          = 7.0/6.0*x[10]*x[5] - 1.0/6.0*x[11]*x[5] + 7.0/6.0*x[12]*x[5] + x[5]*x[9] + x[5];
    sf[5]          = 7.0/6.0*x[10]*x[6] - 1.0/6.0*x[11]*x[6] + 7.0/6.0*x[12]*x[6] + x[6]*x[9] + x[6];
    sf[6]          = 7.0/6.0*x[10]*x[7] - 1.0/6.0*x[11]*x[7] + 7.0/6.0*x[12]*x[7] + x[7]*x[9] + x[7];
    sf[7]          = 7.0/6.0*x[10]*x[8] - 1.0/6.0*x[11]*x[8] + 7.0/6.0*x[12]*x[8] - x[12] + x[8]*x[9] + x[8];
    sf[8]          = x[10];
    sf[9]          = x[9];
    sf[10]          = x[11];
    sf[11]          = x[12];
    sf[12]          = 7.0/6.0*x[10]*(x[2] + x[3]) - 1.0/6.0*x[11]*(x[2] + x[3]) - 0.5*x[11] + 7.0/6.0*x[12]*(x[2] + x[3]) + x[2] + x[3] + x[9]*(x[2] + x[3]);
    sf[13]          = -2.0*x[11] + 4.0*x[2]*(7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0);
    sf[14]          = 4.0*x[3]*(7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0);
    sf[15]          = x[0]*(7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0) - x[9];
    sf[16]          = -0.5*x[10] - 0.5*x[12] + x[1]*(7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0) - x[9];
    sf[17]          = -0.5*x[10] - 2.0*x[11] - 0.5*x[12] - 2.0*x[9] + (x[0] + x[1] + 4.0*x[2] + 4.0*x[3])*(7.0/6.0*x[10] - 1.0/6.0*x[11] + 7.0/6.0*x[12] + x[9] + 1.0);
    
    mu[0]          = gb[0] + R*T*rlog((sf[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[16]*1.0/sf[17]*sf[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[15]*1.0/sf[17]*sf[2] + d_em[2])) + mu_Gex[2];
    double complex cp_13_4p0 = cpow(sf[13], 4.0);
    double complex cp_17_m4p0 = cpow(sf[17], -4.0);
    double complex cp_14_4p0 = cpow(sf[14], 4.0);
    mu[3]          = gb[3] + R*T*rlog((sf[12]*cp_13_4p0*cp_17_m4p0)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[12]*cp_14_4p0*cp_17_m4p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[3]  + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[4]  + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[5]  + d_em[7])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[6]  + d_em[8])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((sf[7]  + d_em[9])) + mu_Gex[9];
    mu[10]          = gb[10] + R*T*rlog((sf[9]  + d_em[10])) + mu_Gex[10];
    mu[11]          = gb[11] + R*T*rlog((sf[8]  + d_em[11])) + mu_Gex[11];
    mu[12]          = gb[12] + R*T*rlog((sf[10])) + mu_Gex[12];
    mu[13]          = gb[13] + R*T*rlog((sf[11]  + d_em[13])) + mu_Gex[13];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_liq(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of fsp
*/
double obj_igad_fsp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_fsp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] - x[1] + 1.0;
    sf[1]          = x[0];
    sf[2]          = x[1];
    sf[3]          = 0.25*x[0] + 0.25;
    sf[4]          = 0.75 - 0.25*x[0];
    
    
    double complex cp_3_0p25 = cpow(sf[3], 0.25);
    double complex cp_4_0p75 = cpow(sf[4], 0.75);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[0]          = gb[0] + R*T*rlog((1.7548*sf[0]*cp_3_0p25*cp_4_0p75 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[1]*cs_3*cs_4 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.7548*sf[2]*cp_3_0p25*cp_4_0p75 + d_em[2])) + mu_Gex[2];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_fsp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of spl
*/
double obj_igad_spl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_spl(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] + 1.0/3.0*x[3] + 2.0/3.0*x[4] + 1.0/3.0;
    sf[1]          = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] + 2.0/3.0*x[5];
    sf[2]          = 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] - 1.0/3.0*x[3] - 2.0/3.0*x[4] - 2.0/3.0*x[5] - 2.0/3.0*x[6] + 2.0/3.0;
    sf[3]          = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] + 2.0/3.0*x[6];
    sf[4]          = -1.0/3.0*x[0]*x[3] - 1.0/3.0*x[0] + 1.0/3.0*x[3] - 1.0/3.0*x[4] + 1.0/3.0;
    sf[5]          = 1.0/3.0*x[0]*x[3] + 1.0/3.0*x[0] - 1.0/3.0*x[5];
    sf[6]          = 2.0/3.0*x[1]*x[2] + 2.0/3.0*x[1]*x[3] - 2.0/3.0*x[1] - x[2] - 5.0/6.0*x[3] + 1.0/3.0*x[4] + 1.0/3.0*x[5] + 1.0/3.0*x[6] + 2.0/3.0;
    sf[7]          = -2.0/3.0*x[1]*x[2] - 2.0/3.0*x[1]*x[3] + 2.0/3.0*x[1] - 1.0/3.0*x[6];
    sf[8]          = x[2];
    sf[9]          = 0.5*x[3];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[6])) + mu_Gex[0];
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_7 = csqrt(sf[7]);
    double complex cs_9 = csqrt(sf[9]);
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[2]*cs_4*cs_6)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[6])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((2.0*sf[2]*cs_5*cs_6)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[1]*sf[7] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.0*sf[3]*cs_5*cs_7 + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*sf[8] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((2.0*sf[1]*cs_5*cs_9 + d_em[7])) + mu_Gex[7];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_spl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of g
*/
double obj_igad_g(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_g(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);

    sf[0]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[0]*x[1] + x[0];
    sf[2]          = x[1];
    sf[3]          = -x[2] - x[3] - 2.0*x[4] + 1.0;
    sf[4]          = x[3];
    sf[5]          = x[2];
    sf[6]          = x[4];
    sf[7]          = x[4];


    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_7 = csqrt(sf[7]);
    mu[0]          = gb[0] + R*T*rlog((cp_0_3p0*cp_3_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_3p0*cp_3_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_2_3p0*cp_3_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_2_3p0*cp_5_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cp_0_3p0*cp_4_2p0 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((8.0*cp_0_3p0*sf[3]*cs_6*cs_7 + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ol
*/
double obj_igad_ol(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_ol(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);

    sf[0]          = -x[0] + x[2] + 1.0;
    sf[1]          = x[0] - x[2];
    sf[2]          = x[0]*x[1] - x[0] - x[1] - x[2] + 1.0;
    sf[3]          = -x[0]*x[1] + x[0] + x[2];
    sf[4]          = x[1];


    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4] + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[3])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*sf[3])) + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_ol(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of opx
*/
double obj_igad_opx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_opx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    

    sf[0]          =x[0]*x[1] - x[0]*x[5] +x[0]*x[7] - x[0] +x[1]*x[3] - x[1] - x[3]*x[5] +x[3]*x[7] - x[3] +x[5] - x[7] + 1.0;
    sf[1]          = -x[0]*x[1] +x[0]*x[5] - x[0]*x[7] +x[0] - x[1]*x[3] +x[3]*x[5] - x[3]*x[7] +x[3];
    sf[2]          =x[1] - x[4] - 2.0*x[5] - x[6] +x[7];
    sf[3]          =x[4];
    sf[4]          =x[6];
    sf[5]          =x[5];
    sf[6]          =x[0]*x[2] +x[0]*x[7] - x[0] - x[1]*x[3] - x[2] +x[3]*x[5] - x[3]*x[7] +x[3] - x[7] + 1.0;
    sf[7]          = -x[0]*x[2] - x[0]*x[7] +x[0] +x[1]*x[3] - x[3]*x[5] +x[3]*x[7] - x[3];
    sf[8]          =x[2];
    sf[9]          =x[7];
    sf[10]          = 1.0 - 0.5*x[1];
    sf[11]          = 0.5*x[1];
    
    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cs_10 = csqrt(sf[10]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cs_10*sf[6])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_10*sf[1]*sf[7])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*cs_10*sf[7])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cs_10*sf[8] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[2]*sf[6])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[4]*sf[6] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((2.8284*cs_0*cp_10_0p25*cp_11_0p25*cs_5*sf[6] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((1.4142*cp_10_0p25*cp_11_0p25*sf[3]*sf[6] + d_em[7])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((cs_10*sf[2]*sf[9] + d_em[8])) + mu_Gex[8];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of cpx
*/
double obj_igad_cpx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_cpx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] +x[0]*x[3] - x[0]*x[7] +x[0]*x[8] - x[0] +x[1]*x[4] - x[1] +x[3]*x[4] - x[3] - x[4]*x[7] +x[4]*x[8] - x[4] +x[7] - x[8] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[3] +x[0]*x[7] - x[0]*x[8] +x[0] - x[1]*x[4] - x[3]*x[4] +x[4]*x[7] - x[4]*x[8] +x[4];
    sf[2]          =x[1] +x[3] - x[5] - x[6] - 2.0*x[7] +x[8];
    sf[3]          =x[5];
    sf[4]          =x[6];
    sf[5]          =x[7];
    sf[6]          = -x[0]*x[2] - x[1]*x[4] +x[2] - x[3]*x[4] +x[4]*x[7] - x[4]*x[8] +x[4];
    sf[7]          =x[0]*x[2] +x[1]*x[4] +x[3]*x[4] - x[4]*x[7] +x[4]*x[8] - x[4];
    sf[8]          = -x[2] - x[3] - x[8] + 1.0;
    sf[9]          =x[3];
    sf[10]          =x[8];
    sf[11]          = 1.0 - 0.5*x[1];
    sf[12]          = 0.5*x[1];
    
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cp_12_0p25 = cpow(sf[12], 0.25);
    double complex cs_11 = csqrt(sf[11]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cs_11*sf[8])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_11*sf[1]*sf[7])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[2]*sf[8])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[4]*sf[8] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*cp_11_0p25*cp_12_0p25*sf[3]*sf[8] + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.8284*cs_0*cp_11_0p25*cp_12_0p25*cs_5*sf[8] + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((cs_11*sf[2]*sf[9] + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cs_11*sf[6])) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cs_11*sf[7])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((sf[10]*cs_11*sf[2] + d_em[9])) + mu_Gex[9];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;
    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_cpx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ilm
*/
double obj_igad_ilm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_ilm(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = -0.5*x[0]*x[1] + 0.5*x[0] + 0.5*x[2];
    sf[1]          = 0.5*x[0] - 0.5*x[3];
    sf[2]          = 1.0 - x[0];
    sf[3]          = 0.5*x[0]*x[1] - 0.5*x[2] + 0.5*x[3];
    sf[4]          = -0.5*x[0]*x[1] + 0.5*x[0] - 0.5*x[2];
    sf[5]          = 0.5*x[0] + 0.5*x[3];
    sf[6]          = 1.0 - x[0];
    sf[7]          = 0.5*x[0]*x[1] + 0.5*x[2] - 0.5*x[3];
    
    
    double complex cp_0_0p25 = cpow(sf[0], 0.25);
    double complex cp_1_0p25 = cpow(sf[1], 0.25);
    double complex cp_4_0p25 = cpow(sf[4], 0.25);
    double complex cp_5_0p25 = cpow(sf[5], 0.25);
    double complex cp_3_0p25 = cpow(sf[3], 0.25);
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_2 = csqrt(sf[2]);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_3 = csqrt(sf[3]);
    mu[0]          = gb[0] + R*T*rlog((cs_0*cs_5 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*cp_0_0p25*cp_1_0p25*cp_4_0p25*cp_5_0p25 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cs_2*cs_6 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cs_3*cs_5 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((2.0*cp_1_0p25*cp_3_0p25*cp_5_0p25*cp_7_0p25 + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_ilm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of nph
*/
double obj_igad_nph(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_nph(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = 0.25*x[0]*x[1] + 0.75*x[1]*x[4] - x[1] + 0.25*x[2] - x[4] + 1.0;
    sf[1]          = -0.25*x[0]*x[1] - 0.75*x[1]*x[4] + x[1] - 0.25*x[2];
    sf[2]          = x[4];
    sf[3]          = 0.25*x[0]*x[1] - x[0] + 0.75*x[1]*x[4] - x[1] - 0.75*x[2] + 1.0;
    sf[4]          = -0.25*x[0]*x[1] - 0.75*x[1]*x[4] + x[1] + 0.75*x[2];
    sf[5]          = x[0];
    sf[6]          = -0.25*x[0] - x[3] + 0.75*x[4] + 1.0;
    sf[7]          = 0.25*x[0] - 0.75*x[4];
    sf[8]          = x[3];
    
    
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_6_1p5 = cpow(sf[6], 1.5);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cs_7 = csqrt(sf[7]);
    mu[0]          = gb[0] + R*T*rlog((cp_0_3p0*sf[3]*cp_6_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((3.0792*cp_0_3p0*sf[5]*cp_6_1p5*cs_7)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_1_3p0*sf[4]*cp_6_2p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_0_3p0*sf[4]*cp_6_2p0)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((6.75*cp_0_2p0*sf[2]*sf[5]*cp_6_2p0 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((cp_0_3p0*sf[3]*cp_8_2p0 + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;
    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_nph(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of lct
*/
double obj_igad_lct(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_lct(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0];
    sf[1]          = 1.0 - x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0] + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1] + d_em[1])) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_lct(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of kals
*/
double obj_igad_kals(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_kals(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0];
    sf[1]          = 1.0 - x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[1] + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0] + d_em[1])) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_kals(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of mel
*/
double obj_igad_mel(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_igad_mel(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[1];
    sf[1]          = 1.0 - x[1];
    sf[2]          = x[0]*x[2] + x[0]*x[3] - x[0] - x[2] - x[3] + 1.0;
    sf[3]          = -x[0]*x[2] - x[0]*x[3] + x[0];
    sf[4]          = x[2];
    sf[5]          = x[3];
    sf[6]          = -x[1] + 0.5*x[2] + 0.5*x[3];
    sf[7]          = x[1] - 0.5*x[2] - 0.5*x[3] + 1.0;
    
    
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    double complex cs_6 = csqrt(sf[6]);
    double complex cs_7 = csqrt(sf[7]);
    mu[0]          = gb[0] + R*T*rlog((2.0*cp_1_2p0*sf[4]*cs_6*cs_7)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_2p0*sf[2]*sf[7])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_1_2p0*sf[3]*sf[7])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((4.0*sf[0]*sf[1]*sf[4]*sf[7] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((2.0*cp_1_2p0*sf[5]*cs_6*cs_7 + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_igad_mel(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**************************************************************************************/
/**************************************************************************************/
/**************************************************************************************/
/**************************************************************************************/
    
/**
    Endmember fraction of g
*/
void px_mtl_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] + 1.0/3.0*x[0]*x[4] -x[0] -x[1]*x[3] -x[1] -x[2] - 1.0/3.0*x[3]*x[4] + x[3] -x[4] + 1.0;
        p[1]           = -x[0]*x[1] - 1.0/3.0*x[0]*x[4] + x[0] + x[1]*x[3] + 1.0/3.0*x[3]*x[4] -x[3];
        p[2]           = x[1];
        p[3]           = -x[0]*x[2] + 3.0*x[1]*x[3] + x[2] + x[3]*x[4] - 3.0*x[3];
        p[4]           = x[0]*x[2] - 3.0*x[1]*x[3] -x[3]*x[4] + 3.0*x[3];
        p[5]           = x[4];
}

    
/**
    Endmember fraction of fp
*/
void px_mtl_fp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of mpv
*/
void px_mtl_mpv(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] -x[0] -x[1] -x[2] -x[3] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + x[0];
        p[2]           = x[2];
        p[3]           = x[1];
        p[4]           = x[3];
}
/**
    Endmember fraction of cpv
*/
void px_mtl_cpv(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] -x[0] -x[1] -x[2] -x[3] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[2] -x[0]*x[3] + x[0];
        p[2]           = x[2];
        p[3]           = x[1];
        p[4]           = x[3];
}

    
/**
    Endmember fraction of crn
*/
void px_mtl_crn(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = x[0]*x[1] -x[0] -x[1] + 1.0;
        p[2]           = -x[0]*x[1] + x[0];
}

    
/**
    Endmember fraction of cf
*/
void px_mtl_cf(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] -x[3] -x[4] + 1.0;
        p[1]           = x[3];
        p[2]           = x[0] + x[1]*x[3] + x[1]*x[4] -x[1] + x[2]*x[3] + x[2]*x[4] -x[2];
        p[3]           = x[0]*x[1] + x[2]*x[3] + x[2]*x[4] -x[2];
        p[4]           = -x[0]*x[1] -x[1]*x[3] -x[1]*x[4] + x[1] - 2.0*x[2]*x[3] - 2.0*x[2]*x[4] + 2.0*x[2];
        p[5]           = x[4];
}

    
/**
    Endmember fraction of nal
*/
void px_mtl_nal(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[5];
        p[1]           = x[4];
        p[2]           = x[0] -x[4] - 0.833333333333333*x[5];
        p[3]           = -x[0] + x[1]*x[4] + x[1]*x[5] -x[1] -x[2]*x[4] -x[2]*x[5] + x[2] - 1.0/6.0*x[5] + 1.0;
        p[4]           = -x[0]*x[1] - 1.0/6.0*x[1]*x[5] + x[1] - 1.0/3.0*x[2]*x[4] - 1.0/3.0*x[2]*x[5] + 1.0/3.0*x[2] + 2.0/3.0*x[3];
        p[5]           = -x[1]*x[4] -x[1]*x[5] + x[2]*x[4] + x[2]*x[5] -x[2] + x[3];
        p[6]           = x[0]*x[1] + 1.0/6.0*x[1]*x[5] + 1.0/3.0*x[2]*x[4] + 1.0/3.0*x[2]*x[5] - 1.0/3.0*x[2] - 1.66666666666667*x[3];
}

    
/**
    Endmember fraction of aki
*/
void px_mtl_aki(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = x[0]*x[1] -x[0] -x[1] + 1.0;
        p[2]           = -x[0]*x[1] + x[0];
}

    
/**
    Endmember fraction of ol
*/
void px_mtl_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of wad
*/
void px_mtl_wad(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of ring
*/
void px_mtl_ring(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 -x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of cpx
*/
void px_mtl_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] -x[2] -x[3] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[3] + x[0] -x[1]*x[4] -x[3]*x[4] + x[4];
        p[2]           = x[1];
        p[3]           = x[3];
        p[4]           = -x[0]*x[2] -x[1]*x[4] + x[2] -x[3]*x[4] + x[4];
        p[5]           = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] -x[0] + 2.0*x[1]*x[4] + 2.0*x[3]*x[4] - 2.0*x[4];
}

    
/**
    Endmember fraction of opx
*/
void px_mtl_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] -x[1] -x[2] - 0.5*x[3] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[2] + x[0] - 0.5*x[3];
        p[2]           = x[0]*x[1] + x[0]*x[2] + x[3];
        p[3]           = x[2];
        p[4]           = x[1];
}

    
/**
    Endmember fraction of hpx
*/
void px_mtl_hpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] -x[1] -x[2] - 0.5*x[3] + 1.0;
        p[1]           = -x[0]*x[1] -x[0]*x[2] + x[0] - 0.5*x[3];
        p[2]           = x[0]*x[1] + x[0]*x[2] + x[3];
        p[3]           = x[2];
        p[4]           = x[1];
}


/**
    Update dpdx matrix of g
*/
void dpdx_mtl_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] + 1.0/3.0*x[4] - 1.0;      dp_dx[0][1] = x[0] -x[3] - 1.0;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = -x[1] - 1.0/3.0*x[4] + 1.0;      dp_dx[0][4] = 1.0/3.0*x[0] - 1.0/3.0*x[3] - 1.0;      
    dp_dx[1][0] = -x[1] - 1.0/3.0*x[4] + 1.0;      dp_dx[1][1] = -x[0] + x[3];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = x[1] + 1.0/3.0*x[4] - 1.0;      dp_dx[1][4] = -1.0/3.0*x[0] + 1.0/3.0*x[3];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = -x[2];      dp_dx[3][1] = 3.0*x[3];      dp_dx[3][2] = 1.0 -x[0];      dp_dx[3][3] = 3.0*x[1] + x[4] - 3.0;      dp_dx[3][4] = x[3];      
    dp_dx[4][0] = x[2];      dp_dx[4][1] = -3.0*x[3];      dp_dx[4][2] = x[0];      dp_dx[4][3] = -3.0*x[1] -x[4] + 3.0;      dp_dx[4][4] = -x[3];      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 1.00;      
}


/**
    Update dpdx matrix of fp
*/
void dpdx_mtl_fp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of mpv
*/
void dpdx_mtl_mpv(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] + x[2] + x[3] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = x[0] - 1.0;      
    dp_dx[1][0] = -x[1] -x[2] -x[3] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = -x[0];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 1.00;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.00;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.00;      
}

/**
    Update dpdx matrix of cpv
*/
void dpdx_mtl_cpv(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] + x[2] + x[3] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = x[0] - 1.0;      
    dp_dx[1][0] = -x[1] -x[2] -x[3] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = -x[0];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 1.00;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.00;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.00;      
}

/**
    Update dpdx matrix of crn
*/
void dpdx_mtl_crn(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      
    dp_dx[2][0] = 1.0 -x[1];      dp_dx[2][1] = -x[0];      
}


/**
    Update dpdx matrix of cf
*/
void dpdx_mtl_cf(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = -1.00;      dp_dx[0][4] = -1.00;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 1.00;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 1.00;      dp_dx[2][1] = x[3] + x[4] - 1.0;      dp_dx[2][2] = x[3] + x[4] - 1.0;      dp_dx[2][3] = x[1] + x[2];      dp_dx[2][4] = x[1] + x[2];      
    dp_dx[3][0] = x[1];      dp_dx[3][1] = x[0];      dp_dx[3][2] = x[3] + x[4] - 1.0;      dp_dx[3][3] = x[2];      dp_dx[3][4] = x[2];      
    dp_dx[4][0] = -x[1];      dp_dx[4][1] = -x[0] -x[3] -x[4] + 1.0;      dp_dx[4][2] = -2.0*x[3] - 2.0*x[4] + 2.0;      dp_dx[4][3] = -x[1] - 2.0*x[2];      dp_dx[4][4] = -x[1] - 2.0*x[2];      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 1.00;      
}


/**
    Update dpdx matrix of nal
*/
void dpdx_mtl_nal(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 0.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 1.00;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 1.00;      dp_dx[1][5] = 0.0;      
    dp_dx[2][0] = 1.00;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = -1.00;      dp_dx[2][5] = -0.833333333333333;      
    dp_dx[3][0] = -1.00;      dp_dx[3][1] = x[4] + x[5] - 1.0;      dp_dx[3][2] = -x[4] -x[5] + 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = x[1] -x[2];      dp_dx[3][5] = x[1] -x[2] - 1.0/6.0;      
    dp_dx[4][0] = -x[1];      dp_dx[4][1] = -x[0] - 1.0/6.0*x[5] + 1.0;      dp_dx[4][2] = -1.0/3.0*x[4] - 1.0/3.0*x[5] + 1.0/3.0;      dp_dx[4][3] = 2.0/3.0;      dp_dx[4][4] = -1.0/3.0*x[2];      dp_dx[4][5] = -1.0/6.0*x[1] - 1.0/3.0*x[2];      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = -x[4] -x[5];      dp_dx[5][2] = x[4] + x[5] - 1.0;      dp_dx[5][3] = 1.00;      dp_dx[5][4] = -x[1] + x[2];      dp_dx[5][5] = -x[1] + x[2];      
    dp_dx[6][0] = x[1];      dp_dx[6][1] = x[0] + 1.0/6.0*x[5];      dp_dx[6][2] = 1.0/3.0*x[4] + 1.0/3.0*x[5] - 1.0/3.0;      dp_dx[6][3] = -1.66666666666667;      dp_dx[6][4] = 1.0/3.0*x[2];      dp_dx[6][5] = 1.0/6.0*x[1] + 1.0/3.0*x[2];      
}


/**
    Update dpdx matrix of aki
*/
void dpdx_mtl_aki(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      
    dp_dx[2][0] = 1.0 -x[1];      dp_dx[2][1] = -x[0];      
}


/**
    Update dpdx matrix of ol
*/
void dpdx_mtl_ol(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of wad
*/
void dpdx_mtl_wad(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of ring
*/
void dpdx_mtl_ring(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      
    dp_dx[1][0] = 1.00;      
}


/**
    Update dpdx matrix of cpx
*/
void dpdx_mtl_cpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = -1.00;      dp_dx[0][4] = 0.0;      
    dp_dx[1][0] = -x[1] -x[3] + 1.0;      dp_dx[1][1] = -x[0] -x[4];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[0] -x[4];      dp_dx[1][4] = -x[1] -x[3] + 1.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.00;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.00;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = -x[2];      dp_dx[4][1] = -x[4];      dp_dx[4][2] = 1.0 -x[0];      dp_dx[4][3] = -x[4];      dp_dx[4][4] = -x[1] -x[3] + 1.0;      
    dp_dx[5][0] = x[1] + x[2] + x[3] - 1.0;      dp_dx[5][1] = x[0] + 2.0*x[4];      dp_dx[5][2] = x[0];      dp_dx[5][3] = x[0] + 2.0*x[4];      dp_dx[5][4] = 2.0*x[1] + 2.0*x[3] - 2.0;      
}


/**
    Update dpdx matrix of opx
*/
void dpdx_mtl_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = -0.500;      
    dp_dx[1][0] = -x[1] -x[2] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = -0.500;      
    dp_dx[2][0] = x[1] + x[2];      dp_dx[2][1] = x[0];      dp_dx[2][2] = x[0];      dp_dx[2][3] = 1.00;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 1.00;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      
}


/**
    Update dpdx matrix of hpx
*/
void dpdx_mtl_hpx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.00;      dp_dx[0][1] = -1.00;      dp_dx[0][2] = -1.00;      dp_dx[0][3] = -0.500;      
    dp_dx[1][0] = -x[1] -x[2] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = -0.500;      
    dp_dx[2][0] = x[1] + x[2];      dp_dx[2][1] = x[0];      dp_dx[2][2] = x[0];      dp_dx[2][3] = 1.00;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.00;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 1.00;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      
}

    
/**
    Objective function of g
*/
double obj_mtl_g(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_g(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] + 1.0/3.0*x[0]*x[4] - x[0] - x[1]*x[3] - x[1] - 1.0/3.0*x[3]*x[4] + x[3] - 1.0/3.0*x[4] + 1.0;
    sf[1]          = -x[0]*x[1] - 1.0/3.0*x[0]*x[4] + x[0] + x[1]*x[3] + 1.0/3.0*x[3]*x[4] - x[3];
    sf[2]          = x[1];
    sf[3]          = 1.0/3.0*x[4];
    sf[4]          = -x[2] - 0.5*x[4] + 1.0;
    sf[5]          = -0.5*x[0]*x[2] + 1.5*x[1]*x[3] + 0.5*x[2] + 0.5*x[3]*x[4] - 1.5*x[3];
    sf[6]          = 0.5*x[0]*x[2] - 1.5*x[1]*x[3] - 0.5*x[3]*x[4] + 1.5*x[3];
    sf[7]          = 0.5*x[2] + 0.5*x[4];
    
    
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_3p0*cp_4_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_3p0*cp_4_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_2_3p0*cp_4_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((4.0*cp_0_3p0*sf[5]*sf[7])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((4.0*cp_0_3p0*sf[6]*sf[7])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((27.0*cp_0_2p0*sf[3]*sf[4]*sf[7] + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of fp
*/
double obj_mtl_fp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mtl_fp(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1])) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_fp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of mpv
*/
double obj_mtl_mpv(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_mpv(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = x[2];
    sf[1]          = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] - x[0] - x[1] - x[2] - x[3] + 1.0;
    sf[2]          = -x[0]*x[1] - x[0]*x[2] - x[0]*x[3] + x[0];
    sf[3]          = 0.5*x[3];
    sf[4]          = x[1] + 0.5*x[3];
    sf[5]          = x[1];
    sf[6]          = 1.0 - x[1];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[1]*sf[6])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[2]*sf[6])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[6] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[4]*sf[5])) + mu_Gex[3];
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[4]          = gb[4] + R*T*rlog((2.0*cs_3*cs_4*sf[6] + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_mpv(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of cpv
*/
double obj_mtl_cpv(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_cpv(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = x[2];
    sf[1]          = x[0]*x[1] + x[0]*x[2] + x[0]*x[3] - x[0] - x[1] - x[2] - x[3] + 1.0;
    sf[2]          = -x[0]*x[1] - x[0]*x[2] - x[0]*x[3] + x[0];
    sf[3]          = 0.5*x[3];
    sf[4]          = x[1] + 0.5*x[3];
    sf[5]          = x[1];
    sf[6]          = 1.0 - x[1];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[1]*sf[6])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[2]*sf[6])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[6] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[4]*sf[5])) + mu_Gex[3];
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[4]          = gb[4] + R*T*rlog((2.0*cs_3*cs_4*sf[6] + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_cpv(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
       
/**
    Objective function of crn
*/
double obj_mtl_crn(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mtl_crn(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[0]*x[1] + x[0];
    sf[2]          = x[1];
    sf[3]          = x[1];
    sf[4]          = 1.0 - x[1];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[2]*sf[3])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*sf[4])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*sf[4])) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_crn(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of cf
*/
double obj_mtl_cf(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_cf(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = x[3];
    sf[1]          = x[1]*x[3] + x[1]*x[4] - x[1] + x[2]*x[3] + x[2]*x[4] - x[2] - x[3] - x[4] + 1.0;
    sf[2]          = -x[1]*x[3] - x[1]*x[4] + x[1] - x[2]*x[3] - x[2]*x[4] + x[2];
    sf[3]          = x[4];
    sf[4]          = -0.5*x[0]*x[1] + 0.5*x[0] - 0.5*x[2]*x[3] - 0.5*x[2]*x[4] + 0.5*x[2];
    sf[5]          = 0.5*x[0]*x[1] + 0.5*x[2]*x[3] + 0.5*x[2]*x[4] - 0.5*x[2];
    sf[6]          = -x[0] - 0.5*x[4] + 1.0;
    sf[7]          = 0.5*x[0] + 0.5*x[4];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[1]*sf[6])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*sf[6] + d_em[1])) + mu_Gex[1];
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_7 = csqrt(sf[7]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_6 = csqrt(sf[6]);
    mu[2]          = gb[2] + R*T*rlog((2.0*sf[1]*cs_4*cs_7)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((2.0*sf[2]*cs_5*cs_7)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((2.0*sf[2]*cs_4*cs_7)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((2.0*sf[3]*cs_6*cs_7 + d_em[5])) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_cf(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of nal
*/
double obj_mtl_nal(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_nal(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = x[4];
    sf[1]          = x[1]*x[4] + x[1]*x[5] - x[1] - x[2]*x[4] - x[2]*x[5] + x[2] - x[4] - x[5] + 1.0;
    sf[2]          = -x[1]*x[4] - x[1]*x[5] + x[1] + x[2]*x[4] + x[2]*x[5] - x[2];
    sf[3]          = x[5];
    sf[4]          = -x[1] + x[3] + 1.0;
    sf[5]          = x[1] - x[3];
    sf[6]          = 0.5*x[0]*x[1] - 0.5*x[0] + 0.0833333333333333*x[1]*x[5] - 0.5*x[1] + 1.0/6.0*x[2]*x[4] + 1.0/6.0*x[2]*x[5] - 1.0/6.0*x[2] - 1.0/3.0*x[3] - 0.0833333333333333*x[5] + 0.5;
    sf[7]          = -0.5*x[0]*x[1] - 0.0833333333333333*x[1]*x[5] + 0.5*x[1] - 1.0/6.0*x[2]*x[4] - 1.0/6.0*x[2]*x[5] + 1.0/6.0*x[2] + 1.0/3.0*x[3];
    sf[8]          = x[0];
    sf[9]          = -0.5*x[0] + 0.0833333333333333*x[5] + 0.5;
    
    
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_8_2p5 = cpow(sf[8], 2.5);
    double complex cp_8_3p0 = cpow(sf[8], 3.0);
    double complex cp_6_1p5 = cpow(sf[6], 1.5);
    double complex cp_9_1p5 = cpow(sf[9], 1.5);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_7_1p5 = cpow(sf[7], 1.5);
    double complex cs_9 = csqrt(sf[9]);
    mu[0]          = gb[0] + R*T*rlog((3.8639000000000001*sf[3]*cp_4_2p0*cp_8_2p5*cs_9 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*cp_4_2p0*cp_8_3p0 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[1]*cp_4_2p0*cp_8_3p0)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((8.0*sf[1]*cp_4_2p0*cp_6_1p5*cp_9_1p5)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((8.0*sf[2]*cp_5_2p0*cp_7_1p5*cp_9_1p5)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((8.0*sf[2]*cp_4_2p0*cp_6_1p5*cp_9_1p5)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((8.0*sf[2]*cp_5_2p0*cp_6_1p5*cp_9_1p5)) + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_nal(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of aki
*/
double obj_mtl_aki(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mtl_aki(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = x[1];
    sf[1]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[2]          = -x[0]*x[1] + x[0];
    sf[3]          = x[1];
    sf[4]          = 1.0 - x[1];
    
    
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_2 = csqrt(sf[2]);
    mu[0]          = gb[0] + R*T*rlog((cs_0*cs_3)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_1*cs_4)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cs_2*cs_4)) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_aki(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ol
*/
double obj_mtl_ol(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mtl_ol(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_2p0)) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_ol(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of wad
*/
double obj_mtl_wad(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mtl_wad(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_2p0)) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_wad(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ring
*/
double obj_mtl_ring(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mtl_ring(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_0_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_1_2p0)) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_ring(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of cpx
*/
double obj_mtl_cpx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_cpx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] + x[0]*x[3] - x[0] + x[1]*x[4] - x[1] + x[3]*x[4] - x[3] - x[4] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[3] + x[0] - x[1]*x[4] - x[3]*x[4] + x[4];
    sf[2]          = x[1] + x[3];
    sf[3]          = -x[0]*x[2] - x[1]*x[4] + x[2] - x[3]*x[4] + x[4];
    sf[4]          = x[0]*x[2] + x[1]*x[4] + x[3]*x[4] - x[4];
    sf[5]          = -x[2] - x[3] + 1.0;
    sf[6]          = x[3];
    sf[7]          = 1.0 - 0.5*x[1];
    sf[8]          = 0.5*x[1];
    
    
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cp_8_0p25 = cpow(sf[8], 0.25);
    double complex cs_7 = csqrt(sf[7]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[5]*cs_7)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[4]*cs_7)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((1.4142*sf[2]*sf[5]*cp_7_0p25*cp_8_0p25)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[2]*sf[6]*cs_7 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*sf[3]*cs_7)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[0]*sf[4]*cs_7)) + mu_Gex[5];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;
    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_cpx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of opx
*/
double obj_mtl_opx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_opx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] + x[0]*x[2] - x[0] - x[1] + 0.5*x[3] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[2] + x[0] - 0.5*x[3];
    sf[2]          = x[1];
    sf[3]          = x[2];
    sf[4]          = -x[0] - x[2] - 0.5*x[3] + 1.0;
    sf[5]          = x[0] + 0.5*x[3];
    sf[6]          = 1.0 - 0.5*x[1];
    sf[7]          = 0.5*x[1];
    
    
    double complex cp_6_0p25 = cpow(sf[6], 0.25);
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cs_6 = csqrt(sf[6]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4]*cs_6)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[5]*cs_6)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[5]*cs_6)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*sf[3]*cs_6 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*sf[2]*sf[4]*cp_6_0p25*cp_7_0p25)) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of hpx
*/
double obj_mtl_hpx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mtl_hpx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[0]*x[1] + x[0]*x[2] - x[0] - x[1] + 0.5*x[3] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[2] + x[0] - 0.5*x[3];
    sf[2]          = x[1];
    sf[3]          = x[2];
    sf[4]          = -x[0] - x[2] - 0.5*x[3] + 1.0;
    sf[5]          = x[0] + 0.5*x[3];
    sf[6]          = 1.0 - 0.5*x[1];
    sf[7]          = 0.5*x[1];
    
    double complex cp_6_0p25 = cpow(sf[6], 0.25);
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cs_6 = csqrt(sf[6]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4]*cs_6)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[1]*sf[5]*cs_6)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[0]*sf[5]*cs_6)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*sf[3]*cs_6 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((1.4142*sf[2]*sf[4]*cp_6_0p25*cp_7_0p25)) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mtl_hpx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}




/**************************************************************************************/
/**************************************************************************************/
/*   Metapelite ext DB (White et al., 2014; Green et al., 2016; Evans & Forst, 2021)  */
/**************************************************************************************/
/**************************************************************************************/
/**
    Update dpdx matrix of liq_mp
*/
void dpdx_mpe_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 1.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 0.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = x[2];      dp_dx[1][2] = x[1];      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0 - x[2];      dp_dx[2][2] = -x[1];      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      
    dp_dx[4][0] = -1.0;      dp_dx[4][1] = -1.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = -1.0;      dp_dx[4][4] = -1.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = -1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 1.0 - x[5];      dp_dx[5][5] = -x[4];      dp_dx[5][6] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = x[5];      dp_dx[6][5] = x[4];      dp_dx[6][6] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 1.0;      
}


/**
    Update dpdx matrix of fsp_mp
*/
void dpdx_mpe_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = 0.0;
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;
}

/**
    Update dpdx matrix of plc_mpe - same p() formulas as fsp (p=[1-ca-k, ca, k]).
*/
void dpdx_mpe_plc(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;
    dp_dx[1][0] = 1.0;       dp_dx[1][1] = 0.0;
    dp_dx[2][0] = 0.0;       dp_dx[2][1] = 1.0;
}


/**
    Update dpdx matrix of bi_mp
*/
void dpdx_mpe_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[3] + 3.0*x[1] + x[4] + x[2] - 1.0;      dp_dx[0][1] = 3.0*x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = x[0] - 1.0;      dp_dx[0][4] = x[0] - 1.0;      dp_dx[0][5] = -2.0/3.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = -1.0/3.0;      
    dp_dx[2][0] = -x[3] - 3.0*x[1] - x[4] - x[2];      dp_dx[2][1] = -3.0*x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = -x[0];      dp_dx[2][4] = -x[0];      dp_dx[2][5] = 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      dp_dx[4][5] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 1.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 1.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      
}



/**
    Update dpdx matrix of g_mp
*/
void dpdx_mpe_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = x[0] - 1.0;      dp_dx[0][3] = -1.0;      
    dp_dx[1][0] = -x[2] - x[1] + 1.0;      dp_dx[1][1] = -x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 1.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.0;      
}



/**
    Update dpdx matrix of ep_mp
*/
void dpdx_mpe_scp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -2.0/3.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = -1.0/3.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      
}

void dpdx_mpe_ep(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 2.0;      
    dp_dx[2][0] = 1.0;      dp_dx[2][1] = -1.0;      
}

/**
    Update dpdx matrix of ma_mp
*/
void dpdx_mpe_ma(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = -1.0;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 1.0 - x[1];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}

/**
    Update dpdx matrix of mu_mp
*/
void dpdx_mpe_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = -1.0;      
    dp_dx[1][0] = x[1] - 1.0;      dp_dx[1][1] = x[0] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      dp_dx[1][4] = 0.0;      
    dp_dx[2][0] = 1.0 - x[1];      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 1.0;      dp_dx[3][4] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 1.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 1.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      
}

/**
    Update dpdx matrix of opx_mp
*/
void dpdx_mpe_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[4] + x[1] - 1.0;      dp_dx[0][1] = 0.5*x[5] + x[0] - 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -1.0;      dp_dx[0][4] = 0.5*x[5] + x[0] - 1.0;      dp_dx[0][5] = 0.5*x[4] + 0.5*x[1] - 0.5;      
    dp_dx[1][0] = -x[3] - x[1] - x[2] + 1.0;      dp_dx[1][1] = 0.5*x[5] - x[0];      dp_dx[1][2] = -x[0];      dp_dx[1][3] = -x[0];      dp_dx[1][4] = 0.5*x[5];      dp_dx[1][5] = 0.5*x[4] + 0.5*x[1] - 0.5;      
    dp_dx[2][0] = -x[4] + x[3] + x[2];      dp_dx[2][1] = -x[5];      dp_dx[2][2] = x[0];      dp_dx[2][3] = x[0];      dp_dx[2][4] = -x[5] - x[0];      dp_dx[2][5] = -x[4] - x[1] + 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 1.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 1.0;      dp_dx[6][5] = 0.0;      
}

/**
    Update dpdx matrix of sa_mp
*/
void dpdx_mpe_sa(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -0.25;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = -x[2] - x[1] + 1.0;      dp_dx[2][1] = -x[0];      dp_dx[2][2] = -x[0];      dp_dx[2][3] = -0.75;      
    dp_dx[3][0] = x[2] + x[1];      dp_dx[3][1] = x[0];      dp_dx[3][2] = x[0];      dp_dx[3][3] = 1.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.0;      dp_dx[4][3] = 0.0;      
}

/**
    Update dpdx matrix of cd
*/
void dpdx_mpe_cd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = -1.0;      
    dp_dx[1][0] = 1.0 -x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.00;      dp_dx[3][2] = 0.0;      
}

/**
    Update dpdx matrix of st_mp
*/
void dpdx_mpe_st(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = -1.0;      dp_dx[0][3] = -4.0/3.0;      
    dp_dx[1][0] = 1.0 - x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      dp_dx[1][3] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 4.0/3.0;      
}

/**
    Update dpdx matrix of chl_mp
*/
void dpdx_mpe_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -x[2] + x[3] - x[4] - x[1];      dp_dx[0][1] = 0.25*x[5] + 1.25*x[6] - x[0];      dp_dx[0][2] = 1.25*x[6] - x[0];      dp_dx[0][3] = 0.25*x[5] + x[0] - 1.0;      dp_dx[0][4] = -0.25*x[5] + 1.25*x[6] - x[0] + 2.0;      dp_dx[0][5] = 0.25*x[3] - 0.25*x[4] + 0.25*x[1] - 0.25;      dp_dx[0][6] = 1.25*x[2] + 1.25*x[4] + 1.25*x[1] - 1.25;      
    dp_dx[1][0] = 2.0*x[2] + x[4] + 3.0*x[1] - 2.0;      dp_dx[1][1] = -1.25*x[5] - 2.25*x[6] + 3.0*x[0] - 1.0;      dp_dx[1][2] = -2.25*x[6] + 2.0*x[0] - 1.0;      dp_dx[1][3] = -1.25*x[5];      dp_dx[1][4] = 1.25*x[5] - 2.25*x[6] + x[0] - 1.0;      dp_dx[1][5] = -1.25*x[3] + 1.25*x[4] - 1.25*x[1] + 1.25;      dp_dx[1][6] = -2.25*x[2] - 2.25*x[4] - 2.25*x[1] + 2.25;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      dp_dx[2][4] = -1.0;      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      
    dp_dx[3][0] = x[2] - x[3] + x[4] + x[1];      dp_dx[3][1] = -0.25*x[5] - 1.25*x[6] + x[0];      dp_dx[3][2] = -1.25*x[6] + x[0];      dp_dx[3][3] = -0.25*x[5] - x[0];      dp_dx[3][4] = 0.25*x[5] - 1.25*x[6] + x[0];      dp_dx[3][5] = -0.25*x[3] + 0.25*x[4] - 0.25*x[1] + 0.25;      dp_dx[3][6] = -1.25*x[2] - 1.25*x[4] - 1.25*x[1] + 1.25;      
    dp_dx[4][0] = -x[2] - x[4] - x[1] + 1.0;      dp_dx[4][1] = x[6] - x[0];      dp_dx[4][2] = x[6] - x[0];      dp_dx[4][3] = 0.0;      dp_dx[4][4] = x[6] - x[0];      dp_dx[4][5] = 0.0;      dp_dx[4][6] = x[2] + x[4] + x[1] - 1.0;      
    dp_dx[5][0] = -x[2] - 2.0*x[1] + 1.0;      dp_dx[5][1] = 1.25*x[5] + 1.25*x[6] - 2.0*x[0];      dp_dx[5][2] = 1.25*x[6] - x[0];      dp_dx[5][3] = 1.25*x[5];      dp_dx[5][4] = -1.25*x[5] + 1.25*x[6];      dp_dx[5][5] = 1.25*x[3] - 1.25*x[4] + 1.25*x[1] - 1.25;      dp_dx[5][6] = 1.25*x[2] + 1.25*x[4] + 1.25*x[1] - 1.25;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 1.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = 0.0;      
    dp_dx[7][0] = 0.0;      dp_dx[7][1] = 0.0;      dp_dx[7][2] = 0.0;      dp_dx[7][3] = 1.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = 0.0;      dp_dx[7][6] = 0.0;      
}
/**
    Update dpdx matrix of ctd_mp
*/
void dpdx_mpe_ctd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[1] - 1.0;      dp_dx[0][1] = x[0] - 1.0;      dp_dx[0][2] = -1.0;      
    dp_dx[1][0] = 1.0 - x[1];      dp_dx[1][1] = -x[0];      dp_dx[1][2] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 1.0;      dp_dx[2][2] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      
}

/**
    Update dpdx matrix of sp_mp
*/
void dpdx_mpe_sp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = x[2] + 1.0;      dp_dx[0][1] = 1.0;      dp_dx[0][2] = x[0] - 1.0;      
    dp_dx[1][0] = -x[2] - 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 1.0 - x[0];      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = -1.0;      dp_dx[2][2] = -1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      
}

/**
    Update dpdx matrix of ilm
*/
void dpdx_mpe_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.00;      
    dp_dx[1][0] = 1.00;      dp_dx[1][1] = -1.00;      
    dp_dx[2][0] = -1.00;      dp_dx[2][1] = 0.0;      
}


/**
    Update dpdx matrix of ilmm_mp
*/
void dpdx_mpe_ilmm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 0.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 1.0;      
    dp_dx[1][0] = 1.0;      dp_dx[1][1] = -1.0;      dp_dx[1][2] = -1.0;      dp_dx[1][3] = -1.0;      
    dp_dx[2][0] = -1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.0;      dp_dx[4][3] = 0.0;      
}

/**
    Update dpdx matrix of mt_mp
*/
void dpdx_mpe_mt(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -2.0;      dp_dx[0][1] = 3.0;      
    dp_dx[1][0] = 3.0;      dp_dx[1][1] = -3.0;      
    dp_dx[2][0] = -1.0;      dp_dx[2][1] = 0.0;      
}


/**
    Update dpdx matrix of fl
*/
void dpdx_mpe_fl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      
    dp_dx[1][0] = 1.0;      
}


/**
    Update dpdx matrix of occm
*/
void dpdx_mpe_occm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = -1.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = -0.50;      dp_dx[0][3] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 1.0;      dp_dx[1][3] = -1.0;      
    dp_dx[2][0] = 1.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = -0.50;      dp_dx[2][3] = 0.25;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 1.0;      dp_dx[3][2] = 0.0;      dp_dx[3][3] = -0.25;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 1.0;      
}


/**
    Update dpdx matrix of po
*/
void dpdx_mpe_po(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 8.0;      
    dp_dx[1][0] = -8.0;      
}


/**
    Update dpdx matrix of amp
*/
void dpdx_mpe_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = 1.0;      dp_dx[0][3] = -0.50;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 1.0;      dp_dx[0][6] = -1.0;      dp_dx[0][7] = -1.0;      dp_dx[0][8] = 0.0;      dp_dx[0][9] = 0.0;      
    dp_dx[1][0] = 0.0;      dp_dx[1][1] = 1.0;      dp_dx[1][2] = -1.0;      dp_dx[1][3] = -0.50;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = 0.0;      dp_dx[1][6] = 1.0;      dp_dx[1][7] = 0.0;      dp_dx[1][8] = 0.0;      dp_dx[1][9] = 0.0;      
    dp_dx[2][0] = 0.0;      dp_dx[2][1] = 0.0;      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 1.0 - x[4];      dp_dx[2][4] = -x[3];      dp_dx[2][5] = 0.0;      dp_dx[2][6] = 0.0;      dp_dx[2][7] = 0.0;      dp_dx[2][8] = 0.0;      dp_dx[2][9] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = 1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 0.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = -1.0;      dp_dx[3][7] = 0.0;      dp_dx[3][8] = 0.0;      dp_dx[3][9] = 0.0;      
    dp_dx[4][0] = x[2] + x[5] - 1.0;      dp_dx[4][1] = x[9];      dp_dx[4][2] = x[0] - 1.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = x[0] - 1.0;      dp_dx[4][6] = x[9];      dp_dx[4][7] = x[9];      dp_dx[4][8] = -1.5;      dp_dx[4][9] = x[1] + x[6] + x[7] - 1.0;      
    dp_dx[5][0] = -x[1] + x[2] + x[5] - x[6] - x[7] + 1.0;      dp_dx[5][1] = -x[0] + 2.0*x[9];      dp_dx[5][2] = x[0];      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = x[0];      dp_dx[5][6] = -x[0] + 2.0*x[9];      dp_dx[5][7] = -x[0] + 2.0*x[9];      dp_dx[5][8] = -2.5;      dp_dx[5][9] = 2.0*x[1] + 2.0*x[6] + 2.0*x[7] - 2.0;      
    dp_dx[6][0] = -x[2] - x[5];      dp_dx[6][1] = -x[9];      dp_dx[6][2] = -x[0];      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = -x[0];      dp_dx[6][6] = -x[9];      dp_dx[6][7] = -x[9];      dp_dx[6][8] = 2.5;      dp_dx[6][9] = -x[1] - x[6] - x[7] + 1.0;      
    dp_dx[7][0] = x[1] - x[2] - x[5] + x[6] + x[7];      dp_dx[7][1] = x[0] - 2.0*x[9];      dp_dx[7][2] = -x[0];      dp_dx[7][3] = 0.0;      dp_dx[7][4] = 0.0;      dp_dx[7][5] = -x[0];      dp_dx[7][6] = x[0] - 2.0*x[9];      dp_dx[7][7] = x[0] - 2.0*x[9];      dp_dx[7][8] = 1.5;      dp_dx[7][9] = -2.0*x[1] - 2.0*x[6] - 2.0*x[7] + 2.0;      
    dp_dx[8][0] = 0.0;      dp_dx[8][1] = 0.0;      dp_dx[8][2] = 0.0;      dp_dx[8][3] = 0.0;      dp_dx[8][4] = 0.0;      dp_dx[8][5] = 0.0;      dp_dx[8][6] = 1.0;      dp_dx[8][7] = 0.0;      dp_dx[8][8] = 0.0;      dp_dx[8][9] = 0.0;      
    dp_dx[9][0] = 0.0;      dp_dx[9][1] = 0.0;      dp_dx[9][2] = 0.0;      dp_dx[9][3] = x[4];      dp_dx[9][4] = x[3];      dp_dx[9][5] = 0.0;      dp_dx[9][6] = 0.0;      dp_dx[9][7] = 0.0;      dp_dx[9][8] = 0.0;      dp_dx[9][9] = 0.0;      
    dp_dx[10][0] = 0.0;      dp_dx[10][1] = 0.0;      dp_dx[10][2] = 0.0;      dp_dx[10][3] = 0.0;      dp_dx[10][4] = 0.0;      dp_dx[10][5] = 0.0;      dp_dx[10][6] = 0.0;      dp_dx[10][7] = 1.0;      dp_dx[10][8] = 0.0;      dp_dx[10][9] = 0.0;      
}


/**
    Update dpdx matrix of aug
*/
void dpdx_mpe_aug(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = -1.0;      dp_dx[0][2] = 0.0;      dp_dx[0][3] = 1.0;      dp_dx[0][4] = 0.0;      dp_dx[0][5] = 0.0;      dp_dx[0][6] = 0.0;      
    dp_dx[1][0] = x[3] + x[4] - 1.0;      dp_dx[1][1] = 0.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = x[0] + 0.5*x[5] - 1.0;      dp_dx[1][4] = x[0] + 0.5*x[5] - 1.0;      dp_dx[1][5] = 0.5*x[3] + 0.5*x[4] - 0.5;      dp_dx[1][6] = 0.0;      
    dp_dx[2][0] = -x[1] - x[4] + 1.0;      dp_dx[2][1] = -x[0];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = 0.5*x[5];      dp_dx[2][4] = -x[0] + 0.5*x[5];      dp_dx[2][5] = 0.5*x[3] + 0.5*x[4] - 0.5;      dp_dx[2][6] = 0.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = 0.0;      dp_dx[3][2] = -1.0;      dp_dx[3][3] = 0.0;      dp_dx[3][4] = 1.0;      dp_dx[3][5] = 0.0;      dp_dx[3][6] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 1.0;      dp_dx[4][3] = 0.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      dp_dx[4][6] = 0.0;      
    dp_dx[5][0] = 0.0;      dp_dx[5][1] = 0.0;      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 0.0;      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 0.0;      dp_dx[5][6] = 1.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 1.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 0.0;      dp_dx[6][5] = 0.0;      dp_dx[6][6] = -1.0;      
    dp_dx[7][0] = x[1] - x[3];      dp_dx[7][1] = x[0];      dp_dx[7][2] = 0.0;      dp_dx[7][3] = -x[0] - x[5];      dp_dx[7][4] = -x[5];      dp_dx[7][5] = -x[3] - x[4] + 1.0;      dp_dx[7][6] = 0.0;      
}


/**
    Update dpdx matrix of dio
*/
void dpdx_mpe_dio(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 0.0;      dp_dx[0][1] = 1.0 - x[2];      dp_dx[0][2] = -x[1];      dp_dx[0][3] = -1.0;      dp_dx[0][4] = -1.0;      dp_dx[0][5] = 0.0;      
    dp_dx[1][0] = x[1] - x[3] - 1.0;      dp_dx[1][1] = x[0] - x[5] - 1.0;      dp_dx[1][2] = 0.0;      dp_dx[1][3] = -x[0] - x[5] - 1.0;      dp_dx[1][4] = 0.0;      dp_dx[1][5] = -x[1] - x[3] + 1.0;      
    dp_dx[2][0] = -x[1] - x[3] + 1.0;      dp_dx[2][1] = -x[0] - x[5];      dp_dx[2][2] = 0.0;      dp_dx[2][3] = -x[0] - x[5];      dp_dx[2][4] = 0.0;      dp_dx[2][5] = -x[1] - x[3] + 1.0;      
    dp_dx[3][0] = 0.0;      dp_dx[3][1] = x[2];      dp_dx[3][2] = x[1];      dp_dx[3][3] = 0.0;      dp_dx[3][4] = -1.0;      dp_dx[3][5] = 0.0;      
    dp_dx[4][0] = 0.0;      dp_dx[4][1] = 0.0;      dp_dx[4][2] = 0.0;      dp_dx[4][3] = 2.0;      dp_dx[4][4] = 0.0;      dp_dx[4][5] = 0.0;      
    dp_dx[5][0] = 2.0*x[3];      dp_dx[5][1] = 2.0*x[5];      dp_dx[5][2] = 0.0;      dp_dx[5][3] = 2.0*x[0] + 2.0*x[5];      dp_dx[5][4] = 0.0;      dp_dx[5][5] = 2.0*x[1] + 2.0*x[3] - 2.0;      
    dp_dx[6][0] = 0.0;      dp_dx[6][1] = 0.0;      dp_dx[6][2] = 0.0;      dp_dx[6][3] = 0.0;      dp_dx[6][4] = 2.0;      dp_dx[6][5] = 0.0;      
}



/**
    Update dpdx matrix of carp
*/
void dpdx_mpe_carp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double **dp_dx = d->dp_dx;

    dp_dx[0][0] = 1.0;      
    dp_dx[1][0] = -1.0;      
}


/**
    Endmember to xeos for bi_mp
*/
void p2x_mpe_bi(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]  = d->p[6];
    d->iguess[3]  = d->p[5];
    d->iguess[4]  = d->p[4];
    d->iguess[2]  = d->p[3];
    d->iguess[5]  = 3.0*(-d->iguess[3]*d->p[1] + d->iguess[3] - 3.0*d->iguess[1]*d->p[1] + d->iguess[1] + d->p[0] - d->p[1]*d->iguess[4] - d->p[1]*d->iguess[2] + d->p[1] + d->iguess[4] + d->iguess[2] - 1.0)/(d->iguess[3] + 3.0*d->iguess[1] + d->iguess[4] + d->iguess[2] - 3.0);
    d->iguess[0]  = (-d->p[2] + d->iguess[5])/(d->iguess[3] + 3.0*d->iguess[1] + d->iguess[4] + d->iguess[2]);
    
    if (fabs(d->iguess[3] + 3.0*d->iguess[1] + d->iguess[4] + d->iguess[2]) < 1e-8){ d->iguess[0] = d->p[1] + d->iguess[5]/3.0; }
    if (d->bounds_ref[0][1] - d->bounds_ref[0][0] <= 1e-14 && (!isfinite(d->iguess[0]) || fabs(d->iguess[0] - d->bounds_ref[0][0]) < 1e-7)){ d->iguess[0] = d->bounds_ref[0][0]; }
    if (d->bounds_ref[5][1] - d->bounds_ref[5][0] <= 1e-14 && (!isfinite(d->iguess[5]) || fabs(d->iguess[5] - d->bounds_ref[5][0]) < 1e-7)){ d->iguess[5] = d->bounds_ref[5][0]; }
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for cd_mp
*/
void p2x_mpe_cd(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;

    d->iguess[1]  = d->p[3];
    d->iguess[2]  = d->p[2];
    d->iguess[0] = d->p[1]/(1.0 - d->p[3]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for chl_mp
*/
void p2x_mpe_chl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]   =  d->p[6];
    d->iguess[3]   =  d->p[7];
    d->iguess[4] = (d->iguess[3] + 1.0 - d->iguess[2] -(d->p[1] - d->p[3]+d->p[5]-d->p[0] + d->p[2]+d->p[4]))/4.0;
    d->iguess[1]   =  d->p[2] + d->iguess[4];
    d->iguess[0]  = (-2.0*d->iguess[4] + d->iguess[3] + d->p[0] - 4.0*d->p[3] - 5.0*d->p[4] - d->p[5])/(d->iguess[2] + 5.0*d->iguess[3] + 2.0*d->iguess[1] - 6.0);
    d->iguess[6]  = (-2.0*pow(d->iguess[4],2.0) - 2.0*d->iguess[4]*d->iguess[2] + d->iguess[4]*d->iguess[3] + d->iguess[4]*d->p[0] - 4.0*d->iguess[4]*d->p[3] - 5.0*d->iguess[4]*d->p[4] - d->iguess[4]*d->p[5] - 2.0*d->iguess[4]*d->iguess[1] + 2.0*d->iguess[4] + d->iguess[2]*d->iguess[3] + d->iguess[2]*d->p[0] - 4.0*d->iguess[2]*d->p[3] - 4.0*d->iguess[2]*d->p[4] - d->iguess[2]*d->p[5] + 5.0*d->iguess[3]*d->p[4] + d->iguess[3]*d->iguess[1] - d->iguess[3] + d->p[0]*d->iguess[1] - d->p[0] - 4.0*d->p[3]*d->iguess[1] + 4.0*d->p[3] - 3.0*d->p[4]*d->iguess[1] - d->p[4] - d->p[5]*d->iguess[1] + d->p[5])/(d->iguess[4]*d->iguess[2] + 5.0*d->iguess[4]*d->iguess[3] + 2.0*d->iguess[4]*d->iguess[1] - 6.0*d->iguess[4] + pow(d->iguess[2],2.0) + 5.0*d->iguess[2]*d->iguess[3] + 3.0*d->iguess[2]*d->iguess[1] - 7.0*d->iguess[2] + 5.0*d->iguess[3]*d->iguess[1] - 5.0*d->iguess[3] + 2.0*pow(d->iguess[1],2.0) - 8.0*d->iguess[1] + 6.0);
    d->iguess[5]  = (10.0*pow(d->iguess[4],2.0) - 2.0*d->iguess[4]*d->iguess[2] - 25.0*d->iguess[4]*d->iguess[3] - 5.0*d->iguess[4]*d->p[0] + 20.0*d->iguess[4]*d->p[3] + 25.0*d->iguess[4]*d->p[4] + 5.0*d->iguess[4]*d->p[5] - 14.0*d->iguess[4]*d->iguess[1] + 22.0*d->iguess[4] - 4.0*pow(d->iguess[2],2.0) - 21.0*d->iguess[2]*d->iguess[3] - d->iguess[2]*d->p[0] - 4.0*d->iguess[2]*d->p[1] + 4.0*d->iguess[2]*d->p[3] - 4.0*d->iguess[2]*d->p[4] + d->iguess[2]*d->p[5] - 12.0*d->iguess[2]*d->iguess[1] + 28.0*d->iguess[2] - 20.0*d->iguess[3]*d->p[1] - 45.0*d->iguess[3]*d->p[4] - 17.0*d->iguess[3]*d->iguess[1] + 21.0*d->iguess[3] + 3.0*d->p[0]*d->iguess[1] + d->p[0] - 8.0*d->p[1]*d->iguess[1] + 24.0*d->p[1] - 12.0*d->p[3]*d->iguess[1] - 4.0*d->p[3] - 33.0*d->p[4]*d->iguess[1] + 49.0*d->p[4] - 3.0*d->p[5]*d->iguess[1] - d->p[5] - 8.0*pow(d->iguess[1],2.0) + 32.0*d->iguess[1] - 24.0)/(5.0*(-d->iguess[4]*d->iguess[2] - 5.0*d->iguess[4]*d->iguess[3] - 2.0*d->iguess[4]*d->iguess[1] + 6.0*d->iguess[4] + d->iguess[2]*d->iguess[3] + d->iguess[2]*d->iguess[1] - d->iguess[2] + 5.0*pow(d->iguess[3],2.0) + 7.0*d->iguess[3]*d->iguess[1] - 11.0*d->iguess[3] + 2.0*pow(d->iguess[1],2.0) - 8.0*d->iguess[1] + 6.0));
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ctd_mp
*/
void p2x_mpe_ctd(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = d->p[2];
    d->iguess[0] = d->p[1]/(1.0 - d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ep_mp
*/
void p2x_mpe_scp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]   =  d->p[2];
    d->iguess[0]   =  d->p[1] + d->iguess[1]/3.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

void p2x_mpe_ep(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]   =  d->p[1]/2.0;
    d->iguess[0]   =  d->p[2] + d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for g_mp
*/
void p2x_mpe_g(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]   =  d->p[4];
    d->iguess[1]   =  d->p[3];
    d->iguess[2]   =  d->p[2];
    d->iguess[0]  =  d->p[1]/(1.0 - d->iguess[2] - d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ilm
*/
void p2x_mpe_ilm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[1]   = d->p[0];
    d->iguess[0]  = d->p[1] + d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for ilmm_mp
*/
void p2x_mpe_ilmm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[4];
    d->iguess[1]  = d->p[3];
    d->iguess[3]  = d->p[0];
    d->iguess[0]  = 1.0 - d->p[2];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
 
/**
    Endmember to xeos for liq_mp
*/
void p2x_mpe_liq(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]   = d->p[0];
    d->iguess[3]  = d->p[3];
    d->iguess[6] = d->p[7];
    d->iguess[1] = d->p[1] + d->p[2];
    d->iguess[2]  = d->p[1]/d->iguess[1];
    d->iguess[4]  = 1.0 - d->iguess[0] - d->iguess[1] - d->iguess[3] - d->iguess[6] - d->p[4];
    d->iguess[5]   = d->p[6]/d->iguess[4];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
 
/**
    Endmember to xeos for ma_mp
*/
void p2x_mpe_ma(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[5];
    d->iguess[4]  = d->p[4];
    d->iguess[3]  = d->p[3];
    d->iguess[1]  = d->p[0] + d->iguess[4] + d->iguess[3] + d->iguess[2];
    d->iguess[0] = d->p[2]/(1.0-d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
 
/**
    Endmember to xeos for mt_mp
*/
void p2x_mpe_mt(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = 1.0 - d->p[2];
    d->iguess[1]   = (3.0*d->iguess[0] - d->p[1])/3.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
  
/**
    Endmember to xeos for mu_mp
*/
void p2x_mpe_mu(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[5];
    d->iguess[4]  = d->p[4];
    d->iguess[3]  = d->p[3];
    d->iguess[1]  = d->p[0] + d->iguess[4] + d->iguess[3] + d->iguess[2];
    d->iguess[0] = d->p[2]/(1.0-d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for opx_mp
*/
void p2x_mpe_opx(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[4]  = d->p[6];
    d->iguess[1]  = d->p[5];
    d->iguess[3]  = d->p[4];
    d->iguess[2]  = d->p[3];
    d->iguess[0] = (-2.0*d->p[1] - d->p[2])/(d->iguess[4] + d->iguess[3] + 2.0*d->iguess[1] + d->iguess[2] - 2.0);
    d->iguess[5]  = 2.0*(pow(d->iguess[4], 2) + 2.0*d->iguess[4]*d->iguess[3] + 3.0*d->iguess[4]*d->iguess[1] + d->iguess[4]*d->p[0] + 2.0*d->iguess[4]*d->p[1] + d->iguess[4]*d->p[2] + 2.0*d->iguess[4]*d->iguess[2] - 3.0*d->iguess[4] + pow(d->iguess[3], 2) + 3.0*d->iguess[3]*d->iguess[1] + d->iguess[3]*d->p[0] + 2.0*d->iguess[3]*d->iguess[2] - 3.0*d->iguess[3] + 2.0*pow(d->iguess[1], 2) + 2.0*d->iguess[1]*d->p[0] + 2.0*d->iguess[1]*d->p[1] + d->iguess[1]*d->p[2] + 3.0*d->iguess[1]*d->iguess[2] - 4.0*d->iguess[1] + d->p[0]*d->iguess[2] - 2.0*d->p[0] - 2.0*d->p[1] - d->p[2] + pow(d->iguess[2], 2) - 3.0*d->iguess[2] + 2.0)/(pow(d->iguess[4], 2) + d->iguess[4]*d->iguess[3] + 3.0*d->iguess[4]*d->iguess[1] + d->iguess[4]*d->iguess[2] - 3.0*d->iguess[4] + d->iguess[3]*d->iguess[1] - d->iguess[3] + 2.0*pow(d->iguess[1], 2) + d->iguess[1]*d->iguess[2] - 4.0*d->iguess[1] - d->iguess[2] + 2.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}
    
/**
    Endmember to xeos for fsp_mp
*/
void p2x_mpe_fsp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;

    d->iguess[1]   = d->p[2];
    d->iguess[0]  = d->p[1];

    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for plc_mpe
*/
void p2x_mpe_plc(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;

    d->iguess[1]   = d->p[2];
    d->iguess[0]  = d->p[1];

    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for sa_mp
*/
void p2x_mpe_sa(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[4];
    d->iguess[1]  = d->p[1];
    d->iguess[0] = (4.0*d->iguess[2] + 4.0*d->p[0] + d->p[3] + 4.0*d->iguess[1] - 4.0)/(d->iguess[2] + d->iguess[1] - 4.0);
    d->iguess[3]  = 4.0/3.0*(-4.0*pow(d->iguess[2], 2) - 4.0*d->iguess[2]*d->p[0] - d->iguess[2]*d->p[2] - d->iguess[2]*d->p[3] - 8.0*d->iguess[2]*d->iguess[1] + 8.0*d->iguess[2] - 4.0*d->p[0]*d->iguess[1] + 4.0*d->p[0] - d->p[2]*d->iguess[1] + 4.0*d->p[2] - d->p[3]*d->iguess[1] + d->p[3] - 4.0*pow(d->iguess[1], 2) + 8.0*d->iguess[1] - 4.0)/(d->iguess[2] + d->iguess[1] - 4.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}


/**
    Endmember to xeos for sp_mp
*/
void p2x_mpe_sp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = 1.0 - d->p[2] - d->iguess[2];
    d->iguess[0] = (-d->p[1] + d->iguess[2] + 1.0)/(d->iguess[2] + 1.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for st_mp
*/
void p2x_mpe_st(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]  = d->p[4]/(4.0/3.0);
    d->iguess[2]  = d->p[3];
    d->iguess[1]  = d->p[2];
    d->iguess[0] = d->p[1]/(1.0 - d->iguess[1]);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for po
*/
void p2x_mpe_po(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = (1.0-d->p[1])/8.0;
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for aug
*/
void p2x_mpe_aug(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[6]  = d->p[5];
    d->iguess[1]    = d->p[6] + d->iguess[6];
    d->iguess[2]    = d->p[4];
    d->iguess[4]    = d->iguess[2] + d->p[3];
    d->iguess[3]    = d->p[0] + d->iguess[1];
    d->iguess[0]   = (2.0*d->iguess[4] + 2.0*d->p[1] + d->p[7] + 2.0*d->iguess[3] - 2.0)/(2.0*d->iguess[4] + d->iguess[1] + d->iguess[3] - 2.0);
    d->iguess[5]   = (4.0*d->iguess[4]*d->p[1] + 4.0*d->iguess[4]*d->p[2] + 2.0*d->iguess[4]*d->p[7] + 4.0*d->iguess[4]*d->iguess[1] + 4.0*d->iguess[4]*d->iguess[3] - 8.0*d->iguess[4] + 4.0*d->iguess[4]*d->iguess[4] + 4.0*d->p[1]*d->iguess[1] - 4.0*d->p[1] + 2.0*d->p[2]*d->iguess[1] + 2.0*d->p[2]*d->iguess[3] - 4.0*d->p[2] + 2.0*d->p[7]*d->iguess[1] - 2.0*d->p[7] + 4.0*d->iguess[1]*d->iguess[3] - 4.0*d->iguess[1] - 4.0*d->iguess[3] + 4.0)/(d->iguess[4]*d->iguess[1] + 3.0*d->iguess[4]*d->iguess[3] - 4.0*d->iguess[4] + 2.0*d->iguess[4]*d->iguess[4] + d->iguess[1]*d->iguess[3] -d->iguess[1] - 3.0*d->iguess[3] + d->iguess[3]*d->iguess[3] + 2.0);
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for dio
*/
void p2x_mpe_dio(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[4]  = 0.5*d->p[6];
    d->iguess[3]  = 0.5*d->p[4];
    d->iguess[1]    = d->iguess[3] + d->p[0] + d->p[3] + 2.0*d->iguess[4];
    d->iguess[5]   = (d->iguess[3]*d->p[2] + 0.5*d->iguess[3]*d->p[5] + 0.5*d->iguess[1]*d->p[5] - 0.5*d->p[5])/(d->iguess[3]*d->iguess[1] -d->iguess[3] - 2.0*d->iguess[1] + d->iguess[1]*d->iguess[1] + 1.0);
    d->iguess[0]   = (-d->iguess[3]*d->iguess[5] -d->iguess[1]*d->iguess[5] + 0.5*d->p[5] + d->iguess[5])/d->iguess[3];
    d->iguess[2]    = (-d->iguess[3] + d->iguess[1] -d->p[0] -d->iguess[4])/d->iguess[1];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for amp
*/
// void p2x_mpe_amp(void *SS_ref_db, double eps){
//     SS_ref *d  = (SS_ref *) SS_ref_db;
    
//     d->iguess[7]   = d->p[10];
//     d->iguess[6]   = d->p[8];
//     d->iguess[2]   = d->iguess[6] + d->p[3];
//     d->iguess[3]   = d->p[2] + d->p[9];
//     d->iguess[4]   = d->p[9]/(d->p[2] + d->p[9]);
//     d->iguess[5]   = d->iguess[3] + d->p[0] + d->p[1] + d->iguess[7];
//     d->iguess[1]   = -0.5*d->iguess[3] + d->iguess[5] -d->iguess[6] -d->p[0] -d->iguess[7] + d->iguess[2];
//     d->iguess[0]  = (5.0*d->iguess[5] + 5.0*d->p[4] - 2.0*d->p[5] + d->p[6] + 5.0*d->iguess[2] - 5.0)/(2.0*d->iguess[5] + 2.0*d->iguess[6] + 2.0*d->iguess[7] + 2.0*d->iguess[1] + 2.0*d->iguess[2] - 7.0);
//     d->iguess[8]  = -0.4*d->iguess[5]*d->iguess[0] + 2.0*d->iguess[5] - 0.4*d->iguess[6]*d->iguess[0] + 2.0*d->p[4] - 0.4*d->p[5] + 1.2*d->p[6] - 0.4*d->iguess[7]*d->iguess[0] - 0.4*d->iguess[0]*d->iguess[1] - 0.4*d->iguess[0]*d->iguess[2] + 2.4*d->iguess[0] + 2.0*d->iguess[2] - 2.0;
//     d->iguess[9]  = (-2.0*d->iguess[5]*d->iguess[0] + 5.0*d->iguess[5] + 5.0*d->p[4] + 3.0*d->p[6] - 2.0*d->iguess[0]*d->iguess[2] + 5.0*d->iguess[0] + 5.0*d->iguess[2] - 5.0)/(2.0*d->iguess[6] + 2.0*d->iguess[7] + 2.0*d->iguess[1] - 2.0);
    
//     for (int i = 0; i < d->n_xeos; i++){
//         if (d->iguess[i] < d->bounds[i][0]){
//             d->iguess[i] = d->bounds[i][0];
//         }
//         if (d->iguess[i] > d->bounds[i][1]){
//             d->iguess[i] = d->bounds[i][1];
//         }
//     }
// }

/**
    Endmember to xeos for amp
*/
void p2x_mpe_amp(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;
	double *p  = d->p;

	double xNaA   = p[2];
	double xKA    = p[9];
	double xMgM13 = p[0] + p[1] + p[2] + p[3] + p[4] + p[6] + p[8] + p[9] + p[10];
	double xFeM13 = p[5] + p[7];
	double xMgM2  = p[0] + 0.5*p[2] + p[4] + p[7] + 0.5*p[9];
	double xFeM2  = p[5] + p[6];
	double xMgM4  = p[4];
	double xFeM4  = p[5] + p[6] + p[7];
	double num_x  = 3.0*xFeM13 + 2.0*xFeM2 + 2.0*xFeM4;
	double den_x  = num_x + 3.0*xMgM13 + 2.0*xMgM2 + 2.0*xMgM4;
	double x      = (den_x != 0.0) ? num_x/den_x : d->bounds[0][0];
	double den_a  = xKA + xNaA;
	double den_13 = xFeM13 + xMgM13;
	double den_2  = xFeM2 + xMgM2;

	d->iguess[0]  = x;
	d->iguess[1]  = p[1] + 0.5*p[2] + p[3] + 0.5*p[9];
	d->iguess[2]  = p[3] + p[8];
	d->iguess[3]  = den_a;
	d->iguess[4]  = (den_a != 0.0) ? xKA/den_a : d->bounds[4][0];
	d->iguess[5]  = p[0] + p[1] + p[2] + p[9] + p[10];
	d->iguess[6]  = p[8];
	d->iguess[7]  = p[10];
	d->iguess[8]  = (den_13 != 0.0) ? x - xFeM13/den_13 : 0.0;
	d->iguess[9]  = (den_2  != 0.0) ? x - xFeM2/den_2   : 0.0;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

/**
    Endmember to xeos for fl
*/
void p2x_mpe_fl(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[1];

    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for occm
*/
void p2x_mpe_occm(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[3]  = d->p[4];
    d->iguess[2]  = d->p[1] + d->p[4];
    d->iguess[1]  = d->p[3] + 0.25*d->p[4];
    d->iguess[0]  = -d->p[0] + 1.0 - d->iguess[1] -0.5*d->iguess[2];

    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember to xeos for carp
*/
void p2x_mpe_carp(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    
    d->iguess[0]  = d->p[0];
    
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){
            d->iguess[i] = d->bounds[i][0];
        }
        if (d->iguess[i] > d->bounds[i][1]){
            d->iguess[i] = d->bounds[i][1];
        }
    }
}

/**
    Endmember fraction of liq_mp
*/
void px_mpe_liq(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0];
        p[1]           = x[1]*x[2];
        p[2]           = x[1]*(1.0 - x[2]);
        p[3]           = x[3];
        p[4]           = -x[3] - x[1] - x[6] - x[4] - x[0] + 1.0;
        p[5]           = x[4]*(1.0 - x[5]);
        p[6]           = x[4]*x[5];
        p[7]           = x[6];
}
    
/**
    Endmember fraction of fsp_mp
*/
void px_mpe_fsp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] - x[1] + 1.0;
        p[1]           = x[0];
        p[2]           = x[1];
}
/**
    Endmember fraction of plc_mpe
*/
void px_mpe_plc(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] - x[1] + 1.0;
        p[1]           = x[0];
        p[2]           = x[1];
}
/**
    Endmember fraction of bi_mp
*/
void px_mpe_bi(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[3]*x[0] - x[3] + 3.0*x[1]*x[0] - x[1] - 2.0/3.0*x[5] + x[4]*x[0] - x[4] + x[0]*x[2] - x[0] - x[2] + 1.0;
        p[1]           = -1.0/3.0*x[5] + x[0];
        p[2]           = -x[3]*x[0] - 3.0*x[1]*x[0] + x[5] - x[4]*x[0] - x[0]*x[2];
        p[3]           = x[2];
        p[4]           = x[4];
        p[5]           = x[3];
        p[6]           = x[1];
}
    
/**
    Endmember fraction of g_mp
*/
void px_mpe_g(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[3] + x[2]*x[0] - x[2] + x[0]*x[1] - x[0] - x[1] + 1.0;
        p[1]           = -x[2]*x[0] - x[0]*x[1] + x[0];
        p[2]           = x[2];
        p[3]           = x[1];
        p[4]           = x[3];
}

/**
    Endmember fraction of ep_mp
*/
void px_mpe_scp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 - x[0] - 2.0/3.0*x[1];
        p[1]           = x[0] - x[1]/3.0;
        p[2]           = x[1];
}

void px_mpe_ep(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] - x[1] + 1.0;
        p[1]           = 2.0*x[1];
        p[2]           = x[0] - x[1];
}
    
/**
    Endmember fraction of ma_mp
*/
void px_mpe_ma(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[4] - x[2] - x[3] + x[1];
        p[1]           = x[0]*x[1] - x[0] - x[1] + 1.0;
        p[2]           = -x[0]*x[1] + x[0];
        p[3]           = x[3];
        p[4]           = x[4];
        p[5]           = x[2];
}
    
/**
    Endmember fraction of mu_mp
*/
void px_mpe_mu(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[4] - x[2] - x[3] + x[1];
        p[1]           = x[0]*x[1] - x[0] - x[1] + 1.0;
        p[2]           = -x[0]*x[1] + x[0];
        p[3]           = x[3];
        p[4]           = x[4];
        p[5]           = x[2];
}
    
/**
    Endmember fraction of opx_mp
*/
void px_mpe_opx(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 0.5*x[4]*x[5] + x[4]*x[0] - x[4] - x[3] + 0.5*x[1]*x[5] + x[1]*x[0] - x[1] - 0.5*x[5] - x[0] - x[2] + 1.0;
        p[1]           = 0.5*x[4]*x[5] - x[3]*x[0] + 0.5*x[1]*x[5] - x[1]*x[0] - 0.5*x[5] - x[0]*x[2] + x[0];
        p[2]           = -x[4]*x[5] - x[4]*x[0] + x[3]*x[0] - x[1]*x[5] + x[5] + x[0]*x[2];
        p[3]           = x[2];
        p[4]           = x[3];
        p[5]           = x[1];
        p[6]           = x[4];
}
    
/**
    Endmember fraction of sa_mp
*/
void px_mpe_sa(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[2] - 0.25*x[3] - x[0] - x[1] + 1.0;
        p[1]           = x[1];
        p[2]           = -x[2]*x[0] - 0.75*x[3] - x[0]*x[1] + x[0];
        p[3]           = x[2]*x[0] + x[3] + x[0]*x[1];
        p[4]           = x[2];
}
    
/**
    Endmember fraction of cd
*/
void px_mpe_cd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0]*x[1] -x[0] -x[1] -x[2] + 1.0;
        p[1]           = -x[0]*x[1] + x[0];
        p[2]           = x[2];
        p[3]           = x[1];
}

    
/**
    Endmember fraction of st_mp
*/
void px_mpe_st(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[2] + x[1]*x[0] - x[1] - 4.0/3.0*x[3] - x[0] + 1.0;
        p[1]           = -x[1]*x[0] + x[0];
        p[2]           = x[1];
        p[3]           = x[2];
        p[4]           = 4.0/3.0*x[3];
}

/**
    Endmember fraction of chl_mp
*/
void px_mpe_chl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.25*x[2]*x[6] - x[2]*x[0] + 0.25*x[3]*x[5] + x[3]*x[0] - x[3] - 0.25*x[5]*x[4] + 0.25*x[5]*x[1] - 0.25*x[5] + 1.25*x[6]*x[4] + 1.25*x[6]*x[1] - 1.25*x[6] - x[4]*x[0] + 2.0*x[4] - x[0]*x[1];
        p[1]           = -2.25*x[2]*x[6] + 2.0*x[2]*x[0] - x[2] - 1.25*x[3]*x[5] + 1.25*x[5]*x[4] - 1.25*x[5]*x[1] + 1.25*x[5] - 2.25*x[6]*x[4] - 2.25*x[6]*x[1] + 2.25*x[6] + x[4]*x[0] - x[4] + 3.0*x[0]*x[1] - 2.0*x[0] - x[1] + 1.0;
        p[2]           = -x[4] + x[1];
        p[3]           = -1.25*x[2]*x[6] + x[2]*x[0] - 0.25*x[3]*x[5] - x[3]*x[0] + 0.25*x[5]*x[4] - 0.25*x[5]*x[1] + 0.25*x[5] - 1.25*x[6]*x[4] - 1.25*x[6]*x[1] + 1.25*x[6] + x[4]*x[0] + x[0]*x[1];
        p[4]           = x[2]*x[6] - x[2]*x[0] + x[6]*x[4] + x[6]*x[1] - x[6] - x[4]*x[0] - x[0]*x[1] + x[0];
        p[5]           = 1.25*x[2]*x[6] - x[2]*x[0] + 1.25*x[3]*x[5] - 1.25*x[5]*x[4] + 1.25*x[5]*x[1] - 1.25*x[5] + 1.25*x[6]*x[4] + 1.25*x[6]*x[1] - 1.25*x[6] - 2.0*x[0]*x[1] + x[0];
        p[6]           = x[2];
        p[7]           = x[3];
}
     
/**
    Endmember fraction of ctd_mp
*/
void px_mpe_ctd(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[2] + x[1]*x[0] - x[1] - x[0] + 1.0;
        p[1]           = -x[1]*x[0] + x[0];
        p[2]           = x[1];
        p[3]           = x[2];
}

/**
    Endmember fraction of sp_mp
*/
void px_mpe_sp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1] + (x[0] - 1.0)*(x[2] + 1.0);
        p[1]           = (1.0 - x[0])*(x[2] + 1.0);
        p[2]           = -x[1] - x[2] + 1.0;
        p[3]           = x[2];
}

/**
    Endmember fraction of ilm
*/
void px_mpe_ilm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[1];
        p[1]           = x[0] -x[1];
        p[2]           = 1.0 -x[0];
}
 
/**
    Endmember fraction of ilmm_mp
*/
void px_mpe_ilmm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[3];
        p[1]           = -x[1] + x[0] - x[2] - x[3];
        p[2]           = 1.0 - x[0];
        p[3]           = x[1];
        p[4]           = x[2];
}
    
/**
    Endmember fraction of mt_mp
*/
void px_mpe_mt(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 3.0*x[1] - 2.0*x[0];
        p[1]           = -3.0*x[1] + 3.0*x[0];
        p[2]           = 1.0 - x[0];
}

    
/**
    Endmember fraction of fl
*/
void px_mpe_fl(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 1.0 - x[0];
        p[1]           = x[0];
}

    
/**
    Endmember fraction of occm
*/
void px_mpe_occm(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[0] - x[1] - 0.5*x[2] + 1.0;
        p[1]           = x[2] - x[3];
        p[2]           = x[0] - 0.5*x[2] + 0.25*x[3];
        p[3]           = x[1] - 0.25*x[3];
        p[4]           = x[3];
}

    
/**
    Endmember fraction of po
*/
void px_mpe_po(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = 8.0*x[0];
        p[1]           = 1.0 - 8.0*x[0];
}

    
/**
    Endmember fraction of amp
*/
void px_mpe_amp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] + x[2] - 0.5*x[3] + x[5] - x[6] - x[7];
        p[1]           = x[1] - x[2] - 0.5*x[3] + x[6];
        p[2]           = -x[3]*x[4] + x[3];
        p[3]           = x[2] - x[6];
        p[4]           = x[0]*x[2] + x[0]*x[5] - x[0] + x[1]*x[9] - x[2] - x[5] + x[6]*x[9] + x[7]*x[9] - 1.5*x[8] - x[9] + 1.0;
        p[5]           = -x[0]*x[1] + x[0]*x[2] + x[0]*x[5] - x[0]*x[6] - x[0]*x[7] + x[0] + 2.0*x[1]*x[9] + 2.0*x[6]*x[9] + 2.0*x[7]*x[9] - 2.5*x[8] - 2.0*x[9];
        p[6]           = -x[0]*x[2] - x[0]*x[5] - x[1]*x[9] - x[6]*x[9] - x[7]*x[9] + 2.5*x[8] + x[9];
        p[7]           = x[0]*x[1] - x[0]*x[2] - x[0]*x[5] + x[0]*x[6] + x[0]*x[7] - 2.0*x[1]*x[9] - 2.0*x[6]*x[9] - 2.0*x[7]*x[9] + 1.5*x[8] + 2.0*x[9];
        p[8]           = x[6];
        p[9]           = x[3]*x[4];
        p[10]           = x[7];
}

    
/**
    Endmember fraction of aug
*/
void px_mpe_aug(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1] + x[3];
        p[1]           = x[0]*x[3] + x[0]*x[4] - x[0] + 0.5*x[3]*x[5] - x[3] + 0.5*x[4]*x[5] - x[4] - 0.5*x[5] + 1.0;
        p[2]           = -x[0]*x[1] - x[0]*x[4] + x[0] + 0.5*x[3]*x[5] + 0.5*x[4]*x[5] - 0.5*x[5];
        p[3]           = -x[2] + x[4];
        p[4]           = x[2];
        p[5]           = x[6];
        p[6]           = x[1] - x[6];
        p[7]           = x[0]*x[1] - x[0]*x[3] - x[3]*x[5] - x[4]*x[5] + x[5];
}

    
/**
    Endmember fraction of dio
*/
void px_mpe_dio(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = -x[1]*x[2] + x[1] - x[3] - x[4];
        p[1]           = x[0]*x[1] - x[0]*x[3] - x[0] - x[1]*x[5] - x[1] - x[3]*x[5] - x[3] + x[5] + 1.0;
        p[2]           = -x[0]*x[1] - x[0]*x[3] + x[0] - x[1]*x[5] - x[3]*x[5] + x[5];
        p[3]           = x[1]*x[2] - x[4];
        p[4]           = 2.0*x[3];
        p[5]           = 2.0*x[0]*x[3] + 2.0*x[1]*x[5] + 2.0*x[3]*x[5] - 2.0*x[5];
        p[6]           = 2.0*x[4];
}
    
/**
    Endmember fraction of carp
*/
void px_mpe_carp(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    double *p = d->p;
        p[0]           = x[0];
        p[1]           = 1.0 -x[0];
}

/**
    Objective function of liq_mp
*/
double obj_mpe_liq(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_liq(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[6];
    sf[1]          = x[0];
    sf[2]          = x[1]*x[2];
    sf[3]          = x[1]*(1.0 - x[2]);
    sf[4]          = x[3];
    sf[5]          = -x[3] - x[1] - x[6] - x[4] - x[0] + 1.0;
    sf[6]          = x[4];
    sf[7]          = x[5];
    sf[8]          = 1.0 - x[5];
    sf[9]          = x[6];
    
    
    mu[0]          = R*T*rlog((sf[0]*sf[1])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[0]*sf[2] + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[0]*sf[3] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((sf[0]*sf[4] + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[0]*sf[5])) + gb[4] + mu_Gex[4];
    double complex cp_8_5p0 = cpow(sf[8], 5.0);
    double complex cp_7_5p0 = cpow(sf[7], 5.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    mu[5]          = R*T*rlog((sf[0]*sf[6]*cp_8_5p0)) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((sf[0]*sf[6]*cp_7_5p0)) + gb[6] + mu_Gex[6];
    mu[7]          = R*T*rlog((cp_9_2p0 + d_em[7])) + gb[7] + mu_Gex[7];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_liq(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of fsp_mp
*/
double obj_mpe_fsp(unsigned n, const double *x, double *grad, void *SS_ref_db){

	SS_ref *d  = (SS_ref *) SS_ref_db;

	int n_em   = d->n_em;
	double P   = d->P;
	double T   = d->T;
	double R   = d->R;

	double *gb     = d->gb_lvl;
	double *mat_phi= d->mat_phi;
	double *mu_Gex = d->mu_Gex;
	double *sf     = d->sf;
	double *mu     = d->mu;
	double *d_em   = d->d_em;

	px_mpe_fsp(SS_ref_db,x);

	d->sum_v = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->sum_v += d->p[i]*d->v[i];
	}
	for (int i = 0; i < d->n_em; i++){
		d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
	}

    mu_Gex_asym_n2(d, mu_Gex);
	
    sf[0]           = -x[0] - x[1] + 1.0;
    sf[1]           = x[0];
    sf[2]           = x[1];
    sf[3]           = 0.25*x[0] + 0.25;
    sf[4]           = 0.75 - 0.25*x[0];

	mu[0]          = R*T*rlog((1.7548*sf[0]*cpow(sf[3], 0.25)*cpow(sf[4], 0.75) + d_em[0])) 	+ gb[0] + mu_Gex[0];
	mu[1]          = R*T*rlog((2.0*sf[1]*csqrt(sf[3])*csqrt(sf[4]) + d_em[1])) 		+ gb[1] + mu_Gex[1];
	mu[2]          = R*T*rlog((1.7548*sf[2]*cpow(sf[3], 0.25)*cpow(sf[4], 0.75) + d_em[2])) 	+ gb[2] + mu_Gex[2];

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

	for (int k = 0; k < n_em; k++){
		d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
	}

	if (grad){
	double *dfx    = d->dfx;
	double **dp_dx = d->dp_dx;
		dpdx_mpe_fsp(SS_ref_db,x);
		for (int i = 0; i < (d->n_xeos); i++){
		   dfx[i] = 0.0;
		   for (int j = 0; j < n_em; j++){
			   dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
			   dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
		   }
		   grad[i] = creal(dfx[i]);
		}
	}

	return d->df;
}

/**
    Objective function of plc_mpe (ternary plagioclase, Baldwin et al. 2005).
    Single A-site ideal-mixing term (a_ideal(em) = site_fraction(em)^1, from the
    source a-x file's "abh/an/san ... x(..) 1" lines) - simpler than fsp_H22's
    two-site (A + T-site Al-Si) formula, same asymmetric-formalism (van Laar) Gex.
*/
double obj_mpe_plc(unsigned n, const double *x, double *grad, void *SS_ref_db){

	SS_ref *d  = (SS_ref *) SS_ref_db;

	int n_em   = d->n_em;
	double P   = d->P;
	double T   = d->T;
	double R   = d->R;

	double *gb     = d->gb_lvl;
	double *mat_phi= d->mat_phi;
	double *mu_Gex = d->mu_Gex;
	double *sf     = d->sf;
	double *mu     = d->mu;
	double *d_em   = d->d_em;

	px_mpe_plc(SS_ref_db,x);

	d->sum_v = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->sum_v += d->p[i]*d->v[i];
	}
	for (int i = 0; i < d->n_em; i++){
		d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
	}

    mu_Gex_asym_n2(d, mu_Gex);

    sf[0]           = -x[0] - x[1] + 1.0;
    sf[1]           = x[0];
    sf[2]           = x[1];

	mu[0]          = R*T*rlog((sf[0] + d_em[0])) + gb[0] + mu_Gex[0];
	mu[1]          = R*T*rlog((sf[1] + d_em[1])) + gb[1] + mu_Gex[1];
	mu[2]          = R*T*rlog((sf[2] + d_em[2])) + gb[2] + mu_Gex[2];

	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

	for (int k = 0; k < n_em; k++){
		d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
	}

	if (grad){
	double *dfx    = d->dfx;
	double **dp_dx = d->dp_dx;
		dpdx_mpe_plc(SS_ref_db,x);
		for (int i = 0; i < (d->n_xeos); i++){
		   dfx[i] = 0.0;
		   for (int j = 0; j < n_em; j++){
			   dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
			   dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
		   }
		   grad[i] = creal(dfx[i]);
		}
	}

	return d->df;
}

/**
    Objective function of bi_mp
*/
double obj_mpe_bi(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_bi(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[3]*x[0] - x[3] + 3.0*x[1]*x[0] - x[1] - 2./3.*x[5] + x[4]*x[0] - x[4] + x[0]*x[2] - x[0] - x[2] + 1.0;
    sf[1]          = x[1];
    sf[2]          = -x[3]*x[0] - 3.0*x[1]*x[0] + 2./3.*x[5] - x[4]*x[0] - x[0]*x[2] + x[0];
    sf[3]          = x[3];
    sf[4]          = x[4];
    sf[5]          = x[2];
    sf[6]          = -x[1] + 1./3.*x[5] - x[0] + 1.0;
    sf[7]          = x[1];
    sf[8]          = -1./3.*x[5] + x[0];
    sf[9]          = -0.5*x[3] - 0.5*x[2] + 0.5;
    sf[10]          = 0.5*x[3] + 0.5*x[2] + 0.5;
    sf[11]          = 1.0 - x[4];
    sf[12]          = x[4];
    
    
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_12_2p0 = cpow(sf[12], 2.0);
    double complex cp_7_2p0 = cpow(sf[7], 2.0);
    mu[0]          = R*T*rlog((4.0*sf[10]*cp_6_2p0*sf[0]*cp_11_2p0*sf[9])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((4.0*sf[10]*cp_8_2p0*sf[2]*cp_11_2p0*sf[9] + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((4.0*sf[10]*sf[2]*cp_6_2p0*cp_11_2p0*sf[9] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((sf[5]*cp_10_2p0*cp_6_2p0*cp_11_2p0)) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((4.0*sf[10]*cp_6_2p0*cp_12_2p0*sf[9]*sf[4] + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((cp_10_2p0*sf[3]*cp_6_2p0*cp_11_2p0 + d_em[5])) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((4.0*sf[10]*cp_7_2p0*sf[1]*cp_11_2p0*sf[9] + d_em[6])) + gb[6] + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_bi(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    

/**
    Objective function of g_mp
*/
double obj_mpe_g(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_g(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = x[2]*x[0] - x[2] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[2]*x[0] - x[0]*x[1] + x[0];
    sf[2]          = x[2];
    sf[3]          = x[1];
    sf[4]          = 1.0 - x[3];
    sf[5]          = x[3];
    
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_0_3p0 = cpow(sf[0], 3.0);
    double complex cp_1_3p0 = cpow(sf[1], 3.0);
    double complex cp_2_3p0 = cpow(sf[2], 3.0);
    double complex cp_3_3p0 = cpow(sf[3], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    mu[0]          = R*T*rlog((cp_4_2p0*cp_0_3p0)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((cp_4_2p0*cp_1_3p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((cp_4_2p0*cp_2_3p0 + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_4_2p0*cp_3_3p0 + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((cp_5_2p0*cp_0_3p0 + d_em[4])) + gb[4] + mu_Gex[4];


	d->sum_apep = 0.0;
	for (int i = 0; i < n_em; i++){
	   d->sum_apep += d->ape[i]*d->p[i];
	}
	d->factor = d->fbc/d->sum_apep;

	d->df_raw = 0.0;
	for (int i = 0; i < d->n_em; i++){
		d->df_raw += mu[i]*d->p[i];
	}
	d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_g(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ep_mp
*/
double obj_mpe_scp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_scp(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);

    sf[0]          = 0.75*x[0];
    sf[1]          = 1.0 - 0.75*x[0];
    sf[2]          = 1.0 - x[0] - 2.0/3.0*x[1];
    sf[3]          = x[0] + 2.0/3.0*x[1];
    sf[4]          = 1.0 - x[0] + x[1]/3.0;
    sf[5]          = x[0] - x[1]/3.0;

    mu[0]          = R*T*rlog(pow(sf[1], 4.0)*sf[2]*sf[4]*sf[4]) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog(256.0/27.0*pow(sf[0], 3.0)*sf[1]*sf[3]*sf[5]*sf[5] + d_em[1]) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog(256.0/27.0*sf[0]*pow(sf[1], 3.0)*sf[3]*sf[4]*sf[4] + d_em[2]) + gb[2] + mu_Gex[2];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_scp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

double obj_mpe_ep(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_ep(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[0] - x[1];
    sf[1]          = -x[0] + x[1] + 1.0;
    sf[2]          = x[0] + x[1];
    sf[3]          = -x[0] - x[1] + 1.0;
    
    
    mu[0]          = R*T*rlog((sf[1]*sf[3])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[1]*sf[2] + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[0]*sf[2] + d_em[2])) + gb[2] + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_ep(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ma_mp
*/
double obj_mpe_ma(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_ma(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[4] - x[3] + 1.0;
    sf[1]          = x[3];
    sf[2]          = x[4];
    sf[3]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[4]          = -x[0]*x[1] + x[0];
    sf[5]          = x[1];
    sf[6]          = 1.0 - x[2];
    sf[7]          = x[2];
    sf[8]          = -0.5*x[4] - 0.5*x[1] + 1.0;
    sf[9]          = 0.5*x[4] + 0.5*x[1];
    
    
    mu[0]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[0]*sf[8])) + gb[0] + mu_Gex[0];
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    mu[1]          = R*T*rlog((sf[6]*sf[0]*sf[3]*cp_8_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[6]*sf[4]*sf[0]*cp_8_2p0)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[1]*sf[8] + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[5]*sf[6]*cp_9_2p0*sf[2] + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((4.0*sf[5]*sf[9]*sf[7]*sf[0]*sf[8] + d_em[5])) + gb[5] + mu_Gex[5];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_ma(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of mu_mp
*/
double obj_mpe_mu(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_mu(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[4] - x[3] + 1.0;
    sf[1]          = x[3];
    sf[2]          = x[4];
    sf[3]          = x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[4]          = -x[0]*x[1] + x[0];
    sf[5]          = x[1];
    sf[6]          = 1.0 - x[2];
    sf[7]          = x[2];
    sf[8]          = -0.5*x[4] - 0.5*x[1] + 1.0;
    sf[9]          = 0.5*x[4] + 0.5*x[1];
    
    
    mu[0]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[0]*sf[8])) + gb[0] + mu_Gex[0];
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    mu[1]          = R*T*rlog((sf[6]*sf[0]*sf[3]*cp_8_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[6]*sf[4]*sf[0]*cp_8_2p0)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((4.0*sf[5]*sf[6]*sf[9]*sf[1]*sf[8] + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[5]*sf[6]*cp_9_2p0*sf[2] + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((4.0*sf[5]*sf[9]*sf[7]*sf[0]*sf[8] + d_em[5])) + gb[5] + mu_Gex[5];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_mu(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of opx_mp
*/
double obj_mpe_opx(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_opx(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -0.5*x[4]*x[5] + x[3]*x[0] - x[3] - 0.5*x[1]*x[5] + x[1]*x[0] - x[1] + 0.5*x[5] + x[0]*x[2] - x[0] - x[2] + 1.0;
    sf[1]          = 0.5*x[4]*x[5] - x[3]*x[0] + 0.5*x[1]*x[5] - x[1]*x[0] - 0.5*x[5] - x[0]*x[2] + x[0];
    sf[2]          = x[1];
    sf[3]          = x[3];
    sf[4]          = x[2];
    sf[5]          = 0.5*x[4]*x[5] + x[4]*x[0] - x[4] + 0.5*x[1]*x[5] + x[1]*x[0] - x[1] - 0.5*x[5] - x[0] + 1.0;
    sf[6]          = -0.5*x[4]*x[5] - x[4]*x[0] - 0.5*x[1]*x[5] - x[1]*x[0] + 0.5*x[5] + x[0];
    sf[7]          = x[1];
    sf[8]          = x[4];
    sf[9]          = 0.5*x[3] + 0.5*x[2];
    sf[10]         = -0.5*x[3] - 0.5*x[2] + 1.0;
    
    
    double complex cp_9_0p25 = cpow(sf[9], 0.25);
    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cs_10 = csqrt(sf[10]);
    mu[0]          = R*T*rlog((sf[0]*sf[5]*cs_10)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[1]*sf[6]*cs_10)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[6]*sf[0]*cs_10)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((1.4142*sf[4]*cp_9_0p25*sf[5]*cp_10_0p25)) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((1.4142*cp_9_0p25*sf[3]*sf[5]*cp_10_0p25 + d_em[4])) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((sf[2]*sf[7]*cs_10 + d_em[5])) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((sf[8]*sf[0]*cs_10 + d_em[6])) + gb[6] + mu_Gex[6];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_opx(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of sa_mp
*/
double obj_mpe_sa(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_sa(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[2]*x[0] - x[2] + 0.75*x[3] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = -x[2]*x[0] - 0.75*x[3] - x[0]*x[1] + x[0];
    sf[2]          = x[2];
    sf[3]          = x[1];
    sf[4]          = -0.25*x[3] - x[0] + 1.0;
    sf[5]          = 0.25*x[3] + x[0];
    sf[6]          = -x[2] - x[1] + 1.0;
    sf[7]          = x[2] + x[1];
    
    
    double complex cp_4_3p0 = cpow(sf[4], 3.0);
    double complex cp_5_3p0 = cpow(sf[5], 3.0);
    mu[0]          = R*T*rlog((sf[0]*cp_4_3p0*sf[6])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[3]*sf[7]*cp_4_3p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[1]*cp_5_3p0*sf[6])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_5_3p0*sf[0]*sf[6])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((sf[7]*sf[2]*cp_4_3p0 + d_em[4])) + gb[4] + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_sa(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of cd_mp
*/
double obj_mpe_cd(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_cd(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = -x[0]*x[1] +x[0];
    sf[1]          =x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[2]          =x[1];
    sf[3]          =x[2];
    sf[4]          = 1.0 - x[2];
    
    
    double complex cp_1_2p0 = cpow(sf[1], 2.0);
    double complex cp_0_2p0 = cpow(sf[0], 2.0);
    double complex cp_2_2p0 = cpow(sf[2], 2.0);
    mu[0]          = gb[0] + R*T*rlog((cp_1_2p0*sf[4])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cp_0_2p0*sf[4])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_1_2p0*sf[3] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_2_2p0*sf[4] + d_em[3])) + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_cd(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of st_mp
*/
double obj_mpe_st(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_st(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[1]*x[0] - x[1] - x[0] + 1.0;
    sf[1]          = -x[1]*x[0] + x[0];
    sf[2]          = x[1];
    sf[3]          = -x[2] - 1.33333333333333*x[3] + 1.0;
    sf[4]          = x[2];
    sf[5]          = x[3];
    sf[6]          = 1./3.*x[3];
    
    
    double complex cp_3_2p0 = cpow(sf[3], 2.0);
    double complex cp_0_4p0 = cpow(sf[0], 4.0);
    double complex cp_1_4p0 = cpow(sf[1], 4.0);
    double complex cp_2_4p0 = cpow(sf[2], 4.0);
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cp_5_1p5 = cpow(sf[5], 1.5);
    double complex cs_6 = csqrt(sf[6]);
    mu[0]          = R*T*rlog((cp_3_2p0*cp_0_4p0)) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((cp_3_2p0*cp_1_4p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((cp_3_2p0*cp_2_4p0 + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cp_4_2p0*cp_0_4p0 + d_em[3])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((3.0792*cp_0_4p0*cp_5_1p5*cs_6 + d_em[4])) + gb[4] + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_st(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of chl_mp
*/
double obj_mpe_chl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_chl(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = -x[3]*x[5] + x[3]*x[0] - x[3] + x[5]*x[4] - x[5]*x[1] + x[5] - x[4]*x[0] + x[4] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[1]          = x[3]*x[5] - x[3]*x[0] - x[5]*x[4] + x[5]*x[1] - x[5] + x[4]*x[0] - x[0]*x[1] + x[0];
    sf[2]          = -x[4] + x[1];
    sf[3]          = 0.25*x[2]*x[6] + 0.25*x[3]*x[5] + x[3]*x[0] - x[3] - 0.25*x[5]*x[4] + 0.25*x[5]*x[1] - 0.25*x[5] + 0.25*x[6]*x[4] + 0.25*x[6]*x[1] - 0.25*x[6] - x[0] + 1.0;
    sf[4]          = x[3];
    sf[5]          = -0.25*x[2]*x[6] - 0.25*x[3]*x[5] - x[3]*x[0] + 0.25*x[5]*x[4] - 0.25*x[5]*x[1] + 0.25*x[5] - 0.25*x[6]*x[4] - 0.25*x[6]*x[1] + 0.25*x[6] + x[0];
    sf[6]          = -x[2]*x[6] + x[2]*x[0] - x[2] - x[6]*x[4] - x[6]*x[1] + x[6] + x[4]*x[0] - x[4] + x[0]*x[1] - x[0] - x[1] + 1.0;
    sf[7]          = x[2]*x[6] - x[2]*x[0] + x[6]*x[4] + x[6]*x[1] - x[6] - x[4]*x[0] - x[0]*x[1] + x[0];
    sf[8]          = x[2];
    sf[9]          = x[4] + x[1];
    sf[10]          = -0.5*x[2] - x[1] + 1.0;
    sf[11]          = 0.5*x[2] + x[1];
    
    
    double complex cp_3_4p0 = cpow(sf[3], 4.0);
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_5_4p0 = cpow(sf[5], 4.0);
    double complex cp_4_5p0 = cpow(sf[4], 5.0);
    mu[0]          = R*T*rlog((4.0*sf[9]*sf[11]*sf[0]*cp_3_4p0*sf[10])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[0]*cp_3_4p0*sf[6]*cp_10_2p0)) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[2]*sf[9]*cp_11_2p0*cp_3_4p0)) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((4.0*sf[9]*sf[11]*sf[1]*cp_5_4p0*sf[10])) + gb[3] + mu_Gex[3];
    mu[4]          = R*T*rlog((cp_5_4p0*sf[7]*sf[0]*cp_10_2p0)) + gb[4] + mu_Gex[4];
    mu[5]          = R*T*rlog((sf[1]*cp_3_4p0*sf[6]*cp_10_2p0)) + gb[5] + mu_Gex[5];
    mu[6]          = R*T*rlog((4.0*sf[11]*sf[8]*sf[0]*cp_3_4p0*sf[10] + d_em[6])) + gb[6] + mu_Gex[6];
    mu[7]          = R*T*rlog((4.0*sf[9]*sf[11]*cp_4_5p0*sf[10] + d_em[7])) + gb[7] + mu_Gex[7];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_chl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of ctd_mp
*/
double obj_mpe_ctd(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_ctd(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[2];
    sf[1]          = x[2];
    sf[2]          = -x[1]*x[0] + x[0];
    sf[3]          = x[1]*x[0] - x[1] - x[0] + 1.0;
    sf[4]          = x[1];
    
    
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    mu[0]          = R*T*rlog((cs_0*sf[3])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((cs_0*sf[2])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((cs_0*sf[4] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((cs_1*sf[3] + d_em[3])) + gb[3] + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_ctd(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of sp_mp
*/
double obj_mpe_sp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_sp(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = x[1];
    sf[1]          = -x[1] - x[2] + 1.0;
    sf[2]          = x[2];
    sf[3]          = 1.0 - x[0];
    sf[4]          = x[0];
    
    
    mu[0]          = R*T*rlog((sf[0]*sf[4])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((sf[0]*sf[3])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((sf[4]*sf[1] + d_em[2])) + gb[2] + mu_Gex[2];
    mu[3]          = R*T*rlog((sf[4]*sf[2] + d_em[3])) + gb[3] + mu_Gex[3];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        double dsf[5][3] = {{0.0,1.0,0.0},{0.0,-1.0,-1.0},{0.0,0.0,1.0},{-1.0,0.0,0.0},{1.0,0.0,0.0}};
        int    ia[4]    = {0, 0, 4, 4};
        int    ib[4]    = {4, 3, 1, 2};
        double de[4]    = {0.0, 0.0, d_em[2], d_em[3]};
        dpdx_mpe_sp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            for (int j = 0; j < n_em; j++){
                dfx[i] += d->factor*R*T*d->p[j]*(sf[ib[j]]*dsf[ia[j]][i] + sf[ia[j]]*dsf[ib[j]][i])/(sf[ia[j]]*sf[ib[j]] + de[j]);
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

    
/**
    Objective function of ilm
*/
double obj_mpe_ilm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_ilm(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 0.5*x[0] + 0.5*x[1];
    sf[1]          = 0.5*x[0] - 0.5*x[1];
    sf[2]          = 1.0 - x[0];
    sf[3]          = 0.5*x[0] - 0.5*x[1];
    sf[4]          = 0.5*x[0] + 0.5*x[1];
    sf[5]          = 1.0 - x[0];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[4] + d_em[0])) + mu_Gex[0];
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_4 = csqrt(sf[4]);
    mu[1]          = gb[1] + R*T*rlog((4.0*cs_0*cs_1*cs_3*cs_4 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((sf[2]*sf[5] + d_em[2])) + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_ilm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}


/**
    Objective function of ilmm_mp
*/
double obj_mpe_ilmm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_ilmm(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2] + 0.5*x[3];
    sf[1]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2] - 0.5*x[3];
    sf[2]          =x[1];
    sf[3]          =x[2];
    sf[4]          = 1.0 - x[0];
    sf[5]          = 0.5*x[0] - 0.5*x[1] - 0.5*x[2] - 0.5*x[3];
    sf[6]          = 0.5*x[0] + 0.5*x[1] + 0.5*x[2] + 0.5*x[3];
    
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]*sf[6] + d_em[0])) + mu_Gex[0];
    double complex cp_4_2p0 = cpow(sf[4], 2.0);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_6 = csqrt(sf[6]);
    mu[1]          = gb[1] + R*T*rlog((4.0*cs_0*cs_1*cs_5*cs_6 + d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_4_2p0 + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[2]*sf[6] + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[3]*sf[6] + d_em[4])) + mu_Gex[4];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_ilmm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of mt_mp
*/
double obj_mpe_mt(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_mt(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 0.5 - 0.5*x[0];
    sf[1]          = -0.5*x[1] + x[0];
    sf[2]          = 0.5*x[1] - 0.5*x[0] + 0.5;
    sf[3]          = x[1];
    sf[4]          = 1.0 - x[1];
    
    
    mu[0]          = R*T*rlog((4.0*sf[1]*sf[3]*sf[2] + d_em[0])) + gb[0] + mu_Gex[0];
    mu[1]          = R*T*rlog((6.75*cpow(sf[1], 4.0/3.0)*cpow(sf[3], 2.0/3.0)*cpow(sf[2], 2.0/3.0)*cpow(sf[4], 1.0/3.0) + d_em[1])) + gb[1] + mu_Gex[1];
    mu[2]          = R*T*rlog((4.0*sf[2]*sf[4]*sf[0]+ d_em[2])) + gb[2] + mu_Gex[2];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_mt(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of fl
*/
double obj_mpe_fl(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_fl(SS_ref_db,x);

    
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]+ d_em[0]));
    mu[1]          = gb[1] + R*T*rlog((sf[1]+ d_em[1]));
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_fl(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    
/**
    Objective function of occm
*/
double obj_mpe_occm(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mpe_occm(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = -x[0] - x[1] + 0.5*x[2] + 1.0;
    sf[1]          = x[0] - 0.5*x[2] + 0.25*x[3];
    sf[2]          = x[1] - 0.25*x[3];
    sf[3]          = -x[0] - x[1] - 0.5*x[2] + 1.0;
    sf[4]          = x[0] + 0.5*x[2] - 0.75*x[3];
    sf[5]          = x[1] + 0.75*x[3];
    sf[6]          = -x[0] - x[1] - 0.5*x[2] + 1.0;
    sf[7]          = x[0] + 0.5*x[2] + 0.25*x[3];
    sf[8]          = x[1] - 0.25*x[3];
    
    
    double complex cp_3_0p25 = cpow(sf[3], 0.25);
    double complex cp_6_0p25 = cpow(sf[6], 0.25);
    double complex cp_4_0p25 = cpow(sf[4], 0.25);
    double complex cp_7_0p25 = cpow(sf[7], 0.25);
    double complex cp_5_0p25 = cpow(sf[5], 0.25);
    double complex cp_8_0p25 = cpow(sf[8], 0.25);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_2 = csqrt(sf[2]);
    mu[0]          = gb[0] + R*T*rlog((cs_0*cp_3_0p25*cp_6_0p25)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_0*cp_4_0p25*cp_7_0p25)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cs_1*cp_4_0p25*cp_7_0p25)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cs_2*cp_5_0p25*cp_8_0p25)) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cs_0*cp_5_0p25*cp_7_0p25)) + mu_Gex[4];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_occm(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

  
/**
    Objective function of dio
*/
double obj_mpe_dio(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_dio(SS_ref_db,x);

    mu_Gex_sym_n2(d, mu_Gex);
    
    sf[0]          =x[0]*x[1] - x[0]*x[3] - x[0] - x[1]*x[5] - x[1] - x[3]*x[5] +x[3] +x[5] + 1.0;
    sf[1]          = -x[0]*x[1] +x[0]*x[3] +x[0] +x[1]*x[5] +x[3]*x[5] - x[5];
    sf[2]          =x[1]*x[2] - x[4];
    sf[3]          = -x[1]*x[2] +x[1] - x[3] +x[4];
    sf[4]          =x[0]*x[1] +x[0]*x[3] - x[0] +x[1]*x[5] - x[1] +x[3]*x[5] - x[3] - x[5] + 1.0;
    sf[5]          = -x[0]*x[1] - x[0]*x[3] +x[0] - x[1]*x[5] - x[3]*x[5] +x[5];
    sf[6]          =x[1]*x[2] +x[4];
    sf[7]          = -x[1]*x[2] +x[1] +x[3] - x[4];
    sf[8]          =x[1] - x[3];
    sf[9]          = -x[1] +x[3] + 1.0;
    sf[10]          =x[1] +x[3];
    sf[11]          = -x[1] - x[3] + 1.0;
    
    
    double complex cs_10 = csqrt(sf[10]);
    double complex cs_3 = csqrt(sf[3]);
    double complex cs_7 = csqrt(sf[7]);
    double complex cs_8 = csqrt(sf[8]);
    double complex cs_0 = csqrt(sf[0]);
    double complex cs_11 = csqrt(sf[11]);
    double complex cs_4 = csqrt(sf[4]);
    double complex cs_9 = csqrt(sf[9]);
    double complex cs_1 = csqrt(sf[1]);
    double complex cs_5 = csqrt(sf[5]);
    double complex cs_2 = csqrt(sf[2]);
    double complex cs_6 = csqrt(sf[6]);
    mu[0]          = gb[0] + R*T*rlog((cs_10*cs_3*cs_7*cs_8 +d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((cs_0*cs_11*cs_4*cs_9 +d_em[1])) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cs_11*cs_1*cs_5*cs_9 +d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cs_10*cs_2*cs_6*cs_8 +d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cs_0*cs_10*cs_7*cs_9 +d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((cs_11*cs_1*cs_4*cs_9 +d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((cs_10*cs_3*cs_6*cs_8 +d_em[6])) + mu_Gex[6];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_dio(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}

    
/**
    Objective function of aug
*/
double obj_mpe_aug(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_aug(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }

    mu_Gex_asym_n2(d, mu_Gex);

    sf[0]          =x[0]*x[1] +x[0]*x[4] - x[0] - x[1] - 0.5*x[3]*x[5] - 0.5*x[4]*x[5] - x[4] + 0.5*x[5] + 1.0;
    sf[1]          = -x[0]*x[1] - x[0]*x[4] +x[0] + 0.5*x[3]*x[5] + 0.5*x[4]*x[5] - 0.5*x[5];
    sf[2]          =x[1] - x[2] +x[4];
    sf[3]          =x[2];
    sf[4]          =x[0]*x[3] +x[0]*x[4] - x[0] + 0.5*x[3]*x[5] - x[3] + 0.5*x[4]*x[5] - x[4] - 0.5*x[5] + 1.0;
    sf[5]          = -x[0]*x[3] - x[0]*x[4] +x[0] - 0.5*x[3]*x[5] - 0.5*x[4]*x[5] + 0.5*x[5];
    sf[6]          =x[3];
    sf[7]          =x[4];
    sf[8]          = -0.5*x[1] + 0.5*x[6] + 1.0;
    sf[9]          = 0.5*x[1] - 0.5*x[6];
    sf[10]          = -0.5*x[1] - 0.5*x[6] + 1.0;
    sf[11]          = 0.5*x[1] + 0.5*x[6];


    double complex cp_10_0p25 = cpow(sf[10], 0.25);
    double complex cp_8_0p25 = cpow(sf[8], 0.25);
    double complex cp_11_0p25 = cpow(sf[11], 0.25);
    double complex cp_10_0p125 = cpow(sf[10], 0.125);
    double complex cp_11_0p125 = cpow(sf[11], 0.125);
    double complex cp_8_0p125 = cpow(sf[8], 0.125);
    double complex cp_9_0p125 = cpow(sf[9], 0.125);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_10_0p25*sf[6]*cp_8_0p25 + d_em[0])) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0]*cp_10_0p25*sf[4]*cp_8_0p25)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((cp_10_0p25*sf[1]*sf[5]*cp_8_0p25)) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((cp_10_0p25*sf[2]*sf[7]*cp_8_0p25 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((cp_10_0p25*sf[3]*sf[7]*cp_8_0p25 + d_em[4])) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((cp_11_0p25*sf[2]*sf[6]*cp_8_0p25 + d_em[5])) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((1.4142*cp_10_0p125*cp_11_0p125*sf[2]*sf[6]*cp_8_0p125*cp_9_0p125 + d_em[6])) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_10_0p25*sf[5]*cp_8_0p25)) + mu_Gex[7];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_aug(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}
  
   
/**
    Objective function of amp
*/
double obj_mpe_amp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mat_phi   = d->mat_phi;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    double *d_em      = d->d_em;
    px_mpe_amp(SS_ref_db,x);

    d->sum_v = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_v += d->p[i]*d->v[i];
    }
    for (int i = 0; i < n_em; i++){
        d->mat_phi[i] = (d->p[i]*d->v[i])/d->sum_v;
    }
    
    mu_Gex_asym_n2(d, mu_Gex);
    
    sf[0]          = 1.0 - x[3];
    sf[1]          = -x[3]*x[4] +x[3];
    sf[2]          =x[3]*x[4];
    sf[3]          = -x[0] +x[8] + 1.0;
    sf[4]          =x[0] - x[8];
    sf[5]          =x[0]*x[1] +x[0]*x[6] +x[0]*x[7] - x[0] - x[1]*x[9] - x[1] - x[6]*x[9] - x[6] - x[7]*x[9] - x[7] +x[9] + 1.0;
    sf[6]          = -x[0]*x[1] - x[0]*x[6] - x[0]*x[7] +x[0] +x[1]*x[9] +x[6]*x[9] +x[7]*x[9] - x[9];
    sf[7]          =x[1];
    sf[8]          =x[6];
    sf[9]          =x[7];
    sf[10]          =x[5];
    sf[11]          =x[0]*x[2] +x[0]*x[5] - x[0] +x[1]*x[9] - x[2] - x[5] +x[6]*x[9] +x[7]*x[9] - 1.5*x[8] - x[9] + 1.0;
    sf[12]          = -x[0]*x[2] - x[0]*x[5] +x[0] - x[1]*x[9] - x[6]*x[9] - x[7]*x[9] + 1.5*x[8] +x[9];
    sf[13]          =x[2];
    sf[14]          = -0.5*x[1] + 0.5*x[2] - 0.25*x[3] - 0.5*x[6] - 0.5*x[7] + 1.0;
    sf[15]          = 0.5*x[1] - 0.5*x[2] + 0.25*x[3] + 0.5*x[6] + 0.5*x[7];
    sf[16]          = 1.0 - x[7];
    sf[17]          =x[7];
    
    
    double complex cp_10_2p0 = cpow(sf[10], 2.0);
    double complex cp_16_2p0 = cpow(sf[16], 2.0);
    double complex cp_3_3p0 = cpow(sf[3], 3.0);
    double complex cp_5_2p0 = cpow(sf[5], 2.0);
    double complex cp_7_2p0 = cpow(sf[7], 2.0);
    double complex cp_13_2p0 = cpow(sf[13], 2.0);
    double complex cp_11_2p0 = cpow(sf[11], 2.0);
    double complex cp_12_2p0 = cpow(sf[12], 2.0);
    double complex cp_4_3p0 = cpow(sf[4], 3.0);
    double complex cp_6_2p0 = cpow(sf[6], 2.0);
    double complex cp_8_2p0 = cpow(sf[8], 2.0);
    double complex cp_17_2p0 = cpow(sf[17], 2.0);
    double complex cp_9_2p0 = cpow(sf[9], 2.0);
    double complex cs_14 = csqrt(sf[14]);
    double complex cs_15 = csqrt(sf[15]);
    mu[0]          = gb[0] + R*T*rlog((sf[0]*cp_10_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_5_2p0)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((2.0*sf[0]*cp_10_2p0*cs_14*cs_15*cp_16_2p0*cp_3_3p0*cp_7_2p0)) + mu_Gex[1];
    mu[2]          = gb[2] + R*T*rlog((8.0*cp_10_2p0*cs_14*cs_15*cp_16_2p0*sf[1]*cp_3_3p0*sf[5]*sf[7] + d_em[2])) + mu_Gex[2];
    mu[3]          = gb[3] + R*T*rlog((sf[0]*cp_13_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_7_2p0 + d_em[3])) + mu_Gex[3];
    mu[4]          = gb[4] + R*T*rlog((sf[0]*cp_11_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_5_2p0)) + mu_Gex[4];
    mu[5]          = gb[5] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_4_3p0*cp_6_2p0)) + mu_Gex[5];
    mu[6]          = gb[6] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_6_2p0)) + mu_Gex[6];
    mu[7]          = gb[7] + R*T*rlog((sf[0]*cp_12_2p0*sf[14]*cp_16_2p0*cp_4_3p0*cp_5_2p0)) + mu_Gex[7];
    mu[8]          = gb[8] + R*T*rlog((sf[0]*cp_13_2p0*sf[14]*cp_16_2p0*cp_3_3p0*cp_8_2p0 + d_em[8])) + mu_Gex[8];
    mu[9]          = gb[9] + R*T*rlog((8.0*cp_10_2p0*cs_14*cs_15*cp_16_2p0*sf[2]*cp_3_3p0*sf[5]*sf[7] + d_em[9])) + mu_Gex[9];
    mu[10]          = gb[10] + R*T*rlog((2.0*sf[0]*cp_10_2p0*cs_14*cs_15*cp_17_2p0*cp_3_3p0*cp_9_2p0  + d_em[10] )) + mu_Gex[10];

    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    for (int k = 0; k < n_em; k++){
        d->df += d->ox_penalty[k] * d->p[k] * d->p[k];
    }

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_amp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
                dfx[i] += d->ox_penalty[j]*2.0*d->p[j]*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }

    }

    return d->df;
}


/**
    Objective function of po
*/
double obj_mpe_po(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mpe_po(SS_ref_db,x);

    double tmp = 0.0;
    double Gex = 0.0;
    mu_Gex_sym_n2(d, mu_Gex);   
  
    sf[0]          = 1.0 - x[0];
    sf[1]          = x[0];
    
    double complex cp_0_0p875 = cpow(sf[0], 0.875);
    double complex cp_1_0p125 = cpow(sf[1], 0.125);
    mu[0]          = gb[0] + R*T*rlog((1.4576*cp_0_0p875*cp_1_0p125)) + mu_Gex[0];
    mu[1]          = gb[1] + R*T*rlog((sf[0])) + mu_Gex[1];
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_po(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}

/**
    Objective function of carp
*/
double obj_mpe_carp(unsigned n, const double *x, double *grad, void *SS_ref_db){
    SS_ref *d         = (SS_ref *) SS_ref_db;

    int n_em          = d->n_em;
    double P          = d->P;
    double T          = d->T;
    double R          = d->R;

    double *gb        = d->gb_lvl;
    double *mu_Gex    = d->mu_Gex;
    double *sf        = d->sf;
    double *mu        = d->mu;
    px_mpe_carp(SS_ref_db,x);

    
    sf[0]          =x[0];
    sf[1]          = 1.0 - x[0];
    
    mu[0]          = gb[0] + R*T*rlog((sf[0]));
    mu[1]          = gb[1] + R*T*rlog((sf[1]));
    
    d->sum_apep = 0.0;
    for (int i = 0; i < n_em; i++){
        d->sum_apep += d->ape[i]*d->p[i];
    }
    d->factor = d->fbc/d->sum_apep;

    d->df_raw = 0.0;
    for (int i = 0; i < n_em; i++){
        d->df_raw += mu[i]*d->p[i];
    }
    d->df = d->df_raw * d->factor;

    if (grad){
        double *dfx    = d->dfx;
        double **dp_dx = d->dp_dx;
        dpdx_mpe_carp(SS_ref_db,x);
        for (int i = 0; i < (d->n_xeos); i++){
            dfx[i] = 0.0;
            for (int j = 0; j < n_em; j++){
                dfx[i] += (mu[j] - (d->ape[j]/d->sum_apep)*d->df_raw)*d->factor*dp_dx[j][i];
            }
            grad[i] = creal(dfx[i]);
        }
    }

    return d->df;
}
    


/**************************************************************************************/
/* DEW2019 aqueous fluid ("DEW") - see TC_database/DEW_aq_solver.h.             */
/* Unlike every other phase, DEW's actual equilibrium solve happens in          */
/* NLopt_opt_DEW_function (DEW_aq_min_iterative, not NLopt) - obj_               */
/* DEW only needs to reproduce that already-converged solution's mu/G from a    */
/* mole-fraction vector alone, because copy_to_Ppc (ss_min_function.c) unconditionally */
/* re-evaluates the phase's objective function to get the unrotated G/mu for the LP    */
/* pseudocompound pool. DEW_aq_evaluate does exactly that (one-pass, no iteration -    */
/* see its own doc comment for why that's mathematically equivalent at convergence).   */
/**************************************************************************************/
void p2x_DEW(void *SS_ref_db, double eps){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    int n_em   = d->n_em;

    for (int i = 0; i < n_em; i++){
        d->iguess[i]  = d->p[i];
    }
    for (int i = 0; i < d->n_xeos; i++){
        if (d->iguess[i] < d->bounds[i][0]){ d->iguess[i] = d->bounds[i][0]; }
        if (d->iguess[i] > d->bounds[i][1]){ d->iguess[i] = d->bounds[i][1]; }
    }
}

void px_DEW(void *SS_ref_db, const double *x){
    SS_ref *d  = (SS_ref *) SS_ref_db;
    int n_em    = d->n_em;

    for (int i = 0; i < n_em; i++){
        d->p[i] = x[i];
    }
}

double obj_DEW(unsigned n, const double *x, double *grad, void *SS_ref_db) {
    SS_ref *d    = (SS_ref *) SS_ref_db;
    int n_em     = d->n_em;
    int n_sp     = n_em - 1;   /* water is the last endmember, see G_SS_DEW_function */

    /* Read d->gb_lvl, NOT d->gbase directly - every obj_* function in this codebase
       follows this convention: the caller
       toggles gb_lvl between rotated (gbase - Gamma.Comp, via rotate_hyperplane) and
       unrotated (== gbase, via non_rot_hyperplane) before invoking the objective
       function, so the SAME function returns a hyperplane-relative driving force when
       called from PC_function (rotated) and the absolute G when called from
       copy_to_Ppc (unrotated) - see tools/DEW_implementation_plan.md Phase 5. Hardcoding
       d->gbase here (an earlier draft did) made every DEW driving force report the
       phase's *absolute* G instead of ~0 at equilibrium. */
    AQ_data AQ_shim;
    AQ_shim.n_sp  = n_sp;
    AQ_shim.gbase = d->gb_lvl;
    AQ_shim.z     = d->mat_phi;      /* charge */
    AQ_shim.rho_w = d->densityW;
    AQ_shim.gb_w  = d->gb_lvl[n_sp];

    double mu[n_em];
    double G;
    DEW_aq_evaluate(&AQ_shim, x, d->R, d->T, d->P, mu, &G);

    for (int i = 0; i < n_em; i++){ d->mu[i] = mu[i]; }

    px_DEW(SS_ref_db, x);

    /* explicitly set d->sf[] here (see tools/DEW_implementation_plan.md Phase 5) */
    for (int i = 0; i < n_em; i++){ d->sf[i] = x[i]; }

    d->factor  = 1.0;   /* matches DEW_19_gbase.jl's AF_ref.factor, always 1.0 - no bulk-rock atom-count normalization for this phase, see Phase 2 */
    d->df_raw  = G;
    d->df      = G;

    if (grad){
        for (int i = 0; i < (int)n; i++){ grad[i] = isfinite(mu[i]) ? mu[i] : 0.0; }
    }

    return d->df;
}


void p2x_mtl_g(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((-3*d->p[2] + d->p[3] + d->p[4] - d->p[5] + 3) != 0.0) ? (3*d->p[1] + d->p[4])/(-3*d->p[2] + d->p[3] + d->p[4] - d->p[5] + 3) : d->bounds[0][0];
	d->iguess[1]  = d->p[2];
	d->iguess[2]  = d->p[3] + d->p[4];
	d->iguess[3]  = (((3*d->p[2] + d->p[5] - 3)*(-3*d->p[2] + d->p[3] + d->p[4] - d->p[5] + 3)) != 0.0) ? (3*d->p[1]*d->p[3] + 3*d->p[1]*d->p[4] + 3*d->p[2]*d->p[4] + d->p[4]*d->p[5] - 3*d->p[4])/((3*d->p[2] + d->p[5] - 3)*(-3*d->p[2] + d->p[3] + d->p[4] - d->p[5] + 3)) : d->bounds[3][0];
	d->iguess[4]  = d->p[5];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_fp(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = d->p[1];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_mpv(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((d->p[2] + d->p[3] + d->p[4] - 1) != 0.0) ? (-d->p[1])/(d->p[2] + d->p[3] + d->p[4] - 1) : d->bounds[0][0];
	d->iguess[1]  = d->p[3];
	d->iguess[2]  = d->p[2];
	d->iguess[3]  = d->p[4];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_cpv(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((d->p[2] + d->p[3] + d->p[4] - 1) != 0.0) ? (-d->p[1])/(d->p[2] + d->p[3] + d->p[4] - 1) : d->bounds[0][0];
	d->iguess[1]  = d->p[3];
	d->iguess[2]  = d->p[2];
	d->iguess[3]  = d->p[4];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_crn(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((d->p[1] + d->p[2]) != 0.0) ? (d->p[2])/(d->p[1] + d->p[2]) : d->bounds[0][0];
	d->iguess[1]  = -d->p[1] - d->p[2] + 1;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_cf(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = d->p[2] + d->p[3] + d->p[4];
	d->iguess[1]  = ((-d->p[1] + d->p[2] + d->p[3] + d->p[4] - d->p[5] + 1) != 0.0) ? (2*d->p[3] + d->p[4])/(-d->p[1] + d->p[2] + d->p[3] + d->p[4] - d->p[5] + 1) : d->bounds[1][0];
	d->iguess[2]  = (((d->p[1] + d->p[5] - 1)*(-d->p[1] + d->p[2] + d->p[3] + d->p[4] - d->p[5] + 1)) != 0.0) ? (-d->p[1]*d->p[3] - d->p[2]*d->p[3] - d->p[2]*d->p[4] - pow(d->p[3], 2) - 2*d->p[3]*d->p[4] - d->p[3]*d->p[5] + d->p[3] - pow(d->p[4], 2))/((d->p[1] + d->p[5] - 1)*(-d->p[1] + d->p[2] + d->p[3] + d->p[4] - d->p[5] + 1)) : d->bounds[2][0];
	d->iguess[3]  = d->p[1];
	d->iguess[4]  = d->p[5];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_nal(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = (1.0/6.0)*d->p[1] + (1.0/6.0)*d->p[2] - 5.0/6.0*d->p[3] - 5.0/6.0*d->p[4] - 5.0/6.0*d->p[5] - 5.0/6.0*d->p[6] + 5.0/6.0;
	d->iguess[1]  = ((d->p[2] + 4*d->p[3] + 4*d->p[4] + 4*d->p[5] + 4*d->p[6] + 2) != 0.0) ? (6*d->p[4] + d->p[5] + 3*d->p[6])/(d->p[2] + 4*d->p[3] + 4*d->p[4] + 4*d->p[5] + 4*d->p[6] + 2) : d->bounds[1][0];
	d->iguess[2]  = (((d->p[2] + d->p[3] + d->p[4] + d->p[5] + d->p[6])*(d->p[2] + 4*d->p[3] + 4*d->p[4] + 4*d->p[5] + 4*d->p[6] + 2)) != 0.0) ? (5*d->p[2]*d->p[4] + 2*d->p[2]*d->p[6] + 2*d->p[3]*d->p[4] - 3*d->p[3]*d->p[5] - d->p[3]*d->p[6] + 2*pow(d->p[4], 2) - d->p[4]*d->p[5] + d->p[4]*d->p[6] - 2*d->p[4] - 3*pow(d->p[5], 2) - 4*d->p[5]*d->p[6] - 2*d->p[5] - pow(d->p[6], 2) - 2*d->p[6])/((d->p[2] + d->p[3] + d->p[4] + d->p[5] + d->p[6])*(d->p[2] + 4*d->p[3] + 4*d->p[4] + 4*d->p[5] + 4*d->p[6] + 2)) : d->bounds[2][0];
	d->iguess[3]  = ((d->p[2] + 4*d->p[3] + 4*d->p[4] + 4*d->p[5] + 4*d->p[6] + 2) != 0.0) ? (-d->p[2]*d->p[4] - d->p[2]*d->p[6] - 4*d->p[3]*d->p[4] - 4*d->p[3]*d->p[6] - 4*pow(d->p[4], 2) - 4*d->p[4]*d->p[5] - 8*d->p[4]*d->p[6] + 4*d->p[4] - 4*d->p[5]*d->p[6] + d->p[5] - 4*pow(d->p[6], 2) + d->p[6])/(d->p[2] + 4*d->p[3] + 4*d->p[4] + 4*d->p[5] + 4*d->p[6] + 2) : d->bounds[3][0];
	d->iguess[4]  = d->p[1];
	d->iguess[5]  = -d->p[1] - d->p[2] - d->p[3] - d->p[4] - d->p[5] - d->p[6] + 1;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_aki(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((d->p[1] + d->p[2]) != 0.0) ? (d->p[2])/(d->p[1] + d->p[2]) : d->bounds[0][0];
	d->iguess[1]  = -d->p[1] - d->p[2] + 1;

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_ol(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = d->p[1];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_wad(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = d->p[1];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_ring(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = d->p[1];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_cpx(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((d->p[1] - d->p[2] - d->p[3] + d->p[4] + d->p[5] + 1) != 0.0) ? (2*d->p[1] + d->p[5])/(d->p[1] - d->p[2] - d->p[3] + d->p[4] + d->p[5] + 1) : d->bounds[0][0];
	d->iguess[1]  = d->p[2];
	d->iguess[2]  = d->p[1] + d->p[4] + d->p[5];
	d->iguess[3]  = d->p[3];
	d->iguess[4]  = (((d->p[2] + d->p[3] - 1)*(d->p[1] - d->p[2] - d->p[3] + d->p[4] + d->p[5] + 1)) != 0.0) ? (-pow(d->p[1], 2) - d->p[1]*d->p[2] - d->p[1]*d->p[3] - d->p[1]*d->p[4] - d->p[1]*d->p[5] + d->p[1] - d->p[2]*d->p[5] - d->p[3]*d->p[5] + d->p[5])/((d->p[2] + d->p[3] - 1)*(d->p[1] - d->p[2] - d->p[3] + d->p[4] + d->p[5] + 1)) : d->bounds[4][0];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_opx(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((d->p[3] + d->p[4] - 2) != 0.0) ? (-2*d->p[1] - d->p[2])/(d->p[3] + d->p[4] - 2) : d->bounds[0][0];
	d->iguess[1]  = d->p[4];
	d->iguess[2]  = d->p[3];
	d->iguess[3]  = ((d->p[3] + d->p[4] - 2) != 0.0) ? (2*d->p[1]*d->p[3] + 2*d->p[1]*d->p[4] + 2*d->p[2]*d->p[3] + 2*d->p[2]*d->p[4] - 2*d->p[2])/(d->p[3] + d->p[4] - 2) : d->bounds[3][0];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mtl_hpx(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((d->p[3] + d->p[4] - 2) != 0.0) ? (-2*d->p[1] - d->p[2])/(d->p[3] + d->p[4] - 2) : d->bounds[0][0];
	d->iguess[1]  = d->p[4];
	d->iguess[2]  = d->p[3];
	d->iguess[3]  = ((d->p[3] + d->p[4] - 2) != 0.0) ? (2*d->p[1]*d->p[3] + 2*d->p[1]*d->p[4] + 2*d->p[2]*d->p[3] + 2*d->p[2]*d->p[4] - 2*d->p[2])/(d->p[3] + d->p[4] - 2) : d->bounds[3][0];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void p2x_mb_ta(void *SS_ref_db, double eps){
	SS_ref *d  = (SS_ref *) SS_ref_db;

	d->iguess[0]  = ((6*d->p[3] + d->p[4] - 6) != 0.0) ? (-6*d->p[1] - 2*d->p[2])/(6*d->p[3] + d->p[4] - 6) : d->bounds[0][0];
	d->iguess[1]  = d->p[3] + (1.0/2.0)*d->p[4];
	d->iguess[2]  = d->p[3];
	d->iguess[3]  = (((2*d->p[3] + d->p[4] - 2)*(6*d->p[3] + d->p[4] - 6)) != 0.0) ? (4*d->p[1]*d->p[4] - 8*d->p[2]*d->p[3] + 8*d->p[2])/((2*d->p[3] + d->p[4] - 2)*(6*d->p[3] + d->p[4] - 6)) : d->bounds[3][0];

	for (int i = 0; i < d->n_xeos; i++){
		if (d->iguess[i] < d->bounds[i][0]){
			d->iguess[i] = d->bounds[i][0];
		}
		if (d->iguess[i] > d->bounds[i][1]){
			d->iguess[i] = d->bounds[i][1];
		}
	}
}

void TC_mp_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 					 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "liq")   == 0 ){
			P2X_read[iss]  = p2x_mp_liq; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			P2X_read[iss]  = p2x_mp_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "bi")    == 0){
			P2X_read[iss]  = p2x_mp_bi; 		}
		else if (strcmp( gv.SS_list[iss], "g")     == 0){
			P2X_read[iss]  = p2x_mp_g; 			}
		else if (strcmp( gv.SS_list[iss], "ep")    == 0){
			P2X_read[iss]  = p2x_mp_ep; 		}
		else if (strcmp( gv.SS_list[iss], "ma")    == 0){
			P2X_read[iss]  = p2x_mp_ma; 		}
		else if (strcmp( gv.SS_list[iss], "mu")    == 0){
			P2X_read[iss]  = p2x_mp_mu; 		}
		else if (strcmp( gv.SS_list[iss], "opx")   == 0){
			P2X_read[iss]  = p2x_mp_opx; 		}
		else if (strcmp( gv.SS_list[iss], "sa")    == 0){
			P2X_read[iss]  = p2x_mp_sa; 		}
		else if (strcmp( gv.SS_list[iss], "cd")    == 0){
			P2X_read[iss]  = p2x_mp_cd; 		}
		else if (strcmp( gv.SS_list[iss], "st")    == 0){
			P2X_read[iss]  = p2x_mp_st; 		}
		else if (strcmp( gv.SS_list[iss], "chl")   == 0){
			P2X_read[iss]  = p2x_mp_chl; 		}
		else if (strcmp( gv.SS_list[iss], "ctd")   == 0){
			P2X_read[iss]  = p2x_mp_ctd; 		}
		else if (strcmp( gv.SS_list[iss], "sp")    == 0){
			P2X_read[iss]  = p2x_mp_sp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm")   == 0){
			P2X_read[iss]  = p2x_mp_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilmm")   == 0){
			P2X_read[iss]  = p2x_mp_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "mt")    == 0){
			P2X_read[iss]  = p2x_mp_mt; 		}
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			P2X_read[iss]  = p2x_DEW; 		    }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_mpe_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 					 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "liq")   == 0 ){
			P2X_read[iss]  = p2x_mpe_liq; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			P2X_read[iss]  = p2x_mpe_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "plc") == 0){
			P2X_read[iss]  = p2x_mpe_plc; 		}
		else if (strcmp( gv.SS_list[iss], "scp") == 0){
			P2X_read[iss]  = p2x_mpe_scp; 		}
		else if (strcmp( gv.SS_list[iss], "bi")    == 0){
			P2X_read[iss]  = p2x_mpe_bi; 		}
		else if (strcmp( gv.SS_list[iss], "g")     == 0){
			P2X_read[iss]  = p2x_mpe_g; 			}
		else if (strcmp( gv.SS_list[iss], "ep")    == 0){
			P2X_read[iss]  = p2x_mpe_ep; 		}
		else if (strcmp( gv.SS_list[iss], "ma")    == 0){
			P2X_read[iss]  = p2x_mpe_ma; 		}
		else if (strcmp( gv.SS_list[iss], "mu")    == 0){
			P2X_read[iss]  = p2x_mpe_mu; 		}
		else if (strcmp( gv.SS_list[iss], "opx")   == 0){
			P2X_read[iss]  = p2x_mpe_opx; 		}
		else if (strcmp( gv.SS_list[iss], "sa")    == 0){
			P2X_read[iss]  = p2x_mpe_sa; 		}
		else if (strcmp( gv.SS_list[iss], "cd")    == 0){
			P2X_read[iss]  = p2x_mpe_cd; 		}
		else if (strcmp( gv.SS_list[iss], "st")    == 0){
			P2X_read[iss]  = p2x_mpe_st; 		}
		else if (strcmp( gv.SS_list[iss], "chl")   == 0){
			P2X_read[iss]  = p2x_mpe_chl; 		}
		else if (strcmp( gv.SS_list[iss], "ctd")   == 0){
			P2X_read[iss]  = p2x_mpe_ctd; 		}
		else if (strcmp( gv.SS_list[iss], "sp")    == 0){
			P2X_read[iss]  = p2x_mpe_sp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm")   == 0){
			P2X_read[iss]  = p2x_mpe_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilmm")   == 0){
			P2X_read[iss]  = p2x_mpe_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "mt")    == 0){
			P2X_read[iss]  = p2x_mpe_mt; 		}
		else if (strcmp( gv.SS_list[iss], "fl")   == 0){
			P2X_read[iss]  = p2x_mpe_fl; 		}
		else if (strcmp( gv.SS_list[iss], "occm")   == 0){
			P2X_read[iss]  = p2x_mpe_occm; 		}
		else if (strcmp( gv.SS_list[iss], "aug")    == 0){
			P2X_read[iss]  = p2x_mpe_aug; 		}
		else if (strcmp( gv.SS_list[iss], "dio")   == 0){
			P2X_read[iss]  = p2x_mpe_dio; 		}
		else if (strcmp( gv.SS_list[iss], "po")   == 0){
			P2X_read[iss]  = p2x_mpe_po; 		}
		else if (strcmp( gv.SS_list[iss], "amp")    == 0){
			P2X_read[iss]  = p2x_mpe_amp; 		}
		else if (strcmp( gv.SS_list[iss], "oamp")    == 0){
            P2X_read[iss]  = p2x_mb_oamp; }
        else if (strcmp( gv.SS_list[iss], "carp")    == 0){
            P2X_read[iss]  = p2x_mpe_carp; 		}
        else if (strcmp( gv.SS_list[iss], "DEW")    == 0){
            P2X_read[iss]  = p2x_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_mb_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 					 
	for (int iss = 0; iss < gv.len_ss; iss++){
        if (strcmp( gv.SS_list[iss], "liq")  == 0){
            P2X_read[iss]  = p2x_mb_liq;        }
        else if (strcmp( gv.SS_list[iss], "amp")  == 0){
            P2X_read[iss]  = p2x_mb_amp;         }
        else if (strcmp( gv.SS_list[iss], "aug")  == 0){
            P2X_read[iss]  = p2x_mb_aug;        }
        else if (strcmp( gv.SS_list[iss], "dio")  == 0){
            P2X_read[iss]  = p2x_mb_dio;        }
        else if (strcmp( gv.SS_list[iss], "opx")  == 0){
            P2X_read[iss]  = p2x_mb_opx;        }
        else if (strcmp( gv.SS_list[iss], "g")  == 0){
            P2X_read[iss]  = p2x_mb_g;          }
        else if (strcmp( gv.SS_list[iss], "ol")  == 0){
            P2X_read[iss]  = p2x_mb_ol;         }
        else if (strcmp( gv.SS_list[iss], "fsp")  == 0){
            P2X_read[iss]  = p2x_mb_fsp;        }
        else if (strcmp( gv.SS_list[iss], "abc")  == 0){
            P2X_read[iss]  = p2x_mb_abc;        }
        else if (strcmp( gv.SS_list[iss], "k4tr")  == 0){
            P2X_read[iss]  = p2x_mb_k4tr;       }
        else if (strcmp( gv.SS_list[iss], "sp")  == 0){
            P2X_read[iss]  = p2x_mb_sp;         }
        else if (strcmp( gv.SS_list[iss], "spl")  == 0){
            P2X_read[iss]  = p2x_mb_spl;         }
        else if (strcmp( gv.SS_list[iss], "ilm")  == 0){
            P2X_read[iss]  = p2x_mb_ilm;        }
        else if (strcmp( gv.SS_list[iss], "ilmm")  == 0){
            P2X_read[iss]  = p2x_mb_ilmm;       }
        else if (strcmp( gv.SS_list[iss], "ep")  == 0){
            P2X_read[iss]  = p2x_mb_ep;         }
        else if (strcmp( gv.SS_list[iss], "bi")  == 0){
            P2X_read[iss]  = p2x_mb_bi;         }
        else if (strcmp( gv.SS_list[iss], "mu")  == 0){
            P2X_read[iss]  = p2x_mb_mu;         }
        else if (strcmp( gv.SS_list[iss], "chl")  == 0){
            P2X_read[iss]  = p2x_mb_chl;        }
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			P2X_read[iss]  = p2x_DEW;     }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_mb_ext_P2X_init(	        P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 					 
	for (int iss = 0; iss < gv.len_ss; iss++){
        if (strcmp( gv.SS_list[iss], "liq")  == 0){
            P2X_read[iss]  = p2x_mb_liq;        }
        else if (strcmp( gv.SS_list[iss], "amp")  == 0){
            P2X_read[iss]  = p2x_mb_amp;         }
        else if (strcmp( gv.SS_list[iss], "aug")  == 0){
            P2X_read[iss]  = p2x_mb_aug;        }
        else if (strcmp( gv.SS_list[iss], "dio")  == 0){
            P2X_read[iss]  = p2x_mb_dio;        }
        else if (strcmp( gv.SS_list[iss], "opx")  == 0){
            P2X_read[iss]  = p2x_mb_opx;        }
        else if (strcmp( gv.SS_list[iss], "g")  == 0){
            P2X_read[iss]  = p2x_mb_g;          }
        else if (strcmp( gv.SS_list[iss], "ol")  == 0){
            P2X_read[iss]  = p2x_mb_ol;         }
        else if (strcmp( gv.SS_list[iss], "fsp")  == 0){
            P2X_read[iss]  = p2x_mb_fsp;        }
        else if (strcmp( gv.SS_list[iss], "abc")  == 0){
            P2X_read[iss]  = p2x_mb_abc;        }
        else if (strcmp( gv.SS_list[iss], "k4tr")  == 0){
            P2X_read[iss]  = p2x_mb_k4tr;       }
        else if (strcmp( gv.SS_list[iss], "sp")  == 0){
            P2X_read[iss]  = p2x_mb_sp;         }
        else if (strcmp( gv.SS_list[iss], "spl")  == 0){
            P2X_read[iss]  = p2x_mb_spl;         }
        else if (strcmp( gv.SS_list[iss], "ilm")  == 0){
            P2X_read[iss]  = p2x_mb_ilm;        }
        else if (strcmp( gv.SS_list[iss], "ilmm")  == 0){
            P2X_read[iss]  = p2x_mb_ilmm;       }
        else if (strcmp( gv.SS_list[iss], "ep")  == 0){
            P2X_read[iss]  = p2x_mb_ep;         }
        else if (strcmp( gv.SS_list[iss], "bi")  == 0){
            P2X_read[iss]  = p2x_mb_bi;         }
        else if (strcmp( gv.SS_list[iss], "mu")  == 0){
            P2X_read[iss]  = p2x_mb_mu;         }
        else if (strcmp( gv.SS_list[iss], "chl")  == 0){
            P2X_read[iss]  = p2x_mb_chl;        }
        else if (strcmp( gv.SS_list[iss], "ta")  == 0){
            P2X_read[iss]  = p2x_mb_ta;         }
        else if (strcmp( gv.SS_list[iss], "oamp")  == 0){
            P2X_read[iss]  = p2x_mb_oamp;       }
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			P2X_read[iss]  = p2x_DEW;     }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_ig_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 
    for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "bi")  == 0 ){
			P2X_read[iss]  = p2x_ig_bi; 		}
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			P2X_read[iss]  = p2x_ig_fper; 		}
		else if (strcmp( gv.SS_list[iss], "cd")  == 0){
			P2X_read[iss]  = p2x_ig_cd; 		}
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			P2X_read[iss]  = p2x_ig_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "ep")  == 0){
			P2X_read[iss]  = p2x_ig_ep; 		}
		else if (strcmp( gv.SS_list[iss], "fl")  == 0){
			P2X_read[iss]  = p2x_ig_fl; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			P2X_read[iss]  = p2x_ig_g; 		    }
		else if (strcmp( gv.SS_list[iss], "amp")  == 0){
			P2X_read[iss]  = p2x_ig_amp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			P2X_read[iss]  = p2x_ig_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			P2X_read[iss]  = p2x_ig_liq; 		}
		else if (strcmp( gv.SS_list[iss], "mu")  == 0){
			P2X_read[iss]  = p2x_ig_mu; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			P2X_read[iss]  = p2x_ig_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			P2X_read[iss]  = p2x_ig_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			P2X_read[iss]  = p2x_ig_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			P2X_read[iss]  = p2x_ig_spl; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			P2X_read[iss]  = p2x_ig_chl; 		}
		else if (strcmp( gv.SS_list[iss], "DEW") == 0){
			P2X_read[iss]  = p2x_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_igaw_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 
    for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "bi")  == 0 ){
			P2X_read[iss]  = p2x_ig_bi; 		}
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			P2X_read[iss]  = p2x_ig_fper; 		}
		else if (strcmp( gv.SS_list[iss], "cd")  == 0){
			P2X_read[iss]  = p2x_ig_cd; 		}
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			P2X_read[iss]  = p2x_ig_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "ep")  == 0){
			P2X_read[iss]  = p2x_ig_ep; 		}
		else if (strcmp( gv.SS_list[iss], "fl")  == 0){
			P2X_read[iss]  = p2x_ig_fl; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			P2X_read[iss]  = p2x_ig_g; 		    }
		else if (strcmp( gv.SS_list[iss], "amp")  == 0){
			P2X_read[iss]  = p2x_ig_amp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			P2X_read[iss]  = p2x_ig_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			P2X_read[iss]  = p2x_igaw_liq; 		}
		else if (strcmp( gv.SS_list[iss], "mu")  == 0){
			P2X_read[iss]  = p2x_ig_mu; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			P2X_read[iss]  = p2x_ig_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			P2X_read[iss]  = p2x_ig_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			P2X_read[iss]  = p2x_ig_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			P2X_read[iss]  = p2x_ig_spl; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			P2X_read[iss]  = p2x_ig_chl; 		}
		else if (strcmp( gv.SS_list[iss], "nph") == 0){
			P2X_read[iss]  = p2x_igad_nph;	}
		else if (strcmp( gv.SS_list[iss], "lct") == 0){
			P2X_read[iss]  = p2x_igad_lct;	}
		else if (strcmp( gv.SS_list[iss], "kals") == 0){
			P2X_read[iss]  = p2x_igad_kals;	}
		else if (strcmp( gv.SS_list[iss], "mel") == 0){
			P2X_read[iss]  = p2x_igad_mel;	}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_igd_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 
    for (int iss = 0; iss < gv.len_ss; iss++){

		if (strcmp( gv.SS_list[iss], "cpx") == 0){
			P2X_read[iss]  = p2x_igd_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			P2X_read[iss]  = p2x_igd_g; 		    }
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			P2X_read[iss]  = p2x_igd_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			P2X_read[iss]  = p2x_igd_liq; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			P2X_read[iss]  = p2x_igd_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			P2X_read[iss]  = p2x_igd_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			P2X_read[iss]  = p2x_igd_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			P2X_read[iss]  = p2x_igd_spl; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
	};		
}

void TC_igad_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 
    for (int iss = 0; iss < gv.len_ss; iss++){

		if (strcmp( gv.SS_list[iss], "cpx") == 0){
			P2X_read[iss]  = p2x_igad_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			P2X_read[iss]  = p2x_igad_g; 		    }
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			P2X_read[iss]  = p2x_igad_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			P2X_read[iss]  = p2x_igad_liq; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			P2X_read[iss]  = p2x_igad_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			P2X_read[iss]  = p2x_igad_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			P2X_read[iss]  = p2x_igad_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			P2X_read[iss]  = p2x_igad_spl; 		}
		else if (strcmp( gv.SS_list[iss], "nph")  == 0){
			P2X_read[iss]  = p2x_igad_nph; 		}
		else if (strcmp( gv.SS_list[iss], "lct") == 0){
			P2X_read[iss]  = p2x_igad_lct; 		}
		else if (strcmp( gv.SS_list[iss], "kals") == 0){
			P2X_read[iss]  = p2x_igad_kals; 		}
		else if (strcmp( gv.SS_list[iss], "mel") == 0){
			P2X_read[iss]  = p2x_igad_mel; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
	};		
}

void TC_um_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "fl")  == 0 ){
			P2X_read[iss]  = p2x_um_fluid; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			P2X_read[iss]  = p2x_um_ol; 		}
		else if (strcmp( gv.SS_list[iss], "br") == 0){
			P2X_read[iss]  = p2x_um_br; 		}
		else if (strcmp( gv.SS_list[iss], "ch")  == 0){
			P2X_read[iss]  = p2x_um_ch; 		}
		else if (strcmp( gv.SS_list[iss], "atg")  == 0){
			P2X_read[iss]  = p2x_um_atg; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			P2X_read[iss]  = p2x_um_g; 		    }
		else if (strcmp( gv.SS_list[iss], "ta")  == 0){
			P2X_read[iss]  = p2x_um_ta; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			P2X_read[iss]  = p2x_um_chl; 		}
		else if (strcmp( gv.SS_list[iss], "anth") == 0){
			P2X_read[iss]  = p2x_um_anth; 		}
		else if (strcmp( gv.SS_list[iss], "spi")  == 0){
			P2X_read[iss]  = p2x_um_spi; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			P2X_read[iss]  = p2x_um_opx; 		}
		else if (strcmp( gv.SS_list[iss], "po") == 0){
			P2X_read[iss]  = p2x_um_po; 		}
		else if (strcmp( gv.SS_list[iss], "DEW") == 0){
			P2X_read[iss]  = p2x_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_um_ext_P2X_init(	        P2X_type 			*P2X_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "fl")  == 0 ){
			P2X_read[iss]  = p2x_um_fluid; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			P2X_read[iss]  = p2x_um_ol; 		}
		else if (strcmp( gv.SS_list[iss], "br") == 0){
			P2X_read[iss]  = p2x_um_br; 		}
		else if (strcmp( gv.SS_list[iss], "ch")  == 0){
			P2X_read[iss]  = p2x_um_ch; 		}
		else if (strcmp( gv.SS_list[iss], "atg")  == 0){
			P2X_read[iss]  = p2x_um_atg; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			P2X_read[iss]  = p2x_um_g; 		    }
		else if (strcmp( gv.SS_list[iss], "ta")  == 0){
			P2X_read[iss]  = p2x_um_ta; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			P2X_read[iss]  = p2x_um_chl; 		}
		else if (strcmp( gv.SS_list[iss], "anth") == 0){
			P2X_read[iss]  = p2x_um_anth; 		}
		else if (strcmp( gv.SS_list[iss], "spi")  == 0){
			P2X_read[iss]  = p2x_um_spi; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			P2X_read[iss]  = p2x_um_opx; 		}
		else if (strcmp( gv.SS_list[iss], "po") == 0){
			P2X_read[iss]  = p2x_um_po; 		}
		else if (strcmp( gv.SS_list[iss], "pl4tr")  == 0){
			P2X_read[iss]  = p2x_ume_pl4tr; 		}
		else if (strcmp( gv.SS_list[iss], "amp") == 0){
			P2X_read[iss]  = p2x_ume_amp; 		}
		else if (strcmp( gv.SS_list[iss], "aug") == 0){
			P2X_read[iss]  = p2x_ume_aug; 		}
        else if (strcmp( gv.SS_list[iss], "spl") == 0){
			P2X_read[iss]  = p2x_ume_spl; 		}
		else if (strcmp( gv.SS_list[iss], "flc")   == 0){
			P2X_read[iss]  = p2x_mpe_fl; 		}
		else if (strcmp( gv.SS_list[iss], "occm")   == 0){
			P2X_read[iss]  = p2x_mpe_occm; 		}
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			P2X_read[iss]  = p2x_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};	
}

void TC_mtl_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){

	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "g")  == 0 ){
			P2X_read[iss]  = p2x_mtl_g; 		}
		else if (strcmp( gv.SS_list[iss], "fp")  == 0){
			P2X_read[iss]  = p2x_mtl_fp; 		}
		else if (strcmp( gv.SS_list[iss], "mpv") == 0){
			P2X_read[iss]  = p2x_mtl_mpv; 		}
		else if (strcmp( gv.SS_list[iss], "cpv") == 0){
			P2X_read[iss]  = p2x_mtl_cpv; 		}
		else if (strcmp( gv.SS_list[iss], "crn")  == 0){
			P2X_read[iss]  = p2x_mtl_crn; 		}
		else if (strcmp( gv.SS_list[iss], "cf")  == 0){
			P2X_read[iss]  = p2x_mtl_cf; 		}
		else if (strcmp( gv.SS_list[iss], "nal")   == 0){
			P2X_read[iss]  = p2x_mtl_nal; 		}
		else if (strcmp( gv.SS_list[iss], "aki")  == 0){
			P2X_read[iss]  = p2x_mtl_aki; 		}
		else if (strcmp( gv.SS_list[iss], "ol") == 0){
			P2X_read[iss]  = p2x_mtl_ol; 		}
		else if (strcmp( gv.SS_list[iss], "wad") == 0){
			P2X_read[iss]  = p2x_mtl_wad; 		}
		else if (strcmp( gv.SS_list[iss], "ring")  == 0){
			P2X_read[iss]  = p2x_mtl_ring; 		}
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			P2X_read[iss]  = p2x_mtl_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			P2X_read[iss]  = p2x_mtl_opx; 		}
		else if (strcmp( gv.SS_list[iss], "hpx")  == 0){
			P2X_read[iss]  = p2x_mtl_hpx; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_all_P2X_init(	            P2X_type 			*P2X_read,
									global_variable 	 gv				){

	for (int iss = 0; iss < gv.len_ss; iss++){

		/* liq (4 citation variants) */
		if      (strcmp( gv.SS_list[iss], "liq_S26") == 0 ){
			P2X_read[iss]  = p2x_igd_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_G16")  == 0 ){
			P2X_read[iss]  = p2x_mb_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_W14")  == 0 ){
			P2X_read[iss]  = p2x_mpe_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_G25w") == 0 ){
			P2X_read[iss]  = p2x_ig_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liqmn_R27") == 0 ){
			P2X_read[iss]  = p2x_igmn_liq; 		}

		/* fsp (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "fsp_H22")   == 0 ){
			P2X_read[iss]  = p2x_mpe_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "fsp_H22op") == 0 ){
			P2X_read[iss]  = p2x_igd_fsp; 		}

		/* g (4 citation variants) */
		else if (strcmp( gv.SS_list[iss], "g_W24") == 0 ){
			P2X_read[iss]  = p2x_ig_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_W14") == 0 ){
			P2X_read[iss]  = p2x_mpe_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_H18") == 0 ){
			P2X_read[iss]  = p2x_um_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_T21") == 0 ){
			P2X_read[iss]  = p2x_igd_g; 		}

		/* opx (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "opx_W24") == 0 ){
			P2X_read[iss]  = p2x_ig_opx; 		}
		else if (strcmp( gv.SS_list[iss], "opx_W14") == 0 ){
			P2X_read[iss]  = p2x_mpe_opx; 		}
		else if (strcmp( gv.SS_list[iss], "opx_T21") == 0 ){
			P2X_read[iss]  = p2x_igd_opx; 		}

		/* ol (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "ol_H18") == 0 ){
			P2X_read[iss]  = p2x_igad_ol; 		}
		else if (strcmp( gv.SS_list[iss], "ol_H11") == 0 ){
			P2X_read[iss]  = p2x_mb_ol; 		}

		/* ilm (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "ilm_W24") == 0 ){
			P2X_read[iss]  = p2x_ig_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilm_W00") == 0 ){
			P2X_read[iss]  = p2x_mb_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilm_T21") == 0 ){
			P2X_read[iss]  = p2x_igd_ilm; 		}

		/* spl (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "spl_T21") == 0 ){
			P2X_read[iss]  = p2x_ume_spl; 		}
		else if (strcmp( gv.SS_list[iss], "spl_W02") == 0 ){
			P2X_read[iss]  = p2x_mb_spl; 		}

		/* bi (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "bi_G25") == 0 ){
			P2X_read[iss]  = p2x_ig_bi; 		}
		else if (strcmp( gv.SS_list[iss], "bi_W14") == 0 ){
			P2X_read[iss]  = p2x_mpe_bi; 		}

		/* cd (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "cd_G25") == 0 ){
			P2X_read[iss]  = p2x_ig_cd; 		}
		else if (strcmp( gv.SS_list[iss], "cd_W14") == 0 ){
			P2X_read[iss]  = p2x_mpe_cd; 		}

		/* fl (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "fl_G25")  == 0 ){
			P2X_read[iss]  = p2x_ig_fl; 		}
		else if (strcmp( gv.SS_list[iss], "fl_EF21") == 0 ){
			P2X_read[iss]  = p2x_um_fluid; 		}
		else if (strcmp( gv.SS_list[iss], "fl_H03")  == 0 ){
			P2X_read[iss]  = p2x_mpe_fl; 		}

		/* non-collision tokens */
		else if (strcmp( gv.SS_list[iss], "ep_H11")    == 0){
			P2X_read[iss]  = p2x_mpe_ep; 		}
		else if (strcmp( gv.SS_list[iss], "ma_W14")    == 0){
			P2X_read[iss]  = p2x_mpe_ma; 		}
		else if (strcmp( gv.SS_list[iss], "mu_W14")    == 0){
			P2X_read[iss]  = p2x_mpe_mu; 		}
		else if (strcmp( gv.SS_list[iss], "sa_W14")    == 0){
			P2X_read[iss]  = p2x_mpe_sa; 		}
		else if (strcmp( gv.SS_list[iss], "st_W14")    == 0){
			P2X_read[iss]  = p2x_mpe_st; 		}
		else if (strcmp( gv.SS_list[iss], "chl_W14")   == 0){
			P2X_read[iss]  = p2x_mpe_chl; 		}
		else if (strcmp( gv.SS_list[iss], "ctd_W14")   == 0){
			P2X_read[iss]  = p2x_mpe_ctd; 		}
		else if (strcmp( gv.SS_list[iss], "sp_W02")    == 0){
			P2X_read[iss]  = p2x_mb_sp; 		}
		else if (strcmp( gv.SS_list[iss], "mt_W00")    == 0){
			P2X_read[iss]  = p2x_mp_mt; 		}
		else if (strcmp( gv.SS_list[iss], "ilmm_W14")  == 0){
			P2X_read[iss]  = p2x_mb_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "ilmmn_W14") == 0){
			P2X_read[iss]  = p2x_mpe_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "amp_G16")   == 0){
			P2X_read[iss]  = p2x_mb_amp; 		}
		else if (strcmp( gv.SS_list[iss], "dio_G16")   == 0){
			P2X_read[iss]  = p2x_mb_dio; 		}
		else if (strcmp( gv.SS_list[iss], "aug_G16")   == 0){
			P2X_read[iss]  = p2x_mb_aug; 		}
		else if (strcmp( gv.SS_list[iss], "abc_H11")   == 0){
			P2X_read[iss]  = p2x_mb_abc; 		}
		else if (strcmp( gv.SS_list[iss], "ta_EF21")    == 0){
			P2X_read[iss]  = p2x_um_ta; 		}
		else if (strcmp( gv.SS_list[iss], "oamp_D12")  == 0){
			P2X_read[iss]  = p2x_mb_oamp; 		}
		else if (strcmp( gv.SS_list[iss], "DEW_S24") == 0){
			P2X_read[iss]  = p2x_DEW; 		}
		else if (strcmp( gv.SS_list[iss], "cpx_W24")   == 0){
			P2X_read[iss]  = p2x_ig_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "cpx_T21")   == 0){
			P2X_read[iss]  = p2x_igd_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			P2X_read[iss]  = p2x_ig_fper; 		}
		else if (strcmp( gv.SS_list[iss], "lct_W24")   == 0){
			P2X_read[iss]  = p2x_igad_lct; 		}
		else if (strcmp( gv.SS_list[iss], "mel_W24")   == 0){
			P2X_read[iss]  = p2x_igad_mel; 		}
		else if (strcmp( gv.SS_list[iss], "nph_W24")   == 0){
			P2X_read[iss]  = p2x_igad_nph; 		}
		else if (strcmp( gv.SS_list[iss], "kals_W24")  == 0){
			P2X_read[iss]  = p2x_igad_kals; 		}
		else if (strcmp( gv.SS_list[iss], "br_E13")    == 0){
			P2X_read[iss]  = p2x_um_br; 		}
		else if (strcmp( gv.SS_list[iss], "ch_EF21")    == 0){
			P2X_read[iss]  = p2x_um_ch; 		}
		else if (strcmp( gv.SS_list[iss], "atg_EF21")   == 0){
			P2X_read[iss]  = p2x_um_atg; 		}
		else if (strcmp( gv.SS_list[iss], "spi_W02")   == 0){
			P2X_read[iss]  = p2x_um_spi; 		}
		else if (strcmp( gv.SS_list[iss], "po_E10")    == 0){
			P2X_read[iss]  = p2x_um_po; 		}
		else if (strcmp( gv.SS_list[iss], "anth_D07")  == 0){
			P2X_read[iss]  = p2x_um_anth; 		}
		else if (strcmp( gv.SS_list[iss], "occm_F11")  == 0){
			P2X_read[iss]  = p2x_mpe_occm; 		}
		else if (strcmp( gv.SS_list[iss], "carp_W14")  == 0){
			P2X_read[iss]  = p2x_mpe_carp; 		}
		else if (strcmp( gv.SS_list[iss], "plc_B05")   == 0){
			P2X_read[iss]  = p2x_mpe_plc; 		}
		else if (strcmp( gv.SS_list[iss], "scp_K04")   == 0){
			P2X_read[iss]  = p2x_mpe_scp; 		}
		else if (strcmp( gv.SS_list[iss], "liq_H26") == 0){
			P2X_read[iss]  = p2x_igaw_liq;	}
		else if (strcmp( gv.SS_list[iss], "liq_W24d") == 0){
			P2X_read[iss]  = p2x_igad_liq;	}
		else if (strcmp( gv.SS_list[iss], "bi_H26") == 0){
			P2X_read[iss]  = p2x_ig_bi;	}
		else if (strcmp( gv.SS_list[iss], "amp_H26") == 0){
			P2X_read[iss]  = p2x_ig_amp;	}
		else if (strcmp( gv.SS_list[iss], "fl_H26") == 0){
			P2X_read[iss]  = p2x_ig_fl;	}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_P2X_init(	                P2X_type 			*P2X_read,
									global_variable 	 gv				){

	if (gv.EM_database == 0){				// metapelite database //
		TC_mp_P2X_init(			            P2X_read,
											gv							);
	}
	if (gv.EM_database == 1){				// metabasite database //
		TC_mb_P2X_init(			            P2X_read,
											gv							);
	}
	if (gv.EM_database == 11){				// metabasite database //
		TC_mb_ext_P2X_init(			            P2X_read,
											gv							);
	}
	else if (gv.EM_database == 2){			// igneous database //
		TC_ig_P2X_init(			            P2X_read,
											gv							);
	}
	else if (gv.EM_database == 10){			// igneous alkaline wet database //
		TC_igaw_P2X_init(			            P2X_read,
											gv							);
	}
	else if (gv.EM_database == 22){		// igneous dry database //
		TC_igd_P2X_init(			        P2X_read,
											gv							);
	}
	else if (gv.EM_database == 3){			// igneous database //
		TC_igad_P2X_init(			        P2X_read,
											gv							);
	}
	else if (gv.EM_database == 4){			// ultramafic database //
		TC_um_P2X_init(			            P2X_read,
											gv							);
	}
	else if (gv.EM_database == 5){			// ultramafic database //
		TC_um_ext_P2X_init(			        P2X_read,
											gv							);
	}
	else if (gv.EM_database == 6){
		TC_mtl_P2X_init(			        P2X_read,
											gv							);
	}
	else if (gv.EM_database == 7){			// metapelite ext database //
		TC_mpe_P2X_init(			        P2X_read,
											gv							);
	}
	else if (gv.EM_database == 8){			// all database //
		TC_all_P2X_init(			        P2X_read,
											gv							);
	}
}

/* ==================================================================================== */
/*                           SECTION TO CREATE POINTER ARRAY OF FUNCTION                */
/* ==================================================================================== */

/**
	associate the array of pointer with the right solution phase
*/
void TC_ig_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "bi")  == 0 ){
			SS_objective[iss]  = obj_ig_bi; 		}
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			SS_objective[iss]  = obj_ig_fper; 		}
		else if (strcmp( gv.SS_list[iss], "cd")  == 0){
			SS_objective[iss]  = obj_ig_cd; 		}
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			SS_objective[iss]  = obj_ig_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "ep")  == 0){
			SS_objective[iss]  = obj_ig_ep; 		}
		else if (strcmp( gv.SS_list[iss], "fl")  == 0){
			SS_objective[iss]  = obj_ig_fl; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			SS_objective[iss]  = obj_ig_g; 		}
		else if (strcmp( gv.SS_list[iss], "amp")  == 0){
			SS_objective[iss]  = obj_ig_amp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			SS_objective[iss]  = obj_ig_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			SS_objective[iss]  = obj_ig_liq; 		}
		else if (strcmp( gv.SS_list[iss], "mu")  == 0){
			SS_objective[iss]  = obj_ig_mu; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			SS_objective[iss]  = obj_ig_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			SS_objective[iss]  = obj_ig_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			SS_objective[iss]  = obj_ig_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			SS_objective[iss]  = obj_ig_spl; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			SS_objective[iss]  = obj_ig_chl; 		}
		else if (strcmp( gv.SS_list[iss], "DEW") == 0){
			SS_objective[iss]  = obj_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_igaw_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "bi")  == 0 ){
			SS_objective[iss]  = obj_ig_bi; 		}
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			SS_objective[iss]  = obj_ig_fper; 		}
		else if (strcmp( gv.SS_list[iss], "cd")  == 0){
			SS_objective[iss]  = obj_ig_cd; 		}
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			SS_objective[iss]  = obj_ig_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "ep")  == 0){
			SS_objective[iss]  = obj_ig_ep; 		}
		else if (strcmp( gv.SS_list[iss], "fl")  == 0){
			SS_objective[iss]  = obj_ig_fl; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			SS_objective[iss]  = obj_ig_g; 		}
		else if (strcmp( gv.SS_list[iss], "amp")  == 0){
			SS_objective[iss]  = obj_ig_amp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			SS_objective[iss]  = obj_ig_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			SS_objective[iss]  = obj_igaw_liq; 		}
		else if (strcmp( gv.SS_list[iss], "mu")  == 0){
			SS_objective[iss]  = obj_ig_mu; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			SS_objective[iss]  = obj_ig_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			SS_objective[iss]  = obj_ig_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			SS_objective[iss]  = obj_ig_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			SS_objective[iss]  = obj_ig_spl; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			SS_objective[iss]  = obj_ig_chl; 		}
		else if (strcmp( gv.SS_list[iss], "nph") == 0){
			SS_objective[iss]  = obj_igad_nph;	}
		else if (strcmp( gv.SS_list[iss], "lct") == 0){
			SS_objective[iss]  = obj_igad_lct;	}
		else if (strcmp( gv.SS_list[iss], "kals") == 0){
			SS_objective[iss]  = obj_igad_kals;	}
		else if (strcmp( gv.SS_list[iss], "mel") == 0){
			SS_objective[iss]  = obj_igad_mel;	}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_igd_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if (strcmp( gv.SS_list[iss], "cpx") == 0){
			SS_objective[iss]  = obj_igd_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			SS_objective[iss]  = obj_igd_g; 		}
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			SS_objective[iss]  = obj_igd_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			SS_objective[iss]  = obj_igd_liq; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			SS_objective[iss]  = obj_igd_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			SS_objective[iss]  = obj_igd_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			SS_objective[iss]  = obj_igd_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			SS_objective[iss]  = obj_igd_spl; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
	};			
}

void TC_igad_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if (strcmp( gv.SS_list[iss], "cpx") == 0){
			SS_objective[iss]  = obj_igad_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			SS_objective[iss]  = obj_igad_g; 		}
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			SS_objective[iss]  = obj_igad_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			SS_objective[iss]  = obj_igad_liq; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			SS_objective[iss]  = obj_igad_ol; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			SS_objective[iss]  = obj_igad_opx; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			SS_objective[iss]  = obj_igad_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			SS_objective[iss]  = obj_igad_spl; 		}
		else if (strcmp( gv.SS_list[iss], "nph")  == 0){
			SS_objective[iss]  = obj_igad_nph; 	}
		else if (strcmp( gv.SS_list[iss], "lct") == 0){
			SS_objective[iss]  = obj_igad_lct; 		}
		else if (strcmp( gv.SS_list[iss], "kals") == 0){
			SS_objective[iss]  = obj_igad_kals; 	}
		else if (strcmp( gv.SS_list[iss], "mel") == 0){
			SS_objective[iss]  = obj_igad_mel; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
	};			
}

void TC_mp_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "liq")   == 0 ){
			SS_objective[iss]  = obj_mp_liq; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			SS_objective[iss]  = obj_mp_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "bi")    == 0){
			SS_objective[iss]  = obj_mp_bi; 		}
		else if (strcmp( gv.SS_list[iss], "g")     == 0){
			SS_objective[iss]  = obj_mp_g; 			}
		else if (strcmp( gv.SS_list[iss], "ep")    == 0){
			SS_objective[iss]  = obj_mp_ep; 		}
		else if (strcmp( gv.SS_list[iss], "ma")    == 0){
			SS_objective[iss]  = obj_mp_ma; 		}
		else if (strcmp( gv.SS_list[iss], "mu")    == 0){
			SS_objective[iss]  = obj_mp_mu; 		}
		else if (strcmp( gv.SS_list[iss], "opx")   == 0){
			SS_objective[iss]  = obj_mp_opx; 		}
		else if (strcmp( gv.SS_list[iss], "sa")    == 0){
			SS_objective[iss]  = obj_mp_sa; 		}
		else if (strcmp( gv.SS_list[iss], "cd")    == 0){
			SS_objective[iss]  = obj_mp_cd; 		}
		else if (strcmp( gv.SS_list[iss], "st")    == 0){
			SS_objective[iss]  = obj_mp_st; 		}
		else if (strcmp( gv.SS_list[iss], "chl")   == 0){
			SS_objective[iss]  = obj_mp_chl; 		}
		else if (strcmp( gv.SS_list[iss], "ctd")   == 0){
			SS_objective[iss]  = obj_mp_ctd; 		}
		else if (strcmp( gv.SS_list[iss], "sp")    == 0){
			SS_objective[iss]  = obj_mp_sp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm")   == 0){
			SS_objective[iss]  = obj_mp_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilmm")   == 0){
			SS_objective[iss]  = obj_mp_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "mt")    == 0){
			SS_objective[iss]  = obj_mp_mt; 		}
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			SS_objective[iss]  = obj_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_mb_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

      if (strcmp( gv.SS_list[iss], "liq")  == 0){
         SS_objective[iss]  = obj_mb_liq;      }
      else if (strcmp( gv.SS_list[iss], "amp")  == 0){
         SS_objective[iss]  = obj_mb_amp;      }
      else if (strcmp( gv.SS_list[iss], "aug")  == 0){
         SS_objective[iss]  = obj_mb_aug;      }
      else if (strcmp( gv.SS_list[iss], "dio")  == 0){
         SS_objective[iss]  = obj_mb_dio;      }
      else if (strcmp( gv.SS_list[iss], "opx")  == 0){
         SS_objective[iss]  = obj_mb_opx;      }
      else if (strcmp( gv.SS_list[iss], "g")  == 0){
         SS_objective[iss]  = obj_mb_g;      }
      else if (strcmp( gv.SS_list[iss], "ol")  == 0){
         SS_objective[iss]  = obj_mb_ol;      }
      else if (strcmp( gv.SS_list[iss], "fsp")  == 0){
         SS_objective[iss]  = obj_mb_fsp;      }
      else if (strcmp( gv.SS_list[iss], "abc")  == 0){
         SS_objective[iss]  = obj_mb_abc;      }
      else if (strcmp( gv.SS_list[iss], "k4tr")  == 0){
         SS_objective[iss]  = obj_mb_k4tr;      }
      else if (strcmp( gv.SS_list[iss], "sp")  == 0){
         SS_objective[iss]  = obj_mb_sp;      }
      else if (strcmp( gv.SS_list[iss], "spl")  == 0){
         SS_objective[iss]  = obj_mb_spl;      }
      else if (strcmp( gv.SS_list[iss], "ilm")  == 0){
         SS_objective[iss]  = obj_mb_ilm;      }
      else if (strcmp( gv.SS_list[iss], "ilmm")  == 0){
         SS_objective[iss]  = obj_mb_ilmm;      }
      else if (strcmp( gv.SS_list[iss], "ep")  == 0){
         SS_objective[iss]  = obj_mb_ep;      }
      else if (strcmp( gv.SS_list[iss], "bi")  == 0){
         SS_objective[iss]  = obj_mb_bi;      }
      else if (strcmp( gv.SS_list[iss], "mu")  == 0){
         SS_objective[iss]  = obj_mb_mu;      }
      else if (strcmp( gv.SS_list[iss], "chl")  == 0){
         SS_objective[iss]  = obj_mb_chl;      }
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			SS_objective[iss]  = obj_DEW;      }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_mb_ext_objective_init_function(	obj_type 			*SS_objective,
									    global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

      if (strcmp( gv.SS_list[iss], "liq")  == 0){
         SS_objective[iss]  = obj_mb_liq;      }
      else if (strcmp( gv.SS_list[iss], "amp")  == 0){
         SS_objective[iss]  = obj_mb_amp;      }
      else if (strcmp( gv.SS_list[iss], "aug")  == 0){
         SS_objective[iss]  = obj_mb_aug;      }
      else if (strcmp( gv.SS_list[iss], "dio")  == 0){
         SS_objective[iss]  = obj_mb_dio;      }
      else if (strcmp( gv.SS_list[iss], "opx")  == 0){
         SS_objective[iss]  = obj_mb_opx;      }
      else if (strcmp( gv.SS_list[iss], "g")  == 0){
         SS_objective[iss]  = obj_mb_g;      }
      else if (strcmp( gv.SS_list[iss], "ol")  == 0){
         SS_objective[iss]  = obj_mb_ol;      }
      else if (strcmp( gv.SS_list[iss], "fsp")  == 0){
         SS_objective[iss]  = obj_mb_fsp;      }
      else if (strcmp( gv.SS_list[iss], "abc")  == 0){
         SS_objective[iss]  = obj_mb_abc;      }
      else if (strcmp( gv.SS_list[iss], "k4tr")  == 0){
         SS_objective[iss]  = obj_mb_k4tr;      }
      else if (strcmp( gv.SS_list[iss], "sp")  == 0){
         SS_objective[iss]  = obj_mb_sp;      }
      else if (strcmp( gv.SS_list[iss], "spl")  == 0){
         SS_objective[iss]  = obj_mb_spl;      }
      else if (strcmp( gv.SS_list[iss], "ilm")  == 0){
         SS_objective[iss]  = obj_mb_ilm;      }
      else if (strcmp( gv.SS_list[iss], "ilmm")  == 0){
         SS_objective[iss]  = obj_mb_ilmm;      }
      else if (strcmp( gv.SS_list[iss], "ep")  == 0){
         SS_objective[iss]  = obj_mb_ep;      }
      else if (strcmp( gv.SS_list[iss], "bi")  == 0){
         SS_objective[iss]  = obj_mb_bi;      }
      else if (strcmp( gv.SS_list[iss], "mu")  == 0){
         SS_objective[iss]  = obj_mb_mu;      }
      else if (strcmp( gv.SS_list[iss], "chl")  == 0){
         SS_objective[iss]  = obj_mb_chl;      }
      else if (strcmp( gv.SS_list[iss], "oamp")  == 0){
         SS_objective[iss]  = obj_mb_oamp;      }
      else if (strcmp( gv.SS_list[iss], "ta")  == 0){
         SS_objective[iss]  = obj_mb_ta;      }
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			SS_objective[iss]  = obj_DEW;      }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_um_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "fl")  == 0 ){
			SS_objective[iss]  = obj_um_fluid; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			SS_objective[iss]  = obj_um_ol; 		}
		else if (strcmp( gv.SS_list[iss], "br") == 0){
			SS_objective[iss]  = obj_um_br; 		}
		else if (strcmp( gv.SS_list[iss], "ch")  == 0){
			SS_objective[iss]  = obj_um_ch; 		}
		else if (strcmp( gv.SS_list[iss], "atg")  == 0){
			SS_objective[iss]  = obj_um_atg; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			SS_objective[iss]  = obj_um_g; 		}
		else if (strcmp( gv.SS_list[iss], "ta")  == 0){
			SS_objective[iss]  = obj_um_ta; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			SS_objective[iss]  = obj_um_chl; 		}
		else if (strcmp( gv.SS_list[iss], "anth") == 0){
			SS_objective[iss]  = obj_um_anth; 		}
		else if (strcmp( gv.SS_list[iss], "spi")  == 0){
			SS_objective[iss]  = obj_um_spi; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			SS_objective[iss]  = obj_um_opx; 		}
		else if (strcmp( gv.SS_list[iss], "po") == 0){
			SS_objective[iss]  = obj_um_po; 		}
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			SS_objective[iss]  = obj_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_um_ext_objective_init_function(	obj_type 			*SS_objective,
									    global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "fl")  == 0 ){
			SS_objective[iss]  = obj_um_fluid; 		}
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			SS_objective[iss]  = obj_um_ol; 		}
		else if (strcmp( gv.SS_list[iss], "br") == 0){
			SS_objective[iss]  = obj_um_br; 		}
		else if (strcmp( gv.SS_list[iss], "ch")  == 0){
			SS_objective[iss]  = obj_um_ch; 		}
		else if (strcmp( gv.SS_list[iss], "atg")  == 0){
			SS_objective[iss]  = obj_um_atg; 		}
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			SS_objective[iss]  = obj_um_g; 		}
		else if (strcmp( gv.SS_list[iss], "ta")  == 0){
			SS_objective[iss]  = obj_um_ta; 		}
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			SS_objective[iss]  = obj_um_chl; 		}
		else if (strcmp( gv.SS_list[iss], "anth") == 0){
			SS_objective[iss]  = obj_um_anth; 		}
		else if (strcmp( gv.SS_list[iss], "spi")  == 0){
			SS_objective[iss]  = obj_um_spi; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			SS_objective[iss]  = obj_um_opx; 		}
		else if (strcmp( gv.SS_list[iss], "po") == 0){
			SS_objective[iss]  = obj_um_po; 		}
		else if (strcmp( gv.SS_list[iss], "pl4tr")  == 0){
			SS_objective[iss]  = obj_ume_pl4tr; 		}
		else if (strcmp( gv.SS_list[iss], "amp") == 0){
			SS_objective[iss]  = obj_ume_amp; 		}
		else if (strcmp( gv.SS_list[iss], "aug") == 0){
			SS_objective[iss]  = obj_ume_aug; 		}
        else if (strcmp( gv.SS_list[iss], "spl") == 0){
			SS_objective[iss]  = obj_ume_spl; 		}
		else if (strcmp( gv.SS_list[iss], "flc")   == 0){
			SS_objective[iss]  = obj_mpe_fl; 		}
		else if (strcmp( gv.SS_list[iss], "occm")   == 0){
			SS_objective[iss]  = obj_mpe_occm; 		}
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			SS_objective[iss]  = obj_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}


void TC_mtl_objective_init_function(	obj_type 			*SS_objective,
									    global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "g")  == 0 ){
			SS_objective[iss]  = obj_mtl_g; 		}
		else if (strcmp( gv.SS_list[iss], "fp")  == 0){
			SS_objective[iss]  = obj_mtl_fp; 		}
		else if (strcmp( gv.SS_list[iss], "mpv") == 0){
			SS_objective[iss]  = obj_mtl_mpv; 		}
		else if (strcmp( gv.SS_list[iss], "cpv") == 0){
			SS_objective[iss]  = obj_mtl_cpv; 		}
		else if (strcmp( gv.SS_list[iss], "crn")  == 0){
			SS_objective[iss]  = obj_mtl_crn; 		}
		else if (strcmp( gv.SS_list[iss], "cf")  == 0){
			SS_objective[iss]  = obj_mtl_cf; 		}
		else if (strcmp( gv.SS_list[iss], "nal")   == 0){
			SS_objective[iss]  = obj_mtl_nal; 		}
		else if (strcmp( gv.SS_list[iss], "aki")  == 0){
			SS_objective[iss]  = obj_mtl_aki; 		}
		else if (strcmp( gv.SS_list[iss], "ol") == 0){
			SS_objective[iss]  = obj_mtl_ol; 		}
		else if (strcmp( gv.SS_list[iss], "wad") == 0){
			SS_objective[iss]  = obj_mtl_wad; 		}
		else if (strcmp( gv.SS_list[iss], "ring")  == 0){
			SS_objective[iss]  = obj_mtl_ring; 		}
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			SS_objective[iss]  = obj_mtl_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			SS_objective[iss]  = obj_mtl_opx; 		}
		else if (strcmp( gv.SS_list[iss], "hpx")  == 0){
			SS_objective[iss]  = obj_mtl_hpx; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
	};			
}


void TC_mpe_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "liq")   == 0 ){
			SS_objective[iss]  = obj_mpe_liq; 		}
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			SS_objective[iss]  = obj_mpe_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "plc") == 0){
			SS_objective[iss]  = obj_mpe_plc; 		}
		else if (strcmp( gv.SS_list[iss], "scp") == 0){
			SS_objective[iss]  = obj_mpe_scp; 		}
		else if (strcmp( gv.SS_list[iss], "bi")    == 0){
			SS_objective[iss]  = obj_mpe_bi; 		}
		else if (strcmp( gv.SS_list[iss], "g")     == 0){
			SS_objective[iss]  = obj_mpe_g; 			}
		else if (strcmp( gv.SS_list[iss], "ep")    == 0){
			SS_objective[iss]  = obj_mpe_ep; 		}
		else if (strcmp( gv.SS_list[iss], "ma")    == 0){
			SS_objective[iss]  = obj_mpe_ma; 		}
		else if (strcmp( gv.SS_list[iss], "mu")    == 0){
			SS_objective[iss]  = obj_mpe_mu; 		}
		else if (strcmp( gv.SS_list[iss], "opx")   == 0){
			SS_objective[iss]  = obj_mpe_opx; 		}
		else if (strcmp( gv.SS_list[iss], "sa")    == 0){
			SS_objective[iss]  = obj_mpe_sa; 		}
		else if (strcmp( gv.SS_list[iss], "cd")    == 0){
			SS_objective[iss]  = obj_mpe_cd; 		}
		else if (strcmp( gv.SS_list[iss], "st")    == 0){
			SS_objective[iss]  = obj_mpe_st; 		}
		else if (strcmp( gv.SS_list[iss], "chl")   == 0){
			SS_objective[iss]  = obj_mpe_chl; 		}
		else if (strcmp( gv.SS_list[iss], "ctd")   == 0){
			SS_objective[iss]  = obj_mpe_ctd; 		}
		else if (strcmp( gv.SS_list[iss], "sp")    == 0){
			SS_objective[iss]  = obj_mpe_sp; 		}
		else if (strcmp( gv.SS_list[iss], "ilm")   == 0){
			SS_objective[iss]  = obj_mpe_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilmm")   == 0){
			SS_objective[iss]  = obj_mpe_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "mt")    == 0){
			SS_objective[iss]  = obj_mpe_mt; 		}
		else if (strcmp( gv.SS_list[iss], "fl")   == 0){
			SS_objective[iss]  = obj_mpe_fl; 		}
		else if (strcmp( gv.SS_list[iss], "occm")   == 0){
			SS_objective[iss]  = obj_mpe_occm; 		}
		else if (strcmp( gv.SS_list[iss], "aug")    == 0){
			SS_objective[iss]  = obj_mpe_aug; 		}
		else if (strcmp( gv.SS_list[iss], "dio")   == 0){
			SS_objective[iss]  = obj_mpe_dio; 		}
		else if (strcmp( gv.SS_list[iss], "amp")   == 0){
			SS_objective[iss]  = obj_mpe_amp; 		}
		else if (strcmp( gv.SS_list[iss], "po")    == 0){
			SS_objective[iss]  = obj_mpe_po; 		}
		else if (strcmp( gv.SS_list[iss], "oamp")    == 0){
			SS_objective[iss]  = obj_mb_oamp; 		}
        else if (strcmp( gv.SS_list[iss], "carp")    == 0){
            SS_objective[iss]  = obj_mpe_carp; 		}
        else if (strcmp( gv.SS_list[iss], "DEW")    == 0){
            SS_objective[iss]  = obj_DEW; 		}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}	
	};			
}

void TC_all_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){

	for (int iss = 0; iss < gv.len_ss; iss++){

		/* liq (4 citation variants) */
		if      (strcmp( gv.SS_list[iss], "liq_S26") == 0 ){
			SS_objective[iss]  = obj_igd_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_G16")  == 0 ){
			SS_objective[iss]  = obj_mb_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_W14")  == 0 ){
			SS_objective[iss]  = obj_mpe_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_G25w") == 0 ){
			SS_objective[iss]  = obj_ig_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liqmn_R27") == 0 ){
			SS_objective[iss]  = obj_igmn_liq; 		}

		/* fsp (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "fsp_H22")   == 0 ){
			SS_objective[iss]  = obj_mpe_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "fsp_H22op") == 0 ){
			SS_objective[iss]  = obj_igd_fsp; 		}

		/* g (4 citation variants) */
		else if (strcmp( gv.SS_list[iss], "g_W24") == 0 ){
			SS_objective[iss]  = obj_ig_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_W14") == 0 ){
			SS_objective[iss]  = obj_mpe_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_H18") == 0 ){
			SS_objective[iss]  = obj_um_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_T21") == 0 ){
			SS_objective[iss]  = obj_igd_g; 		}

		/* opx (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "opx_W24") == 0 ){
			SS_objective[iss]  = obj_ig_opx; 		}
		else if (strcmp( gv.SS_list[iss], "opx_W14") == 0 ){
			SS_objective[iss]  = obj_mpe_opx; 		}
		else if (strcmp( gv.SS_list[iss], "opx_T21") == 0 ){
			SS_objective[iss]  = obj_igd_opx; 		}

		/* ol (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "ol_H18") == 0 ){
			SS_objective[iss]  = obj_igad_ol; 		}
		else if (strcmp( gv.SS_list[iss], "ol_H11") == 0 ){
			SS_objective[iss]  = obj_mb_ol; 		}

		/* ilm (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "ilm_W24") == 0 ){
			SS_objective[iss]  = obj_ig_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilm_W00") == 0 ){
			SS_objective[iss]  = obj_mb_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilm_T21") == 0 ){
			SS_objective[iss]  = obj_igd_ilm; 		}

		/* spl (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "spl_T21") == 0 ){
			SS_objective[iss]  = obj_ume_spl; 		}
		else if (strcmp( gv.SS_list[iss], "spl_W02") == 0 ){
			SS_objective[iss]  = obj_mb_spl; 		}

		/* bi (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "bi_G25") == 0 ){
			SS_objective[iss]  = obj_ig_bi; 		}
		else if (strcmp( gv.SS_list[iss], "bi_W14") == 0 ){
			SS_objective[iss]  = obj_mpe_bi; 		}

		/* cd (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "cd_G25") == 0 ){
			SS_objective[iss]  = obj_ig_cd; 		}
		else if (strcmp( gv.SS_list[iss], "cd_W14") == 0 ){
			SS_objective[iss]  = obj_mpe_cd; 		}

		/* fl (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "fl_G25")  == 0 ){
			SS_objective[iss]  = obj_ig_fl; 		}
		else if (strcmp( gv.SS_list[iss], "fl_EF21") == 0 ){
			SS_objective[iss]  = obj_um_fluid; 		}
		else if (strcmp( gv.SS_list[iss], "fl_H03")  == 0 ){
			SS_objective[iss]  = obj_mpe_fl; 		}

		/* non-collision tokens */
		else if (strcmp( gv.SS_list[iss], "ep_H11")    == 0){
			SS_objective[iss]  = obj_mpe_ep; 		}
		else if (strcmp( gv.SS_list[iss], "ma_W14")    == 0){
			SS_objective[iss]  = obj_mpe_ma; 		}
		else if (strcmp( gv.SS_list[iss], "mu_W14")    == 0){
			SS_objective[iss]  = obj_mpe_mu; 		}
		else if (strcmp( gv.SS_list[iss], "sa_W14")    == 0){
			SS_objective[iss]  = obj_mpe_sa; 		}
		else if (strcmp( gv.SS_list[iss], "st_W14")    == 0){
			SS_objective[iss]  = obj_mpe_st; 		}
		else if (strcmp( gv.SS_list[iss], "chl_W14")   == 0){
			SS_objective[iss]  = obj_mpe_chl; 		}
		else if (strcmp( gv.SS_list[iss], "ctd_W14")   == 0){
			SS_objective[iss]  = obj_mpe_ctd; 		}
		else if (strcmp( gv.SS_list[iss], "sp_W02")    == 0){
			SS_objective[iss]  = obj_mb_sp; 		}
		else if (strcmp( gv.SS_list[iss], "mt_W00")    == 0){
			SS_objective[iss]  = obj_mp_mt; 		}
		else if (strcmp( gv.SS_list[iss], "ilmm_W14")  == 0){
			SS_objective[iss]  = obj_mb_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "ilmmn_W14") == 0){
			SS_objective[iss]  = obj_mpe_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "amp_G16")   == 0){
			SS_objective[iss]  = obj_mb_amp; 		}
		else if (strcmp( gv.SS_list[iss], "dio_G16")   == 0){
			SS_objective[iss]  = obj_mb_dio; 		}
		else if (strcmp( gv.SS_list[iss], "aug_G16")   == 0){
			SS_objective[iss]  = obj_mb_aug; 		}
		else if (strcmp( gv.SS_list[iss], "abc_H11")   == 0){
			SS_objective[iss]  = obj_mb_abc; 		}
		else if (strcmp( gv.SS_list[iss], "ta_EF21")    == 0){
			SS_objective[iss]  = obj_um_ta; 		}
		else if (strcmp( gv.SS_list[iss], "oamp_D12")  == 0){
			SS_objective[iss]  = obj_mb_oamp; 		}
		else if (strcmp( gv.SS_list[iss], "DEW_S24") == 0){
			SS_objective[iss]  = obj_DEW; 		}
		else if (strcmp( gv.SS_list[iss], "cpx_W24")   == 0){
			SS_objective[iss]  = obj_ig_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "cpx_T21")   == 0){
			SS_objective[iss]  = obj_igd_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			SS_objective[iss]  = obj_ig_fper; 		}
		else if (strcmp( gv.SS_list[iss], "lct_W24")   == 0){
			SS_objective[iss]  = obj_igad_lct; 		}
		else if (strcmp( gv.SS_list[iss], "mel_W24")   == 0){
			SS_objective[iss]  = obj_igad_mel; 		}
		else if (strcmp( gv.SS_list[iss], "nph_W24")   == 0){
			SS_objective[iss]  = obj_igad_nph; 		}
		else if (strcmp( gv.SS_list[iss], "kals_W24")  == 0){
			SS_objective[iss]  = obj_igad_kals; 		}
		else if (strcmp( gv.SS_list[iss], "br_E13")    == 0){
			SS_objective[iss]  = obj_um_br; 		}
		else if (strcmp( gv.SS_list[iss], "ch_EF21")    == 0){
			SS_objective[iss]  = obj_um_ch; 		}
		else if (strcmp( gv.SS_list[iss], "atg_EF21")   == 0){
			SS_objective[iss]  = obj_um_atg; 		}
		else if (strcmp( gv.SS_list[iss], "spi_W02")   == 0){
			SS_objective[iss]  = obj_um_spi; 		}
		else if (strcmp( gv.SS_list[iss], "po_E10")    == 0){
			SS_objective[iss]  = obj_um_po; 		}
		else if (strcmp( gv.SS_list[iss], "anth_D07")  == 0){
			SS_objective[iss]  = obj_um_anth; 		}
		else if (strcmp( gv.SS_list[iss], "occm_F11")  == 0){
			SS_objective[iss]  = obj_mpe_occm; 		}
		else if (strcmp( gv.SS_list[iss], "carp_W14")  == 0){
			SS_objective[iss]  = obj_mpe_carp; 		}
		else if (strcmp( gv.SS_list[iss], "plc_B05")   == 0){
			SS_objective[iss]  = obj_mpe_plc; 		}
		else if (strcmp( gv.SS_list[iss], "scp_K04")   == 0){
			SS_objective[iss]  = obj_mpe_scp; 		}
		else if (strcmp( gv.SS_list[iss], "liq_H26") == 0){
			SS_objective[iss]  = obj_igaw_liq;	}
		else if (strcmp( gv.SS_list[iss], "liq_W24d") == 0){
			SS_objective[iss]  = obj_igad_liq;	}
		else if (strcmp( gv.SS_list[iss], "bi_H26") == 0){
			SS_objective[iss]  = obj_ig_bi;	}
		else if (strcmp( gv.SS_list[iss], "amp_H26") == 0){
			SS_objective[iss]  = obj_ig_amp;	}
		else if (strcmp( gv.SS_list[iss], "fl_H26") == 0){
			SS_objective[iss]  = obj_ig_fl;	}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_SS_objective_init_function(	obj_type 			*SS_objective,
									global_variable 	 gv				){

	if (gv.EM_database == 0){				// metapelite database //
		TC_mp_objective_init_function(			SS_objective,
												gv							);
	}
	if (gv.EM_database == 1){				// metabasite database //
		TC_mb_objective_init_function(			SS_objective,
												gv							);
	}
	if (gv.EM_database == 11){				// metabasite database //
		TC_mb_ext_objective_init_function(		SS_objective,
												gv							);
	}
	else if (gv.EM_database == 2){			// igneous database //
		TC_ig_objective_init_function(			SS_objective,
												gv							);
	}
	else if (gv.EM_database == 10){			// igneous alkaline wet database //
		TC_igaw_objective_init_function(			SS_objective,
												gv							);
	}
	else if (gv.EM_database == 22){		// igneous dry database //
		TC_igd_objective_init_function(		SS_objective,
												gv							);
	}
	else if (gv.EM_database == 3){			// igneous alkali dry database //
		TC_igad_objective_init_function(		SS_objective,
												gv							);
	}
	else if (gv.EM_database == 4){			// ultramafic database //
		TC_um_objective_init_function(			SS_objective,
												gv							);
	}
	else if (gv.EM_database == 5){			// ultramafic database //
		TC_um_ext_objective_init_function(		SS_objective,
												gv							);
	}
	else if (gv.EM_database == 6){			// ultramafic database //
		TC_mtl_objective_init_function(		    SS_objective,
												gv							);
	}
    else if (gv.EM_database == 7){			// ultramafic database //
		TC_mpe_objective_init_function(		    SS_objective,
												gv							);
	}
	else if (gv.EM_database == 8){			// all database //
		TC_all_objective_init_function(		    SS_objective,
												gv							);
	}
}


void TC_mp_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "liq")   == 0 ){
			PC_read[iss]  = obj_mp_liq; 		        }
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			PC_read[iss]  = obj_mp_fsp; 		        }
		else if (strcmp( gv.SS_list[iss], "bi")    == 0){
			PC_read[iss]  = obj_mp_bi; 		            }
		else if (strcmp( gv.SS_list[iss], "g")     == 0){
			PC_read[iss]  = obj_mp_g; 			        }
		else if (strcmp( gv.SS_list[iss], "ep")    == 0){
			PC_read[iss]  = obj_mp_ep; 		            }
		else if (strcmp( gv.SS_list[iss], "ma")    == 0){
			PC_read[iss]  = obj_mp_ma; 		            }
		else if (strcmp( gv.SS_list[iss], "mu")    == 0){
			PC_read[iss]  = obj_mp_mu; 		            }
		else if (strcmp( gv.SS_list[iss], "opx")   == 0){
			PC_read[iss]  = obj_mp_opx; 		        }
		else if (strcmp( gv.SS_list[iss], "sa")    == 0){
			PC_read[iss]  = obj_mp_sa; 		            }
		else if (strcmp( gv.SS_list[iss], "cd")    == 0){
			PC_read[iss]  = obj_mp_cd; 		            }
		else if (strcmp( gv.SS_list[iss], "st")    == 0){
			PC_read[iss]  = obj_mp_st; 		            }
		else if (strcmp( gv.SS_list[iss], "chl")   == 0){
			PC_read[iss]  = obj_mp_chl; 		        }
		else if (strcmp( gv.SS_list[iss], "ctd")   == 0){
			PC_read[iss]  = obj_mp_ctd; 		        }
		else if (strcmp( gv.SS_list[iss], "sp")    == 0){
			PC_read[iss]  = obj_mp_sp; 		            }
		else if (strcmp( gv.SS_list[iss], "ilm")   == 0){
			PC_read[iss]  = obj_mp_ilm; 		        }
		else if (strcmp( gv.SS_list[iss], "ilmm")   == 0){
			PC_read[iss]  = obj_mp_ilmm; 		        }
		else if (strcmp( gv.SS_list[iss], "mt")    == 0){
			PC_read[iss]  = obj_mp_mt; 		            }
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			PC_read[iss]  = obj_DEW; 		            }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}

void TC_mb_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

      if (strcmp( gv.SS_list[iss], "liq")  == 0){
         PC_read[iss]  = obj_mb_liq;                }
      else if (strcmp( gv.SS_list[iss], "amp")  == 0){
         PC_read[iss]  = obj_mb_amp;                 }
      else if (strcmp( gv.SS_list[iss], "aug")  == 0){
         PC_read[iss]  = obj_mb_aug;                }
      else if (strcmp( gv.SS_list[iss], "dio")  == 0){
         PC_read[iss]  = obj_mb_dio;                }
      else if (strcmp( gv.SS_list[iss], "opx")  == 0){
         PC_read[iss]  = obj_mb_opx;                }
      else if (strcmp( gv.SS_list[iss], "g")  == 0){
         PC_read[iss]  = obj_mb_g;                  }
      else if (strcmp( gv.SS_list[iss], "ol")  == 0){
         PC_read[iss]  = obj_mb_ol;                 }
      else if (strcmp( gv.SS_list[iss], "fsp")  == 0){
         PC_read[iss]  = obj_mb_fsp;                }
      else if (strcmp( gv.SS_list[iss], "abc")  == 0){
         PC_read[iss]  = obj_mb_abc;                }
      else if (strcmp( gv.SS_list[iss], "k4tr")  == 0){
         PC_read[iss]  = obj_mb_k4tr;               }
      else if (strcmp( gv.SS_list[iss], "sp")  == 0){
         PC_read[iss]  = obj_mb_sp;                 }
      else if (strcmp( gv.SS_list[iss], "spl")  == 0){
         PC_read[iss]  = obj_mb_spl;                }
      else if (strcmp( gv.SS_list[iss], "ilm")  == 0){
         PC_read[iss]  = obj_mb_ilm;                }
      else if (strcmp( gv.SS_list[iss], "ilmm")  == 0){
         PC_read[iss]  = obj_mb_ilmm;               }
      else if (strcmp( gv.SS_list[iss], "ep")  == 0){
         PC_read[iss]  = obj_mb_ep;                 }
      else if (strcmp( gv.SS_list[iss], "bi")  == 0){
         PC_read[iss]  = obj_mb_bi;                 }
      else if (strcmp( gv.SS_list[iss], "mu")  == 0){
         PC_read[iss]  = obj_mb_mu;                 }
      else if (strcmp( gv.SS_list[iss], "chl")  == 0){
         PC_read[iss]  = obj_mb_chl;                }
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			PC_read[iss]  = obj_DEW;             }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}


void TC_mb_ext_PC_init(	            PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

      if (strcmp( gv.SS_list[iss], "liq")  == 0){
         PC_read[iss]  = obj_mb_liq;                }
      else if (strcmp( gv.SS_list[iss], "amp")  == 0){
         PC_read[iss]  = obj_mb_amp;                 }
      else if (strcmp( gv.SS_list[iss], "aug")  == 0){
         PC_read[iss]  = obj_mb_aug;                }
      else if (strcmp( gv.SS_list[iss], "dio")  == 0){
         PC_read[iss]  = obj_mb_dio;                }
      else if (strcmp( gv.SS_list[iss], "opx")  == 0){
         PC_read[iss]  = obj_mb_opx;                }
      else if (strcmp( gv.SS_list[iss], "g")  == 0){
         PC_read[iss]  = obj_mb_g;                  }
      else if (strcmp( gv.SS_list[iss], "ol")  == 0){
         PC_read[iss]  = obj_mb_ol;                 }
      else if (strcmp( gv.SS_list[iss], "fsp")  == 0){
         PC_read[iss]  = obj_mb_fsp;                }
      else if (strcmp( gv.SS_list[iss], "abc")  == 0){
         PC_read[iss]  = obj_mb_abc;                }
      else if (strcmp( gv.SS_list[iss], "k4tr")  == 0){
         PC_read[iss]  = obj_mb_k4tr;               }
      else if (strcmp( gv.SS_list[iss], "sp")  == 0){
         PC_read[iss]  = obj_mb_sp;                 }
      else if (strcmp( gv.SS_list[iss], "spl")  == 0){
         PC_read[iss]  = obj_mb_spl;                }
      else if (strcmp( gv.SS_list[iss], "ilm")  == 0){
         PC_read[iss]  = obj_mb_ilm;                }
      else if (strcmp( gv.SS_list[iss], "ilmm")  == 0){
         PC_read[iss]  = obj_mb_ilmm;               }
      else if (strcmp( gv.SS_list[iss], "ep")  == 0){
         PC_read[iss]  = obj_mb_ep;                 }
      else if (strcmp( gv.SS_list[iss], "bi")  == 0){
         PC_read[iss]  = obj_mb_bi;                 }
      else if (strcmp( gv.SS_list[iss], "mu")  == 0){
         PC_read[iss]  = obj_mb_mu;                 }
      else if (strcmp( gv.SS_list[iss], "chl")  == 0){
         PC_read[iss]  = obj_mb_chl;                }
      else if (strcmp( gv.SS_list[iss], "oamp")  == 0){
         PC_read[iss]  = obj_mb_oamp;                }
      else if (strcmp( gv.SS_list[iss], "ta")  == 0){
         PC_read[iss]  = obj_mb_ta;                 }
		else if (strcmp( gv.SS_list[iss], "DEW")  == 0){
			PC_read[iss]  = obj_DEW;             }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}

void TC_ig_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "bi")  == 0 ){
			PC_read[iss]  = obj_ig_bi; 		           }
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			PC_read[iss]  = obj_ig_fper; 		       }
		else if (strcmp( gv.SS_list[iss], "cd")  == 0){
			PC_read[iss]  = obj_ig_cd; 		          }
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			PC_read[iss]  = obj_ig_cpx; 		      }
		else if (strcmp( gv.SS_list[iss], "ep")  == 0){
			PC_read[iss]  = obj_ig_ep; 		          }
		else if (strcmp( gv.SS_list[iss], "fl")  == 0){
			PC_read[iss]  = obj_ig_fl; 		          }
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			PC_read[iss]  = obj_ig_g; 		          }
		else if (strcmp( gv.SS_list[iss], "amp")  == 0){
			PC_read[iss]  = obj_ig_amp; 		          }
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			PC_read[iss]  = obj_ig_ilm; 		      }
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			PC_read[iss]  = obj_ig_liq; 		      }
		else if (strcmp( gv.SS_list[iss], "mu")  == 0){
			PC_read[iss]  = obj_ig_mu; 		          }
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			PC_read[iss]  = obj_ig_ol; 		          }
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			PC_read[iss]  = obj_ig_opx; 		      }
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			PC_read[iss]  = obj_ig_fsp; 		      }
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			PC_read[iss]  = obj_ig_spl; 		    }
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			PC_read[iss]  = obj_ig_chl; 		    }
		else if (strcmp( gv.SS_list[iss], "DEW") == 0){
			PC_read[iss]  = obj_DEW; 		    }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}

void TC_igaw_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "bi")  == 0 ){
			PC_read[iss]  = obj_ig_bi; 		           }
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			PC_read[iss]  = obj_ig_fper; 		       }
		else if (strcmp( gv.SS_list[iss], "cd")  == 0){
			PC_read[iss]  = obj_ig_cd; 		          }
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			PC_read[iss]  = obj_ig_cpx; 		      }
		else if (strcmp( gv.SS_list[iss], "ep")  == 0){
			PC_read[iss]  = obj_ig_ep; 		          }
		else if (strcmp( gv.SS_list[iss], "fl")  == 0){
			PC_read[iss]  = obj_ig_fl; 		          }
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			PC_read[iss]  = obj_ig_g; 		          }
		else if (strcmp( gv.SS_list[iss], "amp")  == 0){
			PC_read[iss]  = obj_ig_amp; 		          }
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			PC_read[iss]  = obj_ig_ilm; 		      }
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			PC_read[iss]  = obj_igaw_liq; 		      }
		else if (strcmp( gv.SS_list[iss], "mu")  == 0){
			PC_read[iss]  = obj_ig_mu; 		          }
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			PC_read[iss]  = obj_ig_ol; 		          }
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			PC_read[iss]  = obj_ig_opx; 		      }
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			PC_read[iss]  = obj_ig_fsp; 		      }
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			PC_read[iss]  = obj_ig_spl; 		    }
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			PC_read[iss]  = obj_ig_chl; 		    }
		else if (strcmp( gv.SS_list[iss], "nph") == 0){
			PC_read[iss]  = obj_igad_nph;	}
		else if (strcmp( gv.SS_list[iss], "lct") == 0){
			PC_read[iss]  = obj_igad_lct;	}
		else if (strcmp( gv.SS_list[iss], "kals") == 0){
			PC_read[iss]  = obj_igad_kals;	}
		else if (strcmp( gv.SS_list[iss], "mel") == 0){
			PC_read[iss]  = obj_igad_mel;	}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}

void TC_igd_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if (strcmp( gv.SS_list[iss], "cpx") == 0){
			PC_read[iss]  = obj_igd_cpx; 		      }
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			PC_read[iss]  = obj_igd_g; 		          }
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			PC_read[iss]  = obj_igd_ilm; 		      }
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			PC_read[iss]  = obj_igd_liq; 		      }
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			PC_read[iss]  = obj_igd_ol; 		      }
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			PC_read[iss]  = obj_igd_opx; 		      }
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			PC_read[iss]  = obj_igd_fsp; 		      }
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			PC_read[iss]  = obj_igd_spl; 		    }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
    }
}
void TC_igad_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if (strcmp( gv.SS_list[iss], "cpx") == 0){
			PC_read[iss]  = obj_igad_cpx; 		      }
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			PC_read[iss]  = obj_igad_g; 		          }
		else if (strcmp( gv.SS_list[iss], "ilm") == 0){
			PC_read[iss]  = obj_igad_ilm; 		      }
		else if (strcmp( gv.SS_list[iss], "liq") == 0){
			PC_read[iss]  = obj_igad_liq; 		      }
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			PC_read[iss]  = obj_igad_ol; 		      }
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			PC_read[iss]  = obj_igad_opx; 		      }
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			PC_read[iss]  = obj_igad_fsp; 		      }
		else if (strcmp( gv.SS_list[iss], "spl") == 0){
			PC_read[iss]  = obj_igad_spl; 		    }
		else if (strcmp( gv.SS_list[iss], "nph")  == 0){
			PC_read[iss]  = obj_igad_nph; 		      }
		else if (strcmp( gv.SS_list[iss], "lct") == 0){
			PC_read[iss]  = obj_igad_lct; 		      }
		else if (strcmp( gv.SS_list[iss], "kals") == 0){
			PC_read[iss]  = obj_igad_kals; 		      }
		else if (strcmp( gv.SS_list[iss], "mel") == 0){
			PC_read[iss]  = obj_igad_mel; 		      }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
    }
}
void TC_um_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "fl")  == 0 ){
			PC_read[iss]  = obj_um_fluid; 		    }
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			PC_read[iss]  = obj_um_ol; 		        }
		else if (strcmp( gv.SS_list[iss], "br") == 0){
			PC_read[iss]  = obj_um_br; 		        }
		else if (strcmp( gv.SS_list[iss], "ch")  == 0){
			PC_read[iss]  = obj_um_ch; 		        }
		else if (strcmp( gv.SS_list[iss], "atg")  == 0){
			PC_read[iss]  = obj_um_atg; 		    }
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			PC_read[iss]  = obj_um_g; 		        }
		else if (strcmp( gv.SS_list[iss], "ta")  == 0){
			PC_read[iss]  = obj_um_ta; 		        }
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			PC_read[iss]  = obj_um_chl; 		    }
		else if (strcmp( gv.SS_list[iss], "anth") == 0){
			PC_read[iss]  = obj_um_anth; 		    }
		else if (strcmp( gv.SS_list[iss], "spi")  == 0){
			PC_read[iss]  = obj_um_spi; 		    }
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			PC_read[iss]  = obj_um_opx; 		    }
		else if (strcmp( gv.SS_list[iss], "po") == 0){
			PC_read[iss]  = obj_um_po; 		        }
		else if (strcmp( gv.SS_list[iss], "DEW") == 0){
			PC_read[iss]  = obj_DEW; 		    }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}

void TC_um_ext_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "fl")  == 0 ){
			PC_read[iss]  = obj_um_fluid; 		    }
		else if (strcmp( gv.SS_list[iss], "ol")  == 0){
			PC_read[iss]  = obj_um_ol; 		        }
		else if (strcmp( gv.SS_list[iss], "br") == 0){
			PC_read[iss]  = obj_um_br; 		        }
		else if (strcmp( gv.SS_list[iss], "ch")  == 0){
			PC_read[iss]  = obj_um_ch; 		        }
		else if (strcmp( gv.SS_list[iss], "atg")  == 0){
			PC_read[iss]  = obj_um_atg; 		    }
		else if (strcmp( gv.SS_list[iss], "g")   == 0){
			PC_read[iss]  = obj_um_g; 		        }
		else if (strcmp( gv.SS_list[iss], "ta")  == 0){
			PC_read[iss]  = obj_um_ta; 		        }
		else if (strcmp( gv.SS_list[iss], "chl") == 0){
			PC_read[iss]  = obj_um_chl; 		    }
		else if (strcmp( gv.SS_list[iss], "anth") == 0){
			PC_read[iss]  = obj_um_anth; 		    }
		else if (strcmp( gv.SS_list[iss], "spi")  == 0){
			PC_read[iss]  = obj_um_spi; 		    }
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			PC_read[iss]  = obj_um_opx; 		    }
		else if (strcmp( gv.SS_list[iss], "po") == 0){
			PC_read[iss]  = obj_um_po; 		        }
		else if (strcmp( gv.SS_list[iss], "pl4tr")  == 0){
			PC_read[iss]  = obj_ume_pl4tr; 		    }
		else if (strcmp( gv.SS_list[iss], "amp") == 0){
			PC_read[iss]  = obj_ume_amp; 		    }
		else if (strcmp( gv.SS_list[iss], "aug") == 0){
			PC_read[iss]  = obj_ume_aug; 		    }
        else if (strcmp( gv.SS_list[iss], "spl") == 0){
			PC_read[iss]  = obj_ume_spl; 		    }
		else if (strcmp( gv.SS_list[iss], "flc")   == 0){
			PC_read[iss]  = obj_mpe_fl; 		        }
		else if (strcmp( gv.SS_list[iss], "occm")   == 0){
			PC_read[iss]  = obj_mpe_occm; 		        }
		else if (strcmp( gv.SS_list[iss], "DEW")   == 0){
			PC_read[iss]  = obj_DEW; 		        }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}


void TC_mtl_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "g")  == 0 ){
			PC_read[iss]  = obj_mtl_g; 		    }
		else if (strcmp( gv.SS_list[iss], "fp")  == 0){
			PC_read[iss]  = obj_mtl_fp; 		        }
		else if (strcmp( gv.SS_list[iss], "mpv") == 0){
			PC_read[iss]  = obj_mtl_mpv; 		        }
		else if (strcmp( gv.SS_list[iss], "cpv") == 0){
			PC_read[iss]  = obj_mtl_cpv; 		        }
		else if (strcmp( gv.SS_list[iss], "crn")  == 0){
			PC_read[iss]  = obj_mtl_crn; 		        }
		else if (strcmp( gv.SS_list[iss], "cf")  == 0){
			PC_read[iss]  = obj_mtl_cf; 		    }
		else if (strcmp( gv.SS_list[iss], "nal")   == 0){
			PC_read[iss]  = obj_mtl_nal; 		        }
		else if (strcmp( gv.SS_list[iss], "aki")  == 0){
			PC_read[iss]  = obj_mtl_aki; 		        }
		else if (strcmp( gv.SS_list[iss], "ol") == 0){
			PC_read[iss]  = obj_mtl_ol; 		    }
		else if (strcmp( gv.SS_list[iss], "wad") == 0){
			PC_read[iss]  = obj_mtl_wad; 		    }
		else if (strcmp( gv.SS_list[iss], "ring")  == 0){
			PC_read[iss]  = obj_mtl_ring; 		    }
		else if (strcmp( gv.SS_list[iss], "cpx") == 0){
			PC_read[iss]  = obj_mtl_cpx; 		    }
		else if (strcmp( gv.SS_list[iss], "opx") == 0){
			PC_read[iss]  = obj_mtl_opx; 		        }
		else if (strcmp( gv.SS_list[iss], "hpx")  == 0){
			PC_read[iss]  = obj_mtl_hpx; 		    }

		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);	
		}	
    }
}


void TC_mpe_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){	
						 
	for (int iss = 0; iss < gv.len_ss; iss++){

		if      (strcmp( gv.SS_list[iss], "liq")   == 0 ){
			PC_read[iss]  = obj_mpe_liq; 		        }
		else if (strcmp( gv.SS_list[iss], "fsp") == 0){
			PC_read[iss]  = obj_mpe_fsp; 		        }
		else if (strcmp( gv.SS_list[iss], "plc") == 0){
			PC_read[iss]  = obj_mpe_plc; 		        }
		else if (strcmp( gv.SS_list[iss], "scp") == 0){
			PC_read[iss]  = obj_mpe_scp; 		        }
		else if (strcmp( gv.SS_list[iss], "bi")    == 0){
			PC_read[iss]  = obj_mpe_bi; 		            }
		else if (strcmp( gv.SS_list[iss], "g")     == 0){
			PC_read[iss]  = obj_mpe_g; 			        }
		else if (strcmp( gv.SS_list[iss], "ep")    == 0){
			PC_read[iss]  = obj_mpe_ep; 		            }
		else if (strcmp( gv.SS_list[iss], "ma")    == 0){
			PC_read[iss]  = obj_mpe_ma; 		            }
		else if (strcmp( gv.SS_list[iss], "mu")    == 0){
			PC_read[iss]  = obj_mpe_mu; 		            }
		else if (strcmp( gv.SS_list[iss], "opx")   == 0){
			PC_read[iss]  = obj_mpe_opx; 		        }
		else if (strcmp( gv.SS_list[iss], "sa")    == 0){
			PC_read[iss]  = obj_mpe_sa; 		            }
		else if (strcmp( gv.SS_list[iss], "cd")    == 0){
			PC_read[iss]  = obj_mpe_cd; 		            }
		else if (strcmp( gv.SS_list[iss], "st")    == 0){
			PC_read[iss]  = obj_mpe_st; 		            }
		else if (strcmp( gv.SS_list[iss], "chl")   == 0){
			PC_read[iss]  = obj_mpe_chl; 		        }
		else if (strcmp( gv.SS_list[iss], "ctd")   == 0){
			PC_read[iss]  = obj_mpe_ctd; 		        }
		else if (strcmp( gv.SS_list[iss], "sp")    == 0){
			PC_read[iss]  = obj_mpe_sp; 		            }
		else if (strcmp( gv.SS_list[iss], "ilm")   == 0){
			PC_read[iss]  = obj_mpe_ilm; 		        }
		else if (strcmp( gv.SS_list[iss], "ilmm")   == 0){
			PC_read[iss]  = obj_mpe_ilmm; 		        }
		else if (strcmp( gv.SS_list[iss], "mt")    == 0){
			PC_read[iss]  = obj_mpe_mt; 		            }
		else if (strcmp( gv.SS_list[iss], "fl")   == 0){
			PC_read[iss]  = obj_mpe_fl; 		        }
		else if (strcmp( gv.SS_list[iss], "occm")   == 0){
			PC_read[iss]  = obj_mpe_occm; 		        }
		else if (strcmp( gv.SS_list[iss], "aug")    == 0){
			PC_read[iss]  = obj_mpe_aug; 		            }
		else if (strcmp( gv.SS_list[iss], "dio")   == 0){
			PC_read[iss]  = obj_mpe_dio; 		        }
		else if (strcmp( gv.SS_list[iss], "amp")   == 0){
			PC_read[iss]  = obj_mpe_amp; 		        }
		else if (strcmp( gv.SS_list[iss], "po")    == 0){
			PC_read[iss]  = obj_mpe_po; 		            }
		else if (strcmp( gv.SS_list[iss], "oamp")    == 0){
			PC_read[iss]  = obj_mb_oamp; 		            }
        else if (strcmp( gv.SS_list[iss], "carp")    == 0){
			PC_read[iss]  = obj_mpe_carp; 		            }
        else if (strcmp( gv.SS_list[iss], "DEW")    == 0){
			PC_read[iss]  = obj_DEW; 		            }
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
    }
}

void TC_all_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){

	for (int iss = 0; iss < gv.len_ss; iss++){

		/* liq (4 citation variants) */
		if      (strcmp( gv.SS_list[iss], "liq_S26") == 0 ){
			PC_read[iss]  = obj_igd_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_G16")  == 0 ){
			PC_read[iss]  = obj_mb_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_W14")  == 0 ){
			PC_read[iss]  = obj_mpe_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liq_G25w") == 0 ){
			PC_read[iss]  = obj_ig_liq; 		}
		else if (strcmp( gv.SS_list[iss], "liqmn_R27") == 0 ){
			PC_read[iss]  = obj_igmn_liq; 		}

		/* fsp (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "fsp_H22")   == 0 ){
			PC_read[iss]  = obj_mpe_fsp; 		}
		else if (strcmp( gv.SS_list[iss], "fsp_H22op") == 0 ){
			PC_read[iss]  = obj_igd_fsp; 		}

		/* g (4 citation variants) */
		else if (strcmp( gv.SS_list[iss], "g_W24") == 0 ){
			PC_read[iss]  = obj_ig_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_W14") == 0 ){
			PC_read[iss]  = obj_mpe_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_H18") == 0 ){
			PC_read[iss]  = obj_um_g; 		}
		else if (strcmp( gv.SS_list[iss], "g_T21") == 0 ){
			PC_read[iss]  = obj_igd_g; 		}

		/* opx (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "opx_W24") == 0 ){
			PC_read[iss]  = obj_ig_opx; 		}
		else if (strcmp( gv.SS_list[iss], "opx_W14") == 0 ){
			PC_read[iss]  = obj_mpe_opx; 		}
		else if (strcmp( gv.SS_list[iss], "opx_T21") == 0 ){
			PC_read[iss]  = obj_igd_opx; 		}

		/* ol (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "ol_H18") == 0 ){
			PC_read[iss]  = obj_igad_ol; 		}
		else if (strcmp( gv.SS_list[iss], "ol_H11") == 0 ){
			PC_read[iss]  = obj_mb_ol; 		}

		/* ilm (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "ilm_W24") == 0 ){
			PC_read[iss]  = obj_ig_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilm_W00") == 0 ){
			PC_read[iss]  = obj_mb_ilm; 		}
		else if (strcmp( gv.SS_list[iss], "ilm_T21") == 0 ){
			PC_read[iss]  = obj_igd_ilm; 		}

		/* spl (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "spl_T21") == 0 ){
			PC_read[iss]  = obj_ume_spl; 		}
		else if (strcmp( gv.SS_list[iss], "spl_W02") == 0 ){
			PC_read[iss]  = obj_mb_spl; 		}

		/* bi (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "bi_G25") == 0 ){
			PC_read[iss]  = obj_ig_bi; 		}
		else if (strcmp( gv.SS_list[iss], "bi_W14") == 0 ){
			PC_read[iss]  = obj_mpe_bi; 		}

		/* cd (2 citation variants) */
		else if (strcmp( gv.SS_list[iss], "cd_G25") == 0 ){
			PC_read[iss]  = obj_ig_cd; 		}
		else if (strcmp( gv.SS_list[iss], "cd_W14") == 0 ){
			PC_read[iss]  = obj_mpe_cd; 		}

		/* fl (3 citation variants) */
		else if (strcmp( gv.SS_list[iss], "fl_G25")  == 0 ){
			PC_read[iss]  = obj_ig_fl; 		}
		else if (strcmp( gv.SS_list[iss], "fl_EF21") == 0 ){
			PC_read[iss]  = obj_um_fluid; 		}
		else if (strcmp( gv.SS_list[iss], "fl_H03")  == 0 ){
			PC_read[iss]  = obj_mpe_fl; 		}

		/* non-collision tokens */
		else if (strcmp( gv.SS_list[iss], "ep_H11")    == 0){
			PC_read[iss]  = obj_mpe_ep; 		}
		else if (strcmp( gv.SS_list[iss], "ma_W14")    == 0){
			PC_read[iss]  = obj_mpe_ma; 		}
		else if (strcmp( gv.SS_list[iss], "mu_W14")    == 0){
			PC_read[iss]  = obj_mpe_mu; 		}
		else if (strcmp( gv.SS_list[iss], "sa_W14")    == 0){
			PC_read[iss]  = obj_mpe_sa; 		}
		else if (strcmp( gv.SS_list[iss], "st_W14")    == 0){
			PC_read[iss]  = obj_mpe_st; 		}
		else if (strcmp( gv.SS_list[iss], "chl_W14")   == 0){
			PC_read[iss]  = obj_mpe_chl; 		}
		else if (strcmp( gv.SS_list[iss], "ctd_W14")   == 0){
			PC_read[iss]  = obj_mpe_ctd; 		}
		else if (strcmp( gv.SS_list[iss], "sp_W02")    == 0){
			PC_read[iss]  = obj_mb_sp; 		}
		else if (strcmp( gv.SS_list[iss], "mt_W00")    == 0){
			PC_read[iss]  = obj_mp_mt; 		}
		else if (strcmp( gv.SS_list[iss], "ilmm_W14")  == 0){
			PC_read[iss]  = obj_mb_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "ilmmn_W14") == 0){
			PC_read[iss]  = obj_mpe_ilmm; 		}
		else if (strcmp( gv.SS_list[iss], "amp_G16")   == 0){
			PC_read[iss]  = obj_mb_amp; 		}
		else if (strcmp( gv.SS_list[iss], "dio_G16")   == 0){
			PC_read[iss]  = obj_mb_dio; 		}
		else if (strcmp( gv.SS_list[iss], "aug_G16")   == 0){
			PC_read[iss]  = obj_mb_aug; 		}
		else if (strcmp( gv.SS_list[iss], "abc_H11")   == 0){
			PC_read[iss]  = obj_mb_abc; 		}
		else if (strcmp( gv.SS_list[iss], "ta_EF21")    == 0){
			PC_read[iss]  = obj_um_ta; 		}
		else if (strcmp( gv.SS_list[iss], "oamp_D12")  == 0){
			PC_read[iss]  = obj_mb_oamp; 		}
		else if (strcmp( gv.SS_list[iss], "DEW_S24") == 0){
			PC_read[iss]  = obj_DEW; 		}
		else if (strcmp( gv.SS_list[iss], "cpx_W24")   == 0){
			PC_read[iss]  = obj_ig_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "cpx_T21")   == 0){
			PC_read[iss]  = obj_igd_cpx; 		}
		else if (strcmp( gv.SS_list[iss], "fper")  == 0){
			PC_read[iss]  = obj_ig_fper; 		}
		else if (strcmp( gv.SS_list[iss], "lct_W24")   == 0){
			PC_read[iss]  = obj_igad_lct; 		}
		else if (strcmp( gv.SS_list[iss], "mel_W24")   == 0){
			PC_read[iss]  = obj_igad_mel; 		}
		else if (strcmp( gv.SS_list[iss], "nph_W24")   == 0){
			PC_read[iss]  = obj_igad_nph; 		}
		else if (strcmp( gv.SS_list[iss], "kals_W24")  == 0){
			PC_read[iss]  = obj_igad_kals; 		}
		else if (strcmp( gv.SS_list[iss], "br_E13")    == 0){
			PC_read[iss]  = obj_um_br; 		}
		else if (strcmp( gv.SS_list[iss], "ch_EF21")    == 0){
			PC_read[iss]  = obj_um_ch; 		}
		else if (strcmp( gv.SS_list[iss], "atg_EF21")   == 0){
			PC_read[iss]  = obj_um_atg; 		}
		else if (strcmp( gv.SS_list[iss], "spi_W02")   == 0){
			PC_read[iss]  = obj_um_spi; 		}
		else if (strcmp( gv.SS_list[iss], "po_E10")    == 0){
			PC_read[iss]  = obj_um_po; 		}
		else if (strcmp( gv.SS_list[iss], "anth_D07")  == 0){
			PC_read[iss]  = obj_um_anth; 		}
		else if (strcmp( gv.SS_list[iss], "occm_F11")  == 0){
			PC_read[iss]  = obj_mpe_occm; 		}
		else if (strcmp( gv.SS_list[iss], "carp_W14")  == 0){
			PC_read[iss]  = obj_mpe_carp; 		}
		else if (strcmp( gv.SS_list[iss], "plc_B05")   == 0){
			PC_read[iss]  = obj_mpe_plc; 		}
		else if (strcmp( gv.SS_list[iss], "scp_K04")   == 0){
			PC_read[iss]  = obj_mpe_scp; 		}
		else if (strcmp( gv.SS_list[iss], "liq_H26") == 0){
			PC_read[iss]  = obj_igaw_liq;	}
		else if (strcmp( gv.SS_list[iss], "liq_W24d") == 0){
			PC_read[iss]  = obj_igad_liq;	}
		else if (strcmp( gv.SS_list[iss], "bi_H26") == 0){
			PC_read[iss]  = obj_ig_bi;	}
		else if (strcmp( gv.SS_list[iss], "amp_H26") == 0){
			PC_read[iss]  = obj_ig_amp;	}
		else if (strcmp( gv.SS_list[iss], "fl_H26") == 0){
			PC_read[iss]  = obj_ig_fl;	}
		else{
			printf("\nsolid solution '%s' is not in the database, cannot be initiated\n", gv.SS_list[iss]);
		}
	};
}

void TC_PC_init(	                PC_type 			*PC_read,
									global_variable 	 gv				){

	if (gv.EM_database == 0){				// metapelite database //
		TC_mp_PC_init(			PC_read,
								gv							);
	}
	if (gv.EM_database == 1){				// metabasite database //
		TC_mb_PC_init(			PC_read,
								gv							);
	}
	if (gv.EM_database == 11){				// metabasite database //
		TC_mb_ext_PC_init(		PC_read,
								gv							);
	}
	else if (gv.EM_database == 2){			// igneous database //
		TC_ig_PC_init(			PC_read,
								gv							);
	}
	else if (gv.EM_database == 10){			// igneous alkaline wet database //
		TC_igaw_PC_init(			PC_read,
								gv							);
	}
	else if (gv.EM_database == 22){			// igneous database //
		TC_igd_PC_init(			PC_read,
								gv							);
	}
	else if (gv.EM_database == 3){			// igneous database //
		TC_igad_PC_init(		PC_read,
								gv							);
	}
	else if (gv.EM_database == 4){			// ultramafic database //
		TC_um_PC_init(			PC_read,
								gv							);
	}
	else if (gv.EM_database == 5){			// ultramafic database //
		TC_um_ext_PC_init(		PC_read,
								gv							);
	}
	else if (gv.EM_database == 6){			// mantle database //
		TC_mtl_PC_init(		    PC_read,
								gv							);
	}
	else if (gv.EM_database == 7){			// mantle database //
		TC_mpe_PC_init(		    PC_read,
								gv							);
	}
	else if (gv.EM_database == 8){			// all database //
		TC_all_PC_init(		    PC_read,
								gv							);
	}
}



SS_ref PC_function(		global_variable 	 gv,
                        PC_type             *PC_read,
						SS_ref 				 SS_ref_db, 
						bulk_info 	 		 z_b,
						int    			     ph_id				){

	double G0 = 0.0;

    G0 = (*PC_read[ph_id])(		         SS_ref_db.n_xeos, 
                                         SS_ref_db.iguess, 
                                         SS_ref_db.dfx, 
                                        &SS_ref_db		        );	
    if (!isfinite(G0)){ G0 = SS_G_zero_p_limit(&SS_ref_db); }

    SS_ref_db.df = G0;
	
	/** initialize composition */
	for (int j = 0; j < gv.len_ox; j++){
	   SS_ref_db.ss_comp[j] = 0.0;
	}
	
	/* set mu = 0 for absent oxides */
	for (int j = 0; j < SS_ref_db.n_em; j++){
	   SS_ref_db.mu[j] *= SS_ref_db.z_em[j];
	} 
	
	/* find solution phase composition*/
	for (int i = 0; i < SS_ref_db.n_em; i++){
	   for (int j = 0; j < gv.len_ox; j++){
		   SS_ref_db.ss_comp[j] += SS_ref_db.Comp[i][j]*SS_ref_db.p[i]*SS_ref_db.z_em[i];
	   } 
	}
	
	/* check if site fractions are satisfied */
	SS_ref_db.sf_ok = 1;
	for (int i = 0; i < SS_ref_db.n_sf; i++){
		if (SS_ref_db.sf[i] < gv.eps_sf_pc || isnan(SS_ref_db.sf[i]) == 1|| isinf(SS_ref_db.sf[i]) == 1){
			SS_ref_db.sf_ok = 0;
			break;
		}
	}

    /* Check if equality constraint on endmember fraction is respected for gh group */
	if (SS_ref_db.sf_ok == 1 && strcmp(gv.research_group, "gh") == 0){
		double sum_p = 0.0;
		for (int i = 0; i < SS_ref_db.n_em; i++){
			sum_p += SS_ref_db.p[i];
		}
		if (fabs(sum_p - 1.0) > 1.0e-6){
			SS_ref_db.sf_ok = 0;
		}
	}

    return SS_ref_db;
}

