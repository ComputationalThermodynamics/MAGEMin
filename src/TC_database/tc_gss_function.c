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
Function to calculate the reference chemical potential of solid-solutions        

Holland et al., 2018 - Corrected in Green et al., 2025 - Melting of peridotites through to granites                 
Igneous dataset to use with tc-ds633.txt                                         
"bi","cpx","cd","ep","fl","g","amp","ilm","liq","mu", "ol", "opx","fsp","spl" 
*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <complex.h> 

#include "../MAGEMin.h"
#include "../initialize.h"
#include "../all_solution_phases.h"
#include "../simplex_levelling.h"
#include "../toolkit.h"
#include "DEW_aq_solver.h"


/**************************************************************************************/
/* DEW2019 aqueous fluid ("DEW") - see TC_database/DEW_aq_solver.h.             */
/* Reuses the already-verified init_DEW_aqueous_model_at_point (Phase 2-4) rather than */
/* re-deriving gbase/composition here; this function's only job is copying that       */
/* per-point species data into the SS_ref fields the rest of the pipeline expects.    */
/* Water is kept LAST (index n_em-1), matching AQ_data's own convention throughout.    */
/**************************************************************************************/
SS_ref G_SS_DEW_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){

    int i, j;
    int n_em    = SS_ref_db.n_em;
    double eps2 = 1e-15;

    strcpy(SS_ref_db.fName, "DEW_S24");   /* citation tag (Sverjensky et al. 2014 dielectric model), matching every other phase's G_SS_xxx_function setting fName - unset here left it as uninitialized malloc'd garbage, which crashed fill_output_struct's strcpy the first time a DEW instance was ever exercised */

    AQ_data AQ = init_DEW_aqueous_model_at_point(  DEW_N_SPECIES_DB,
                                                    EM_dataset,
                                                    len_ox,
                                                    z_b.id,
                                                    z_b.bulk_rock,
                                                    z_b.apo,
                                                    z_b.ElEntropy,
                                                    SS_ref_db.P,
                                                    SS_ref_db.T                );

    if (AQ.n_sp + 1 != n_em){
        printf(" DEW: active species count changed since init (%d+1 != %d) - the active oxide set must be identical for every point in a run\n", AQ.n_sp, n_em);
    }

    SS_ref_db.densityW = AQ.rho_w;
    SS_ref_db.g         = 0.0;   /* DEW has its own gSolvent/epsilon (TC_gem_function.c) - kept 0 here to avoid a stale/misleading value */
    SS_ref_db.Z          = 0.0;
    SS_ref_db.epsilon    = 0.0;

    /* xeos and site fractions are both just the mole fraction of each endmember for
       DEW (n_xeos == n_em == n_sf, no separate compositional-variable transform,
       p[i]=x[i] directly) - CV_list/SF_list reuse the species names accordingly. Every
       other (actually-exercised) phase populates both of these from a static name
       table; leaving them unset here left them as uninitialized malloc'd garbage, which
       crashed fill_output_struct's strcpy the first time a DEW instance was ever
       exercised (same class of bug as fName, just two more instances of it). */
    for (i = 0; i < AQ.n_sp; i++){
        strcpy(SS_ref_db.EM_list[i], AQ.em_names[i]);
        strcpy(SS_ref_db.CV_list[i], AQ.em_names[i]);
        strcpy(SS_ref_db.SF_list[i], AQ.em_names[i]);
        SS_ref_db.gbase[i]         = AQ.gbase[i];
        SS_ref_db.z_em[i]          = 1.0;
        SS_ref_db.ElShearMod[i]    = 0.0;
        SS_ref_db.bounds_ref[i][0] = 0.0+eps2;  SS_ref_db.bounds_ref[i][1] = 1.0-eps2;
        SS_ref_db.mat_phi[i]       = AQ.z[i];   /* charge */
        for (j = 0; j < len_ox; j++){    SS_ref_db.Comp[i][j]    = AQ.em_comp[i][j]; }
        for (j = 0; j <= len_ox; j++){   SS_ref_db.mu_comp[i][j] = AQ.mu_comp[i][j]; }

        int touches_other_zero = 0;
        for (j = 0; j < len_ox; j++){
            if (j == z_b.O_id){ continue; }
            if (z_b.bulk_rock[j] == 0. && AQ.em_comp[i][j] != 0.){ touches_other_zero = 1; break; }
        }

        int mu_depends_on_O = (z_b.O_id >= 0 && z_b.bulk_rock[z_b.O_id] == 0. && AQ.mu_comp[i][z_b.O_id] != 0.);
        if (touches_other_zero || mu_depends_on_O){
            SS_ref_db.gbase[i] = 1.0e6;
        }
    }

    /* water row, last index */
    int iw = AQ.n_sp;
    strcpy(SS_ref_db.EM_list[iw], "H2O");
    strcpy(SS_ref_db.CV_list[iw], "H2O");
    strcpy(SS_ref_db.SF_list[iw], "H2O");
    SS_ref_db.gbase[iw]         = AQ.gb_w;
    SS_ref_db.z_em[iw]          = 1.0;
    SS_ref_db.ElShearMod[iw]    = 0.0;
    SS_ref_db.bounds_ref[iw][0] = 0.0+eps2;  SS_ref_db.bounds_ref[iw][1] = 1.0-eps2;
    SS_ref_db.mat_phi[iw]       = 0.0;
    for (j = 0; j < len_ox; j++){    SS_ref_db.Comp[iw][j]    = AQ.em_comp[iw][j]; }
    for (j = 0; j <= len_ox; j++){   SS_ref_db.mu_comp[iw][j] = AQ.mu_comp[iw][j]; }

    for (i = 0; i < len_ox; i++){ SS_ref_db.ElEntropy[i] = z_b.ElEntropy[i]; }
    SS_ref_db.len_ox = len_ox;

    free_DEW_aqueous_model(&AQ);

    return SS_ref_db;
}


/**************************************************************************************/
/**************************************************************************************/
/************IGNEOUST DATABASE (Tomlinson & Holland 2021, Su et al., 2026)************/
/**************************************************************************************/
/**************************************************************************************/

/**
   retrieve reference thermodynamic data for igd_liq
*/
SS_ref G_SS_igd_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    /* fName was left unset (see G_SS_mpe_carp_function's fix for why that's a real
       heap-buffer-overflow, not cosmetic) - igd mirrors igad's byte-identical liq algebra,
       so reuses igad_liq's own tag. */
    strcpy(SS_ref_db.fName,"liq_S26");

    int i, j;
    int n_em = SS_ref_db.n_em;


    char   *EM_tmp[] 		= {"q3L","sl1L","wo1L","fo2L","fa2L","neL","hmL","ekL","tiL","kjL","anL","ab1L","enL","kfL"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"wo","sl","fo","fa","ne","hm","ek","ti","kj","yan","yab","yen","ykf"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"pq","psl","pwo","pne","phm","pek","pti","pkj","pab","pan","pen","pkf","pol","mgM","feM","CaM","AlM","sumM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 10.7 - 0.1*SS_ref_db.P;
    SS_ref_db.W[1] = 14.7000000000000;
    SS_ref_db.W[2] = 45.6 - 0.54*SS_ref_db.P;
    SS_ref_db.W[3] = 4.9 - 0.56*SS_ref_db.P;
    SS_ref_db.W[4] = 12.4000000000000;
    SS_ref_db.W[5] = 20.0000000000000;
    SS_ref_db.W[6] = -0.02*SS_ref_db.P - 4.0;
    SS_ref_db.W[7] = 31.6000000000000;
    SS_ref_db.W[8] = 0.07*SS_ref_db.P + 2.3;
    SS_ref_db.W[9] = 0.02*SS_ref_db.P - 14.1;
    SS_ref_db.W[10] = -0.100000000000000;
    SS_ref_db.W[11] = 33.3 - 0.41*SS_ref_db.P;
    SS_ref_db.W[12] = -0.44*SS_ref_db.P - 3.4;
    SS_ref_db.W[13] = 0.84*SS_ref_db.P - 24.1;
    SS_ref_db.W[14] = 6.2 - 0.15*SS_ref_db.P;
    SS_ref_db.W[15] = 2.70000000000000;
    SS_ref_db.W[16] = 16.8000000000000;
    SS_ref_db.W[17] = -5.00000000000000;
    SS_ref_db.W[18] = -3.00000000000000;
    SS_ref_db.W[19] = 14.2 - 0.03*SS_ref_db.P;
    SS_ref_db.W[20] = 0.02*SS_ref_db.P + 6.9;
    SS_ref_db.W[21] = 4.60000000000000;
    SS_ref_db.W[22] = 0.0;
    SS_ref_db.W[23] = 0.01*SS_ref_db.P + 2.5;
    SS_ref_db.W[24] = 4.00000000000000;
    SS_ref_db.W[25] = 0.04*SS_ref_db.P + 33.0;
    SS_ref_db.W[26] = 26.0000000000000;
    SS_ref_db.W[27] = -0.02*SS_ref_db.P - 2.1;
    SS_ref_db.W[28] = 0.0;
    SS_ref_db.W[29] = -10.0000000000000;
    SS_ref_db.W[30] = 0.03*SS_ref_db.P + 7.8;
    SS_ref_db.W[31] = 0.03*SS_ref_db.P - 1.1;
    SS_ref_db.W[32] = 9.80000000000000;
    SS_ref_db.W[33] = 4.10000000000000;
    SS_ref_db.W[34] = 0.09*SS_ref_db.P + 13.3;
    SS_ref_db.W[35] = 9.80000000000000;
    SS_ref_db.W[36] = 17.7 - 0.21*SS_ref_db.P;
    SS_ref_db.W[37] = 0.02*SS_ref_db.P + 1.2;
    SS_ref_db.W[38] = 0.0;
    SS_ref_db.W[39] = -3.00000000000000;
    SS_ref_db.W[40] = 2.2 - 0.16*SS_ref_db.P;
    SS_ref_db.W[41] = 2.30000000000000;
    SS_ref_db.W[42] = -0.02*SS_ref_db.P - 5.2;
    SS_ref_db.W[43] = 1.90000000000000;
    SS_ref_db.W[44] = 0.36*SS_ref_db.P + 1.4;
    SS_ref_db.W[45] = -5.60000000000000;
    SS_ref_db.W[46] = 7.7 - 0.05*SS_ref_db.P;
    SS_ref_db.W[47] = -30.0000000000000;
    SS_ref_db.W[48] = 0.0;
    SS_ref_db.W[49] = 0.02*SS_ref_db.P - 9.5;
    SS_ref_db.W[50] = 8.90000000000000;
    SS_ref_db.W[51] = -6.50000000000000;
    SS_ref_db.W[52] = 0.600000000000000;
    SS_ref_db.W[53] = 2.90000000000000;
    SS_ref_db.W[54] = -6.50000000000000;
    SS_ref_db.W[55] = 10.0000000000000;
    SS_ref_db.W[56] = 0.0;
    SS_ref_db.W[57] = 0.14*SS_ref_db.P + 10.4;
    SS_ref_db.W[58] = -5.20000000000000;
    SS_ref_db.W[59] = 7.60000000000000;
    SS_ref_db.W[60] = 0.12*SS_ref_db.P + 0.5;
    SS_ref_db.W[61] = 2.60000000000000;
    SS_ref_db.W[62] = 0.09*SS_ref_db.P - 2.2;
    SS_ref_db.W[63] = 0.0;
    SS_ref_db.W[64] = -2.80000000000000;
    SS_ref_db.W[65] = 10.0000000000000;
    SS_ref_db.W[66] = 0.0;
    SS_ref_db.W[67] = 0.0;
    SS_ref_db.W[68] = 0.0;
    SS_ref_db.W[69] = 0.0;
    SS_ref_db.W[70] = -2.10000000000000;
    SS_ref_db.W[71] = 0.0;
    SS_ref_db.W[72] = 0.0;
    SS_ref_db.W[73] = 0.0;
    SS_ref_db.W[74] = 0.0;
    SS_ref_db.W[75] = 0.0;
    SS_ref_db.W[76] = 3.00000000000000;
    SS_ref_db.W[77] = -4.80000000000000;
    SS_ref_db.W[78] = -2.30000000000000;
    SS_ref_db.W[79] = 17.2000000000000;
    SS_ref_db.W[80] = -8.10000000000000;
    SS_ref_db.W[81] = -5.60000000000000;
    SS_ref_db.W[82] = -2.90000000000000;
    SS_ref_db.W[83] = -3.00000000000000;
    SS_ref_db.W[84] = 0.32*SS_ref_db.P + 15.3;
    SS_ref_db.W[85] = 0.200000000000000;
    SS_ref_db.W[86] = 0.0;
    SS_ref_db.W[87] = 0.0;
    SS_ref_db.W[88] = 0.0;
    SS_ref_db.W[89] = 10.0000000000000;
    SS_ref_db.W[90] = 0.0;
    
    SS_ref_db.v[0] = 100.000000000000;
    SS_ref_db.v[1] = 145.000000000000;
    SS_ref_db.v[2] = 145.000000000000;
    SS_ref_db.v[3] = 200.000000000000;
    SS_ref_db.v[4] = 100.000000000000;
    SS_ref_db.v[5] = 100.000000000000;
    SS_ref_db.v[6] = 100.000000000000;
    SS_ref_db.v[7] = 100.000000000000;
    SS_ref_db.v[8] = 100.000000000000;
    SS_ref_db.v[9] = 100.000000000000;
    SS_ref_db.v[10] = 100.000000000000;
    SS_ref_db.v[11] = 100.000000000000;
    SS_ref_db.v[12] = 100.000000000000;
    SS_ref_db.v[13] = 100.000000000000;
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data silL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data hemL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hemL", 
    										"equilibrium"	);
    
    em_data eskL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"eskL", 
    										"equilibrium"	);
    
    em_data ruL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ruL", 
    										"equilibrium"	);
    
    em_data kspL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= -0.078*SS_ref_db.P + 3.0*qL_eq.gb + 0.47;
    SS_ref_db.gbase[1] 		= -0.337*SS_ref_db.P + silL_eq.gb + 6.86;//+ 7.86;
    SS_ref_db.gbase[2] 		= -0.102*SS_ref_db.P + woL_eq.gb + 1.20;//- 0.09;
    SS_ref_db.gbase[3] 		= -0.156*SS_ref_db.P + 2.0*foL_eq.gb + 19.74; // -0.176*SS_ref_db.P + 2.0*foL_eq.gb + 9.73;
    SS_ref_db.gbase[4] 		= -0.054*SS_ref_db.P + 2.0*faL_eq.gb + 10.85; // -0.034*SS_ref_db.P + 2.0*faL_eq.gb + 16.52; 
    SS_ref_db.gbase[5] 		= 0.306*SS_ref_db.P + abL_eq.gb - 2.0*qL_eq.gb + 33.11;
    SS_ref_db.gbase[6] 		= -0.027*SS_ref_db.P + 0.5*hemL_eq.gb + 3.76;
    SS_ref_db.gbase[7] 		= 0.17*SS_ref_db.P + 0.5*eskL_eq.gb + 24.98;
    SS_ref_db.gbase[8] 		= -0.080*SS_ref_db.P + ruL_eq.gb - 8.24; //-0.257*SS_ref_db.P + ruL_eq.gb + 0.42;
    SS_ref_db.gbase[9] 		= 0.292*SS_ref_db.P + kspL_eq.gb -qL_eq.gb + 22.93;
    SS_ref_db.gbase[10] 		= 0.031*SS_ref_db.P + 0.055*SS_ref_db.T + silL_eq.gb + woL_eq.gb - 102.8;
    SS_ref_db.gbase[11] 		= -0.082*SS_ref_db.P + abL_eq.gb + 5.02;
    SS_ref_db.gbase[12] 		= -0.371*SS_ref_db.P + foL_eq.gb + qL_eq.gb - 19.8;
    SS_ref_db.gbase[13] 		= -0.086*SS_ref_db.P + kspL_eq.gb + 5.22;
    
    SS_ref_db.ElShearMod[0] 	= 3.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= abL_eq.ElShearMod - 2.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*hemL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*eskL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= ruL_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= kspL_eq.ElShearMod -qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= silL_eq.ElShearMod + woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[11] 	= abL_eq.ElShearMod;
    SS_ref_db.ElShearMod[12] 	= foL_eq.ElShearMod + qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[13] 	= kspL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 3.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= silL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= abL_eq.C[i] - 2.0*qL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*hemL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*eskL_eq.C[i];
        SS_ref_db.Comp[8][i] 	= ruL_eq.C[i];
        SS_ref_db.Comp[9][i] 	= kspL_eq.C[i] -qL_eq.C[i];
        SS_ref_db.Comp[10][i] 	= silL_eq.C[i] + woL_eq.C[i];
        SS_ref_db.Comp[11][i] 	= abL_eq.C[i];
        SS_ref_db.Comp[12][i] 	= foL_eq.C[i] + qL_eq.C[i];
        SS_ref_db.Comp[13][i] 	= kspL_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = 0.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    SS_ref_db.bounds_ref[10][0] = 0.0+eps;  SS_ref_db.bounds_ref[10][1] = 1.0-eps;
    SS_ref_db.bounds_ref[11][0] = 0.0+eps;  SS_ref_db.bounds_ref[11][1] = 1.0-eps;
    SS_ref_db.bounds_ref[12][0] = 0.0+eps;  SS_ref_db.bounds_ref[12][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}	
    if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0;
		SS_ref_db.bounds_ref[7][1] = 0.0;
	}
	/* CaO: wo1L (p[2]=x0*(...)-x9) and anL (p[10]=x9, bare) - dual-pin x0("wo") AND x9("yan") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.z_em[10]         = 0.0;
        SS_ref_db.d_em[10]         = 1.0;
		SS_ref_db.bounds_ref[9][0] = 0.0;
		SS_ref_db.bounds_ref[9][1] = 0.0;
	}
	/* Na2O: neL (p[5]=x4*(...)-x10) and ab1L (p[11]=x10, bare) - dual-pin x4("ne") AND x10("yab") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
		SS_ref_db.z_em[11]         = 0.0;
        SS_ref_db.d_em[11]         = 1.0;
		SS_ref_db.bounds_ref[10][0] = 0.0;
		SS_ref_db.bounds_ref[10][1] = 0.0;
	}
	/* K2O: kjL (p[9]=x8*(...)-x12) and kfL (p[13]=x12, bare) - dual-pin x8("kj") AND x12("ykf") */
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0;
		SS_ref_db.bounds_ref[8][1] = 0.0;
		SS_ref_db.z_em[13]         = 0.0;
        SS_ref_db.d_em[13]         = 1.0;
		SS_ref_db.bounds_ref[12][0] = 0.0;
		SS_ref_db.bounds_ref[12][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igd_fsp
*/
SS_ref G_SS_igd_fsp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    /* fName was left unset - see G_SS_mpe_carp_function's fix. Reuses igad_fsp's own tag. */
    strcpy(SS_ref_db.fName,"fsp_H22");

    int i, j;
    int n_em = SS_ref_db.n_em;


    char   *EM_tmp[] 		= {"ab","an","san","op"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca","k","y"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"pab","pan","psan","pop"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 5.6 - 0.04*SS_ref_db.P;
    SS_ref_db.W[1] = 0.338*SS_ref_db.P - 0.00957*SS_ref_db.T + 24.1;
    SS_ref_db.W[2] = 5.00000000000000;
    SS_ref_db.W[3] = 49.6 - 0.139*SS_ref_db.P;
    SS_ref_db.W[4] = 14.0000000000000;
    SS_ref_db.W[5] = 41.2000000000000;
    
    SS_ref_db.v[0] = 0.665000000000000;
    SS_ref_db.v[1] = 0.463000000000000;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 1.14600000000000;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    SS_ref_db.gbase[2] 		= san_eq.gb;
    SS_ref_db.gbase[3] 		= -0.05*SS_ref_db.P - 0.0036*SS_ref_db.T + 0.5*ab_eq.gb + 0.5*an_eq.gb + 13.12;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.5*ab_eq.ElShearMod + 0.5*an_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.5*ab_eq.C[i] + 0.5*an_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;

	/* an=p[1]=x0-0.5*x2 (CaO), san=p[2]=x1 (K2O, bare, independent), op=p[3]=x2 (order
	   parameter, "y") is BOTH Ca- and Na-bearing (op=0.5*ab+0.5*an structurally, a fixed
	   50/50 mix - it cannot exist unless BOTH CaO!=0 AND Na2O!=0), ab=p[0]=1-x0-x1-0.5*x2
	   (Na2O, baseline). x2 must be pinned to 0 whenever EITHER CaO OR Na2O is zero. Given
	   x2=0, an=x0 (so CaO=0 also needs x0=0) and ab=1-x0-x1 (so Na2O=0 needs x0+x1=1, a
	   linear constraint - box-representable only when x0 or x1 is independently pinned by
	   CaO or K2O respectively). Same combined-pin logic as ig/mb/mp/igad's simpler 3-em
	   fsp, extended with the extra x2 term. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;
		SS_ref_db.bounds_ref[1][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	else {
		if (z_b.bulk_rock[z_b.CaO_id] == 0.){
			SS_ref_db.z_em[1]          = 0.0;
			SS_ref_db.d_em[1]          = 1.0;
			SS_ref_db.bounds_ref[0][0] = 0.0;
			SS_ref_db.bounds_ref[0][1] = 0.0;
			SS_ref_db.z_em[3]          = 0.0;
			SS_ref_db.d_em[3]          = 1.0;
			SS_ref_db.bounds_ref[2][0] = 0.0;
			SS_ref_db.bounds_ref[2][1] = 0.0;
		}
		if (z_b.bulk_rock[z_b.K2O_id] == 0.){
			SS_ref_db.z_em[2]          = 0.0;
			SS_ref_db.d_em[2]          = 1.0;
			SS_ref_db.bounds_ref[1][0] = 0.0;
			SS_ref_db.bounds_ref[1][1] = 0.0;
		}
		if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
			SS_ref_db.z_em[3]          = 0.0;
			SS_ref_db.d_em[3]          = 1.0;
			SS_ref_db.bounds_ref[2][0] = 0.0;
			SS_ref_db.bounds_ref[2][1] = 0.0;
			double na_penalty_coeff = 1.0e6;
			for (i = 0; i < n_em; i++){
				SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
			}
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igd_spl
*/
SS_ref G_SS_igd_spl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"spl_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"nsp","isp","nhc","ihc","nmt","imt","pcr","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","t","q1","q2","q3"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgT","xFeT","xAlT","xFe3T","xMgM","xFeM","xAlM","xFe3M","xCrM","xTiM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = -6.70000000000000;
    SS_ref_db.W[1] = 3.60000000000000;
    SS_ref_db.W[2] = -9.80000000000000;
    SS_ref_db.W[3] = 43.2000000000000;
    SS_ref_db.W[4] = 49.5000000000000;
    SS_ref_db.W[5] = -0.08*SS_ref_db.P - 38.4;
    SS_ref_db.W[6] = 40.0000000000000;
    SS_ref_db.W[7] = 2.70000000000000;
    SS_ref_db.W[8] = -3.50000000000000;
    SS_ref_db.W[9] = 36.8000000000000;
    SS_ref_db.W[10] = 20.7000000000000;
    SS_ref_db.W[11] = -0.08*SS_ref_db.P - 21.6;
    SS_ref_db.W[12] = 38.2000000000000;
    SS_ref_db.W[13] = -6.00000000000000;
    SS_ref_db.W[14] = 17.5000000000000;
    SS_ref_db.W[15] = 51.6000000000000;
    SS_ref_db.W[16] = -53.8000000000000;
    SS_ref_db.W[17] = 25.7000000000000;
    SS_ref_db.W[18] = -4.10000000000000;
    SS_ref_db.W[19] = 10.0000000000000;
    SS_ref_db.W[20] = -38.8000000000000;
    SS_ref_db.W[21] = 21.0000000000000;
    SS_ref_db.W[22] = 18.1000000000000;
    SS_ref_db.W[23] = 12.1000000000000;
    SS_ref_db.W[24] = 5.20000000000000;
    SS_ref_db.W[25] = -8.70000000000000;
    SS_ref_db.W[26] = 21.5000000000000;
    SS_ref_db.W[27] = 15.0000000000000;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 1.0;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.0;
    SS_ref_db.v[7] = 0.900000000000000;
    
    
    em_data sp_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"ordered"	);
    
    em_data herc_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"ordered"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    em_data picr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"picr", 
    										"equilibrium"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= sp_or.gb;
    SS_ref_db.gbase[1] 		= -0.005763*SS_ref_db.T + sp_or.gb + 23.5;
    SS_ref_db.gbase[2] 		= herc_or.gb;
    SS_ref_db.gbase[3] 		= -0.005763*SS_ref_db.T + herc_or.gb + 23.6;
    SS_ref_db.gbase[4] 		= 0.005763*SS_ref_db.T + mt_eq.gb;
    SS_ref_db.gbase[5] 		= mt_eq.gb + 0.3;
    SS_ref_db.gbase[6] 		= picr_eq.gb;
    SS_ref_db.gbase[7] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= picr_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= sp_or.C[i];
        SS_ref_db.Comp[1][i] 	= sp_or.C[i];
        SS_ref_db.Comp[2][i] 	= herc_or.C[i];
        SS_ref_db.Comp[3][i] 	= herc_or.C[i];
        SS_ref_db.Comp[4][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[5][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[6][i] 	= picr_eq.C[i];
        SS_ref_db.Comp[7][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = -1.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 
		SS_ref_db.z_em[6]          = 0.0;
		SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[4] = -1.0;
    SS_ref_db.idOrderVar[5] = -1.0;
    SS_ref_db.idOrderVar[6] = -1.0;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igd_g
*/
SS_ref G_SS_igd_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"py","alm","gr","andr","knr","tig"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","c","f","cr","t"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xCaM1","xAlM2","xCrM2","xFe3M2","xMgM2","xTiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 0.1*SS_ref_db.P + 4.0;
    SS_ref_db.W[1] = 0.04*SS_ref_db.P - 0.01*SS_ref_db.T + 45.4;
    SS_ref_db.W[2] = -0.036*SS_ref_db.P - 0.01*SS_ref_db.T + 107.0;
    SS_ref_db.W[3] = 2.00000000000000;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.1*SS_ref_db.P - 0.01*SS_ref_db.T + 17.0;
    SS_ref_db.W[6] = 0.039*SS_ref_db.P - 0.01*SS_ref_db.T + 65.0;
    SS_ref_db.W[7] = 0.01*SS_ref_db.P + 8.2;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 2.00000000000000;
    SS_ref_db.W[10] = 0.18*SS_ref_db.P - 0.01*SS_ref_db.T + 5.0;
    SS_ref_db.W[11] = 0.0;
    SS_ref_db.W[12] = 0.1*SS_ref_db.P - 0.01*SS_ref_db.T + 63.0;
    SS_ref_db.W[13] = 0.0;
    SS_ref_db.W[14] = 0.0;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 2.50000000000000;
    SS_ref_db.v[3] = 2.50000000000000;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data knor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"knor", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data Per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    SS_ref_db.gbase[2] 		= gr_eq.gb;
    SS_ref_db.gbase[3] 		= andr_eq.gb;
    SS_ref_db.gbase[4] 		= knor_eq.gb;
    SS_ref_db.gbase[5] 		= 0.5*Per_eq.gb - 0.0173*SS_ref_db.T - 0.5*cor_eq.gb + py_eq.gb + 0.5*ru_eq.gb + 53.5;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= andr_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= knor_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*Per_eq.ElShearMod - 0.5*cor_eq.ElShearMod + py_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
        SS_ref_db.Comp[2][i] 	= gr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= andr_eq.C[i];
        SS_ref_db.Comp[4][i] 	= knor_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*Per_eq.C[i] - 0.5*cor_eq.C[i] + py_eq.C[i] + 0.5*ru_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* CaO: gr (p[2]=x1-x2) and andr (p[3]=x2, bare, andradite is itself a Ca-Fe3+
	   garnet so needs Ca regardless of O) - dual-pin x1("c") AND x2("f", O's own trigger) */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* TiO2: tig (p[5]=4*x4, bare) - clean single pin x4("t") */
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
		SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igd_ol
*/
SS_ref G_SS_igd_ol_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ol_H18");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"mnt","fa","fo","cfm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","c","q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xMgM2","xFeM2","xCaM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 24.0000000000000;
    SS_ref_db.W[1] = 38.0000000000000;
    SS_ref_db.W[2] = 24.0000000000000;
    SS_ref_db.W[3] = 9.00000000000000;
    SS_ref_db.W[4] = 4.50000000000000;
    SS_ref_db.W[5] = 4.50000000000000;
    
    
    em_data mont_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mont", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mont_eq.gb;
    SS_ref_db.gbase[1] 		= fa_eq.gb;
    SS_ref_db.gbase[2] 		= fo_eq.gb;
    SS_ref_db.gbase[3] 		= 0.5*fa_eq.gb + 0.5*fo_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mont_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fa_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fo_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.5*fa_eq.ElShearMod + 0.5*fo_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mont_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fa_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fo_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.5*fa_eq.C[i] + 0.5*fo_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;

	/* CaO: mnt (p[0]=x1, bare) - clean single pin x1("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igd_opx
*/
SS_ref G_SS_igd_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"en","fs","fm","odi","mgts","cren","obuf","mess","ojd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","q","f","t","cr","j"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xCrM1","xTiM1","xMgM2","xFeM2","xCaM2","xNaM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 5.20000000000000;
    SS_ref_db.W[1] = 1.70000000000000;
    SS_ref_db.W[2] = 0.15*SS_ref_db.P + 29.0;
    SS_ref_db.W[3] = 12.5 - 0.04*SS_ref_db.P;
    SS_ref_db.W[4] = 8.00000000000000;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 8.00000000000000;
    SS_ref_db.W[7] = 35.0000000000000;
    SS_ref_db.W[8] = 5.00000000000000;
    SS_ref_db.W[9] = 0.084*SS_ref_db.P + 25.54;
    SS_ref_db.W[10] = 11.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[11] = 8.00000000000000;
    SS_ref_db.W[12] = 0.0;
    SS_ref_db.W[13] = 10.0000000000000;
    SS_ref_db.W[14] = 35.0000000000000;
    SS_ref_db.W[15] = 0.084*SS_ref_db.P + 22.54;
    SS_ref_db.W[16] = 15.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[17] = 10.0000000000000;
    SS_ref_db.W[18] = 0.0;
    SS_ref_db.W[19] = 12.0000000000000;
    SS_ref_db.W[20] = 35.0000000000000;
    SS_ref_db.W[21] = 75.5 - 0.84*SS_ref_db.P;
    SS_ref_db.W[22] = 20.0000000000000;
    SS_ref_db.W[23] = 0.0;
    SS_ref_db.W[24] = 20.0000000000000;
    SS_ref_db.W[25] = 35.0000000000000;
    SS_ref_db.W[26] = 2.00000000000000;
    SS_ref_db.W[27] = 0.0;
    SS_ref_db.W[28] = 2.00000000000000;
    SS_ref_db.W[29] = 7.00000000000000;
    SS_ref_db.W[30] = 0.0;
    SS_ref_db.W[31] = 2.00000000000000;
    SS_ref_db.W[32] = -11.0000000000000;
    SS_ref_db.W[33] = 0.0;
    SS_ref_db.W[34] = 4.00000000000000;
    SS_ref_db.W[35] = -11.0000000000000;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 1.20000000000000;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.0;
    SS_ref_db.v[7] = 1.0;
    SS_ref_db.v[8] = 1.20000000000000;
    
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data mgts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data kos_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kos", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data Per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 6.6;
    SS_ref_db.gbase[3] 		= 0.005*SS_ref_db.P + di_eq.gb + 1.9;
    SS_ref_db.gbase[4] 		= mgts_eq.gb;
    SS_ref_db.gbase[5] 		= 0.05*SS_ref_db.P + 0.0155*SS_ref_db.T -jd_eq.gb + kos_eq.gb + mgts_eq.gb - 31.85;
    SS_ref_db.gbase[6] 		= -0.0061*SS_ref_db.P + 0.5*Per_eq.gb - 0.0051*SS_ref_db.T - 0.5*cor_eq.gb + mgts_eq.gb + 0.5*ru_eq.gb + 4.35;
    SS_ref_db.gbase[7] 		= -0.089*SS_ref_db.P + acm_eq.gb -jd_eq.gb + mgts_eq.gb + 2.63;
    SS_ref_db.gbase[8] 		= -0.043*SS_ref_db.P + jd_eq.gb + 18.84;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -jd_eq.ElShearMod + kos_eq.ElShearMod + mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*Per_eq.ElShearMod - 0.5*cor_eq.ElShearMod + mgts_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= acm_eq.ElShearMod -jd_eq.ElShearMod + mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= di_eq.C[i];
        SS_ref_db.Comp[4][i] 	= mgts_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -jd_eq.C[i] + kos_eq.C[i] + mgts_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*Per_eq.C[i] - 0.5*cor_eq.C[i] + mgts_eq.C[i] + 0.5*ru_eq.C[i];
        SS_ref_db.Comp[7][i] 	= acm_eq.C[i] -jd_eq.C[i] + mgts_eq.C[i];
        SS_ref_db.Comp[8][i] 	= jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
	/* CaO: odi (p[3]=x2, bare) - clean single pin x2("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* Na2O: ojd (p[8]=x7, bare) - clean single pin x7("j") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[8]          = 0.0;
		SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0;
		SS_ref_db.bounds_ref[7][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igd_cpx
*/
SS_ref G_SS_igd_cpx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cpx_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"di","cfs","cats","crdi","cess","cbuf","jd","cen","cfm","kjd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","o","n","q","f","cr","t","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xCrM1","xTiM1","xMgM2","xFeM2","xCaM2","xNaM2","xKM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 25.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[1] = 13.0 - 0.06*SS_ref_db.P;
    SS_ref_db.W[2] = 8.00000000000000;
    SS_ref_db.W[3] = 8.00000000000000;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 26.0000000000000;
    SS_ref_db.W[6] = 29.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[7] = 20.6 - 0.03*SS_ref_db.P;
    SS_ref_db.W[8] = 26.0000000000000;
    SS_ref_db.W[9] = 25.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[10] = 38.3000000000000;
    SS_ref_db.W[11] = 43.3000000000000;
    SS_ref_db.W[12] = 0.0;
    SS_ref_db.W[13] = 24.0000000000000;
    SS_ref_db.W[14] = 2.30000000000000;
    SS_ref_db.W[15] = 3.50000000000000;
    SS_ref_db.W[16] = 24.0000000000000;
    SS_ref_db.W[17] = 2.00000000000000;
    SS_ref_db.W[18] = 2.00000000000000;
    SS_ref_db.W[19] = 0.0;
    SS_ref_db.W[20] = 6.00000000000000;
    SS_ref_db.W[21] = 45.2 - 0.35*SS_ref_db.P;
    SS_ref_db.W[22] = 27.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[23] = 6.00000000000000;
    SS_ref_db.W[24] = 2.00000000000000;
    SS_ref_db.W[25] = 0.0;
    SS_ref_db.W[26] = 3.00000000000000;
    SS_ref_db.W[27] = 52.3000000000000;
    SS_ref_db.W[28] = 40.3000000000000;
    SS_ref_db.W[29] = 3.00000000000000;
    SS_ref_db.W[30] = 0.0;
    SS_ref_db.W[31] = 3.00000000000000;
    SS_ref_db.W[32] = 57.3000000000000;
    SS_ref_db.W[33] = 45.3000000000000;
    SS_ref_db.W[34] = 3.00000000000000;
    SS_ref_db.W[35] = 0.0;
    SS_ref_db.W[36] = 0.0;
    SS_ref_db.W[37] = 0.0;
    SS_ref_db.W[38] = 0.0;
    SS_ref_db.W[39] = 40.0000000000000;
    SS_ref_db.W[40] = 26.0000000000000;
    SS_ref_db.W[41] = 10.0000000000000;
    SS_ref_db.W[42] = 4.00000000000000;
    SS_ref_db.W[43] = 40.0000000000000;
    SS_ref_db.W[44] = 40.0000000000000;
    
    SS_ref_db.v[0] = 1.20000000000000;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.90000000000000;
    SS_ref_db.v[3] = 1.90000000000000;
    SS_ref_db.v[4] = 1.90000000000000;
    SS_ref_db.v[5] = 1.90000000000000;
    SS_ref_db.v[6] = 1.20000000000000;
    SS_ref_db.v[7] = 1.0;
    SS_ref_db.v[8] = 1.0;
    SS_ref_db.v[9] = 1.20000000000000;
    
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data cats_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"equilibrium"	);
    
    em_data kos_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kos", 
    										"equilibrium"	);
    
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data Per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data abh_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abh", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= di_eq.gb;
    SS_ref_db.gbase[1] 		= 0.045*SS_ref_db.P - 0.002*SS_ref_db.T + fs_eq.gb + 2.1;
    SS_ref_db.gbase[2] 		= cats_eq.gb;
    SS_ref_db.gbase[3] 		= cats_eq.gb -jd_eq.gb + kos_eq.gb - 5.66;
    SS_ref_db.gbase[4] 		= acm_eq.gb + cats_eq.gb -jd_eq.gb - 5.81;
    SS_ref_db.gbase[5] 		= 0.078*SS_ref_db.P + 0.5*Per_eq.gb - 0.0012*SS_ref_db.T - 0.5*cor_eq.gb + cats_eq.gb + 0.5*ru_eq.gb - 6.47;
    SS_ref_db.gbase[6] 		= jd_eq.gb;
    SS_ref_db.gbase[7] 		= 0.048*SS_ref_db.P - 0.002*SS_ref_db.T + en_eq.gb + 3.5;
    SS_ref_db.gbase[8] 		= 0.0465*SS_ref_db.P - 0.002*SS_ref_db.T + 0.5*en_eq.gb + 0.5*fs_eq.gb - 1.6;
    SS_ref_db.gbase[9] 		= 1.35*SS_ref_db.P -abh_eq.gb + san_eq.gb + jd_eq.gb - 4.0;
    
    SS_ref_db.ElShearMod[0] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= cats_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= cats_eq.ElShearMod -jd_eq.ElShearMod + kos_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= acm_eq.ElShearMod + cats_eq.ElShearMod -jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*Per_eq.ElShearMod - 0.5*cor_eq.ElShearMod + cats_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= -abh_eq.ElShearMod + san_eq.ElShearMod + jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= di_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= cats_eq.C[i];
        SS_ref_db.Comp[3][i] 	= cats_eq.C[i] -jd_eq.C[i] + kos_eq.C[i];
        SS_ref_db.Comp[4][i] 	= acm_eq.C[i] + cats_eq.C[i] -jd_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*Per_eq.C[i] - 0.5*cor_eq.C[i] + cats_eq.C[i] + 0.5*ru_eq.C[i];
        SS_ref_db.Comp[6][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[7][i] 	= en_eq.C[i];
        SS_ref_db.Comp[8][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[9][i] 	= -abh_eq.C[i] + san_eq.C[i] + jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
        
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
  	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	} 
    if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0;
		SS_ref_db.bounds_ref[8][1] = 0.0;
	}
	/* Na2O: jd (p[6]=x3, bare) - clean single pin x3("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
		SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* CaO: di is the unpinnable baseline; crdi/cess/cbuf are independent bare xeos
	   pins but their real Comp[][] still carries genuine Ca (built from cats+... reaction
	   terms) - same entangled-baseline shape as ig/mb/igad's cpx, penalty is correct here. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igd_ilm
*/
SS_ref G_SS_igd_ilm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilm_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"oilm","dilm","hm","ogk","dgk"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"i","m","q","qt"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xFeA","xTiA","xFe3A","xMgA","xFeB","xTiB","xFe3B","xMgB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 0.13*SS_ref_db.P + 7.3;
    SS_ref_db.W[1] = 14.3000000000000;
    SS_ref_db.W[2] = -7.20000000000000;
    SS_ref_db.W[3] = 0.900000000000000;
    SS_ref_db.W[4] = 7.0 - 0.13*SS_ref_db.P;
    SS_ref_db.W[5] = -5.20000000000000;
    SS_ref_db.W[6] = -1.80000000000000;
    SS_ref_db.W[7] = 13.5000000000000;
    SS_ref_db.W[8] = 3.0 - 0.13*SS_ref_db.P;
    SS_ref_db.W[9] = 0.13*SS_ref_db.P + 8.3;
    
    
    em_data ilm_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"ordered"	);
    
    em_data hem_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"equilibrium"	);
    
    em_data ogk_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"ordered"	);
    
    SS_ref_db.gbase[0] 		= ilm_or.gb;
    SS_ref_db.gbase[1] 		= 0.13*SS_ref_db.P - 0.005763*SS_ref_db.T + ilm_or.gb + 7.3;
    SS_ref_db.gbase[2] 		= hem_eq.gb;
    SS_ref_db.gbase[3] 		= ogk_eq.gb;
    SS_ref_db.gbase[4] 		= 0.13*SS_ref_db.P - 0.005763*SS_ref_db.T + ogk_eq.gb + 8.31;
    
    SS_ref_db.ElShearMod[0] 	= ilm_or.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_or.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= ogk_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= ogk_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_or.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_or.C[i];
        SS_ref_db.Comp[2][i] 	= hem_eq.C[i];
        SS_ref_db.Comp[3][i] 	= ogk_eq.C[i];
        SS_ref_db.Comp[4][i] 	= ogk_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	/* TiO2: oilm+dilm+ogk+dgk together sum to x0 (same shape as igad's ilm); zeroing x0
	   alone leaves p[0]=x2,p[1]=-x2,p[3]=x3-x2,p[4]=x2-x3 (sum to 0 but not each
	   individually 0) - x2("q") and x3("qt") must ALSO be pinned to 0, giving pure hm.
	   Conflicts with the O==0 pin above (x0->1, opposite direction) - combined
	   TiO2==0 && O==0 whole-phase disable added in the dispatch table. */
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.z_em[4]          = 0.0;
		SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
    return SS_ref_db;
}



/**************************************************************************************/
/**************************************************************************************/
/**********************METABASITE DATABASE (Gree et al., 2016)*************************/
/**************************************************************************************/
/**************************************************************************************/

/**
   retrieve reference thermodynamic data for mb_liq
*/
SS_ref G_SS_mb_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"liq_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"q4L","abL","kspL","wo1L","sl1L","fa2L","fo2L","h2oL","anoL"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"q","fsp","na","wo","sil","ol","x","yan"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"fac","pq","xab","xksp","pwo","psil","ph2o","pan","pol","xFe","xMg"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };

    SS_ref_db.W[0] = 12.0 - 0.4*SS_ref_db.P;
    SS_ref_db.W[1] = -0.5*SS_ref_db.P - 2.0;
    SS_ref_db.W[2] = -5.00;
    SS_ref_db.W[3] = 0.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = SS_ref_db.P + 42.0;
    SS_ref_db.W[6] = 18.1 - 0.68*SS_ref_db.P;
    SS_ref_db.W[7] = -0.1*SS_ref_db.P - 29.5;
    SS_ref_db.W[8] = 3.0*SS_ref_db.P - 6.0;
    SS_ref_db.W[9] = -12.0;
    SS_ref_db.W[10] = 10.0;
    SS_ref_db.W[11] = 0.8*SS_ref_db.P - 30.0;
    SS_ref_db.W[12] = 0.3*SS_ref_db.P - 47.3;
    SS_ref_db.W[13] = -0.17*SS_ref_db.P - 4.4;
    SS_ref_db.W[14] = 0.4*SS_ref_db.P + 8.6;
    SS_ref_db.W[15] = -13.0;
    SS_ref_db.W[16] = 0.0;
    SS_ref_db.W[17] = -11.3;
    SS_ref_db.W[18] = 6.80;
    SS_ref_db.W[19] = 10.4 - 0.39*SS_ref_db.P;
    SS_ref_db.W[20] = -0.25*SS_ref_db.P - 16.0;
    SS_ref_db.W[21] = -1.60;
    SS_ref_db.W[22] = 6.50;
    SS_ref_db.W[23] = 4.00;
    SS_ref_db.W[24] = 21.0;
    SS_ref_db.W[25] = 3.50;
    SS_ref_db.W[26] = 12.0;
    SS_ref_db.W[27] = 12.0;
    SS_ref_db.W[28] = 11.0 - 0.5*SS_ref_db.P;
    SS_ref_db.W[29] = 6.40;
    SS_ref_db.W[30] = 18.0;
    SS_ref_db.W[31] = 29.0;
    SS_ref_db.W[32] = -0.95*SS_ref_db.P - 43.5;
    SS_ref_db.W[33] = 29.0 - 0.5*SS_ref_db.P;
    SS_ref_db.W[34] = -0.6*SS_ref_db.P - 26.0;
    SS_ref_db.W[35] = 9.75 - 0.5*SS_ref_db.P;
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data kspL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data silL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data watL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"h2oL", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 4.0*qL_eq.gb;
    SS_ref_db.gbase[1] 		= abL_eq.gb;
    SS_ref_db.gbase[2] 		= kspL_eq.gb;
    SS_ref_db.gbase[3] 		= woL_eq.gb + 1.3;
    SS_ref_db.gbase[4] 		= silL_eq.gb - 7.8;
    SS_ref_db.gbase[5] 		= -1.4*SS_ref_db.P + 2.0*faL_eq.gb - 8.2;
    SS_ref_db.gbase[6] 		= 2.0*foL_eq.gb - 4.0;
    SS_ref_db.gbase[7] 		= watL_eq.gb;
    SS_ref_db.gbase[8] 		= -0.25*SS_ref_db.P + silL_eq.gb + woL_eq.gb - 46.5;
    
    SS_ref_db.ElShearMod[0] 	= qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= abL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= kspL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= watL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= silL_eq.ElShearMod + woL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= abL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= kspL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= silL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= watL_eq.C[i];
        SS_ref_db.Comp[8][i] 	= silL_eq.C[i] + woL_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;

	/* pin: abL+kspL (Na2O/K2O). p[abL]=x1*x2*(x7+1), p[kspL]=x1*(1-x2)*(x7+1) - x2 ("na")
	   is the Na/(Na+K) split within the total alkali-feldspar-liquid fraction x1 ("fsp").
	   x1 appears nowhere else as a bare factor (only a safe additive term in h2oL's
	   baseline), so when BOTH Na2O=0 and K2O=0 it must be x1 that gets pinned (kills both
	   abL and kspL regardless of x2) - pinning only x2 in that combined case is the exact
	   dueling-pin bug caught in amp's prgm/kprg and dio's CaO/Na2O pairs: x2=0 (from Na2O)
	   gets silently overwritten by x2=1 (from K2O), leaving abL incorrectly nonzero. When
	   only ONE of the two oxides is zero, x2 alone is still the clean, correct pin. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;      /* abL */
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;      /* kspL */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		/* pin: abL (Na2O) - forcing x2=0 leaves kspL=x1*(x7+1), abL=0 */
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		/* pin: kspL (K2O) - forcing x2=1 leaves abL=x1*(x7+1), kspL=0 */
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 1.0;
		SS_ref_db.bounds_ref[2][1] = 1.0;
	}
	/* pin: wo1L+anoL (CaO). p[wo1L]=x3*(x7+1)-x7, p[anoL]=x7 (px_mb_liq), so
	   p[wo1L]+p[anoL]=x3*(x7+1) - pinning x3("wo") alone only zeroes that SUM (same
	   glm/mrb-class mistake seen elsewhere: wo1L ends up = -anoL, a near-cancellation, not
	   each individually 0). x7("yan") must ALSO be pinned. Safe for sl1L (the only other
	   endmember referencing x7): p[sl1L]=x4*(x7+1)-x7 just loses its -x7 correction term,
	   sl1L stays a valid, non-Ca-bearing (Al2O3/SiO2) liquid component. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;      /* wo1L */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[8]          = 0.0;      /* anoL */
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0;
		SS_ref_db.bounds_ref[7][1] = 0.0;
	}
	/* penalty: h2oL (H2O, baseline, unpinnable) - p[h2oL] spans x0,x1,x3,x4,x5,x7, no clean
	   single-var isolation possible. */
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){
		double h2o_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += h2o_penalty_coeff * SS_ref_db.Comp[i][z_b.H2O_id];
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_amp
*/
SS_ref G_SS_mb_amp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"amp_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"tr","tsm","prgm","glm","cumm","grnm","a","b","mrb","kprg","tts"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","k","c","f","t","Q1","Q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xvA","xNaA","xKA","xMgM13","xFeM13","xMgM2","xFeM2","xAlM2","xFe3M2","xTiM2","xCaM4","xMgM4","xFeM4","xNaM4","xSiT1","xAlT1","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 20.0;
    SS_ref_db.W[1] = 25.0;
    SS_ref_db.W[2] = 65.0;
    SS_ref_db.W[3] = 45.0;
    SS_ref_db.W[4] = 75.0;
    SS_ref_db.W[5] = 57.0;
    SS_ref_db.W[6] = 63.0;
    SS_ref_db.W[7] = 52.0;
    SS_ref_db.W[8] = 30.0;
    SS_ref_db.W[9] = 85.0;
    SS_ref_db.W[10] = -40.0;
    SS_ref_db.W[11] = 25.0;
    SS_ref_db.W[12] = 70.0;
    SS_ref_db.W[13] = 80.0;
    SS_ref_db.W[14] = 70.0;
    SS_ref_db.W[15] = 72.5;
    SS_ref_db.W[16] = 20.0;
    SS_ref_db.W[17] = -40.0;
    SS_ref_db.W[18] = 35.0;
    SS_ref_db.W[19] = 50.0;
    SS_ref_db.W[20] = 90.0;
    SS_ref_db.W[21] = 106.7;
    SS_ref_db.W[22] = 94.8;
    SS_ref_db.W[23] = 94.8;
    SS_ref_db.W[24] = 40.0;
    SS_ref_db.W[25] = 8.00;
    SS_ref_db.W[26] = 15.0;
    SS_ref_db.W[27] = 100.;
    SS_ref_db.W[28] = 113.5;
    SS_ref_db.W[29] = 100.;
    SS_ref_db.W[30] = 111.2;
    SS_ref_db.W[31] = 0.0;
    SS_ref_db.W[32] = 54.0;
    SS_ref_db.W[33] = 75.0;
    SS_ref_db.W[34] = 33.0;
    SS_ref_db.W[35] = 18.0;
    SS_ref_db.W[36] = 23.0;
    SS_ref_db.W[37] = 80.0;
    SS_ref_db.W[38] = 87.0;
    SS_ref_db.W[39] = 100.;
    SS_ref_db.W[40] = 12.0;
    SS_ref_db.W[41] = 8.00;
    SS_ref_db.W[42] = 91.0;
    SS_ref_db.W[43] = 96.0;
    SS_ref_db.W[44] = 65.0;
    SS_ref_db.W[45] = 20.0;
    SS_ref_db.W[46] = 80.0;
    SS_ref_db.W[47] = 94.0;
    SS_ref_db.W[48] = 95.0;
    SS_ref_db.W[49] = 90.0;
    SS_ref_db.W[50] = 94.0;
    SS_ref_db.W[51] = 95.0;
    SS_ref_db.W[52] = 50.0;
    SS_ref_db.W[53] = 50.0;
    SS_ref_db.W[54] = 35.0;
    
    SS_ref_db.v[0] = 1.00;
    SS_ref_db.v[1] = 1.50;
    SS_ref_db.v[2] = 1.70;
    SS_ref_db.v[3] = 0.800;
    SS_ref_db.v[4] = 1.00;
    SS_ref_db.v[5] = 1.00;
    SS_ref_db.v[6] = 1.00;
    SS_ref_db.v[7] = 1.00;
    SS_ref_db.v[8] = 0.800;
    SS_ref_db.v[9] = 1.70;
    SS_ref_db.v[10] = 1.50;
    
    
    em_data tr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data ts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ts", 
    										"equilibrium"	);
    
    em_data parg_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"parg", 
    										"equilibrium"	);
    
    em_data gl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data cumm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cumm", 
    										"equilibrium"	);
    
    em_data grun_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"grun", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data dsp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"dsp", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= tr_eq.gb;
    SS_ref_db.gbase[1] 		= ts_eq.gb + 10.0;
    SS_ref_db.gbase[2] 		= parg_eq.gb - 10.0;
    SS_ref_db.gbase[3] 		= gl_eq.gb - 3.0;
    SS_ref_db.gbase[4] 		= cumm_eq.gb;
    SS_ref_db.gbase[5] 		= grun_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= 0.428571428571429*cumm_eq.gb + 0.571428571428571*grun_eq.gb - 11.2;
    SS_ref_db.gbase[7] 		= 0.285714285714286*cumm_eq.gb + 0.714285714285714*grun_eq.gb - 13.8;
    SS_ref_db.gbase[8] 		= andr_eq.gb + gl_eq.gb -gr_eq.gb;
    SS_ref_db.gbase[9] 		= 0.02*SS_ref_db.T + mu_eq.gb -pa_eq.gb + parg_eq.gb - 7.06;
    SS_ref_db.gbase[10] 		= -2.0*dsp_eq.gb + 2.0*ru_eq.gb + ts_eq.gb + 95.0;
    
    SS_ref_db.ElShearMod[0] 	= tr_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ts_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gl_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= cumm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.428571428571429*cumm_eq.ElShearMod + 0.571428571428571*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.285714285714286*cumm_eq.ElShearMod + 0.714285714285714*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= andr_eq.ElShearMod + gl_eq.ElShearMod -gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= mu_eq.ElShearMod -pa_eq.ElShearMod + parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -2.0*dsp_eq.ElShearMod + 2.0*ru_eq.ElShearMod + ts_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= tr_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ts_eq.C[i];
        SS_ref_db.Comp[2][i] 	= parg_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gl_eq.C[i];
        SS_ref_db.Comp[4][i] 	= cumm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= grun_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.428571428571429*cumm_eq.C[i] + 0.571428571428571*grun_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.285714285714286*cumm_eq.C[i] + 0.714285714285714*grun_eq.C[i];
        SS_ref_db.Comp[8][i] 	= andr_eq.C[i] + gl_eq.C[i] -gr_eq.C[i];
        SS_ref_db.Comp[9][i] 	= mu_eq.C[i] -pa_eq.C[i] + parg_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -2.0*dsp_eq.C[i] + 2.0*ru_eq.C[i] + ts_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = -1.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = -1.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    


	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 		//TiO2
		SS_ref_db.z_em[10]          = 0.0;
        SS_ref_db.d_em[10]          = 1.0;
		SS_ref_db.bounds_ref[7][0]  = 0.0;
		SS_ref_db.bounds_ref[7][1]  = 0.0;
	}
	/* pin: glm+mrb (Na2O). p[glm]=x2-x6, p[mrb]=x6 (px_mb_amp), so p[glm]+p[mrb]=x2 -
	   pinning x2("z") alone only zeroes that SUM (near-cancellation, not each individually
	   0). x6("f") must ALSO be pinned - same variable the O check above already pins,
	   reused here as an independent trigger. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;      /* glm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[8]          = 0.0;      /* mrb */
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}
	/* prgm/kprg (Na2O+K2O, product-coupled): p[prgm]=x3*(1-x4), p[kprg]=x3*x4 (px_mb_amp).
	   x3("a") is total pargasite-site occupancy, x4("k") is the K/(Na+K) split within it -
	   x4 appears nowhere else, so unlike glm/mrb this pair IS cleanly pinnable, just needs
	   the right variable/direction depending on which of Na2O/K2O (or both) are zero:
	   - both zero: pin x3=0, killing both prgm and kprg regardless of x4.
	   - only Na2O=0: pin x4=1 (all pargasite-site K, none Na) -> prgm=x3*(1-1)=0, kprg free.
	   - only K2O=0: pin x4=0 (all pargasite-site Na, none K) -> kprg=x3*0=0, prgm free. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* prgm */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.z_em[9]          = 0.0;      /* kprg */
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* prgm */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 1.0;
		SS_ref_db.bounds_ref[4][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;      /* kprg */
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* penalty: any endmember carrying CaO - tr (em0) is amp's own baseline/reference
	   endmember, unconditionally calcic, so unpinnable; tsm/prgm/kprg/tts also carry Ca. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}

    /* this lists the index of the order variables */
    // SS_ref_db.orderVar      = 1;
    // SS_ref_db.idOrderVar[8] = -1.0;
    // SS_ref_db.idOrderVar[9] = -1.0;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_aug
*/
SS_ref G_SS_mb_aug_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"aug_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"di","cenh","cfs","jdm","acmm","ocats","dcats","fmc"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","z","j","Qfm","Qa1"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xMgM2","xFeM2","xCaM2","xNaM2","xSiT1","xAlT1","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 29.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[1] = 25.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[2] = 26.0;
    SS_ref_db.W[3] = 21.0;
    SS_ref_db.W[4] = 12.3 - 0.01*SS_ref_db.P;
    SS_ref_db.W[5] = 12.3 - 0.01*SS_ref_db.P;
    SS_ref_db.W[6] = 20.6 - 0.03*SS_ref_db.P;
    SS_ref_db.W[7] = 2.30;
    SS_ref_db.W[8] = 50.0;
    SS_ref_db.W[9] = 62.0;
    SS_ref_db.W[10] = 45.7 - 0.29*SS_ref_db.P;
    SS_ref_db.W[11] = 45.7 - 0.29*SS_ref_db.P;
    SS_ref_db.W[12] = 4.00;
    SS_ref_db.W[13] = 60.0;
    SS_ref_db.W[14] = 58.0;
    SS_ref_db.W[15] = 48.0;
    SS_ref_db.W[16] = 48.0;
    SS_ref_db.W[17] = 3.50;
    SS_ref_db.W[18] = 5.00;
    SS_ref_db.W[19] = 40.0;
    SS_ref_db.W[20] = 40.0;
    SS_ref_db.W[21] = 40.0;
    SS_ref_db.W[22] = 35.0;
    SS_ref_db.W[23] = 35.0;
    SS_ref_db.W[24] = 60.0;
    SS_ref_db.W[25] = 0.01*SS_ref_db.P + 3.8;
    SS_ref_db.W[26] = 50.0;
    SS_ref_db.W[27] = 50.0;
    
    SS_ref_db.v[0] = 1.20;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 1.00;
    SS_ref_db.v[3] = 1.20;
    SS_ref_db.v[4] = 1.20;
    SS_ref_db.v[5] = 1.90;
    SS_ref_db.v[6] = 1.90;
    SS_ref_db.v[7] = 1.00;
    
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data cats_or 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"ordered"	);
    
    SS_ref_db.gbase[0] 		= di_eq.gb;
    SS_ref_db.gbase[1] 		= 0.048*SS_ref_db.P - 0.002*SS_ref_db.T + en_eq.gb + 3.5;
    SS_ref_db.gbase[2] 		= 0.045*SS_ref_db.P - 0.002*SS_ref_db.T + fs_eq.gb + 2.1;
    SS_ref_db.gbase[3] 		= jd_eq.gb + 2.0;
    SS_ref_db.gbase[4] 		= acm_eq.gb - 5.0;
    SS_ref_db.gbase[5] 		= cats_or.gb;
    SS_ref_db.gbase[6] 		= 0.01*SS_ref_db.P - 0.002882*SS_ref_db.T + cats_or.gb + 3.8;
    SS_ref_db.gbase[7] 		= 0.0465*SS_ref_db.P - 0.002*SS_ref_db.T + 0.5*en_eq.gb + 0.5*fs_eq.gb - 1.6;
    
    SS_ref_db.ElShearMod[0] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= acm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= cats_or.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= cats_or.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= di_eq.C[i];
        SS_ref_db.Comp[1][i] 	= en_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[4][i] 	= acm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= cats_or.C[i];
        SS_ref_db.Comp[6][i] 	= cats_or.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* pin: acmm+jdm (Na2O). p[acmm]=x2, p[jdm]=x4-x2 (px_mb_aug), so acmm needs Na AND O
	   (sodic-ferric pyroxene) - already zeroed by the O check above via x2=0, reused here
	   as an independent trigger. jdm additionally needs x4=0 to vanish once x2=0. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;      /* acmm */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;      /* jdm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* pin: di+ocats+dcats (CaO). p[di]=x3-x1, p[dcats]=x1-x6, p[ocats]=x6 (px_mb_aug), so
	   di+dcats+ocats=x3 - a 3-way entangled group. Pinning x1=0, x3=0, x6=0 together zeroes
	   each individually (verified algebraically): di=x3-x1=0, dcats=x1-x6=0, ocats=x6=0.
	   Safe for cfs/cenh/jdm/fmc (the only other endmembers referencing x1/x3/x6): those
	   references are all additive/product cross-terms, not bare factors, so they just lose
	   a term rather than being incorrectly zeroed. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;      /* di */
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;      /* x1 = "y" */
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;      /* x3 = "z" */
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[5]          = 0.0;      /* ocats */
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.z_em[6]          = 0.0;      /* dcats */
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;      /* x6 = "Qa1" */
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_dio
*/
SS_ref G_SS_mb_dio_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"dio_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"jd","di","hed","acmm","om","cfm","jac"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","j","t","c","Qaf","Qfm"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1m","xFeM1m","xFe3M1m","xAlM1m","xMgM1a","xFeM1a","xFe3M1a","xAlM1a","xNaM2c","xCaM2c","xNaM2n","xCaM2n"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 26.0;
    SS_ref_db.W[1] = 24.0;
    SS_ref_db.W[2] = 5.00;
    SS_ref_db.W[3] = 15.5;
    SS_ref_db.W[4] = 25.2;
    SS_ref_db.W[5] = 3.00;
    SS_ref_db.W[6] = 4.00;
    SS_ref_db.W[7] = 21.0;
    SS_ref_db.W[8] = 15.75;
    SS_ref_db.W[9] = 2.00;
    SS_ref_db.W[10] = 24.65;
    SS_ref_db.W[11] = 20.8;
    SS_ref_db.W[12] = 17.2;
    SS_ref_db.W[13] = 2.00;
    SS_ref_db.W[14] = 24.6;
    SS_ref_db.W[15] = 16.4;
    SS_ref_db.W[16] = 22.2;
    SS_ref_db.W[17] = 3.00;
    SS_ref_db.W[18] = 18.45;
    SS_ref_db.W[19] = 19.5;
    SS_ref_db.W[20] = 24.55;
    
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data hed_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hed", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= jd_eq.gb;
    SS_ref_db.gbase[1] 		= di_eq.gb;
    SS_ref_db.gbase[2] 		= hed_eq.gb;
    SS_ref_db.gbase[3] 		= acm_eq.gb - 7.0;
    SS_ref_db.gbase[4] 		= 0.5*di_eq.gb + 0.5*jd_eq.gb - 2.9;
    SS_ref_db.gbase[5] 		= 0.5*di_eq.gb + 0.5*hed_eq.gb - 1.5;
    SS_ref_db.gbase[6] 		= 0.5*acm_eq.gb + 0.5*jd_eq.gb - 4.5;
    
    SS_ref_db.ElShearMod[0] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hed_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= acm_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*di_eq.ElShearMod + 0.5*jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*di_eq.ElShearMod + 0.5*hed_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*acm_eq.ElShearMod + 0.5*jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= di_eq.C[i];
        SS_ref_db.Comp[2][i] 	= hed_eq.C[i];
        SS_ref_db.Comp[3][i] 	= acm_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*di_eq.C[i] + 0.5*jd_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*di_eq.C[i] + 0.5*hed_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*acm_eq.C[i] + 0.5*jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -0.5+eps;  SS_ref_db.bounds_ref[3][1] = 0.5-eps;
    SS_ref_db.bounds_ref[4][0] = -0.5+eps;  SS_ref_db.bounds_ref[4][1] = 0.5-eps;
    SS_ref_db.bounds_ref[5][0] = -0.5+eps;  SS_ref_db.bounds_ref[5][1] = 0.5-eps;

    if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O				
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	

		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}
    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[3] = -1.0;
    SS_ref_db.idOrderVar[4] = -1.0;
    SS_ref_db.idOrderVar[5] = -1.0;

	/* pin: jd+acmm+om+jac (Na2O). Algebraically jd+acmm+jac=x1-x3 and om=2*x3 (px_mb_dio);
	   pinning x1=0, x3=0, x4=0 together zeroes each individually: jd=-x1*x2+x1-x3-x4=0,
	   acmm=x1*x2-x4=0, om=2*x3=0, jac=2*x4=0 (verified for all x0,x2,x5). x4 is the same
	   variable the O check above already pins, reused as an independent trigger. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;      /* jd */
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;      /* x1 = "j" */
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;      /* acmm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.z_em[4]          = 0.0;      /* om */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;      /* x3 = "c" */
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[6]          = 0.0;      /* jac */
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;      /* x4 = "Qaf", shared trigger with O */
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* pin: di+hed+om+cfm (CaO). Pinning x1 to its UPPER bound (1) and x3=0 together zeroes
	   each individually regardless of x0,x2,x4,x5 (verified algebraically: di=x0*x1-x0*x3-x0
	   -x1*x5-x1-x3*x5-x3+x5+1 -> 0 at x1=1,x3=0; same for hed/om/cfm). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;      /* di */
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;      /* x1 = "j" */
		SS_ref_db.bounds_ref[1][1] = 1.0;
		SS_ref_db.z_em[2]          = 0.0;      /* hed */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.z_em[4]          = 0.0;      /* om */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;      /* x3 = "c" */
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[5]          = 0.0;      /* cfm */
        SS_ref_db.d_em[5]          = 1.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_opx
*/
SS_ref G_SS_mb_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","mgts","fopx","odi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","c","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xFe3M1","xAlM1","xMgM2","xFeM2","xCaM2","xAlT","xSiT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 7.00;
    SS_ref_db.W[1] = 4.00;
    SS_ref_db.W[2] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[3] = 11.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[4] = 0.12*SS_ref_db.P + 32.2;
    SS_ref_db.W[5] = 4.00;
    SS_ref_db.W[6] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[7] = 11.6 - 0.15*SS_ref_db.P;
    SS_ref_db.W[8] = 0.084*SS_ref_db.P + 25.54;
    SS_ref_db.W[9] = 17.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[10] = 15.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[11] = 0.084*SS_ref_db.P + 22.54;
    SS_ref_db.W[12] = 1.00;
    SS_ref_db.W[13] = 75.4 - 0.94*SS_ref_db.P;
    SS_ref_db.W[14] = 73.4 - 0.94*SS_ref_db.P;
    
    SS_ref_db.v[0] = 1.00;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 1.00;
    SS_ref_db.v[3] = 1.00;
    SS_ref_db.v[4] = 1.00;
    SS_ref_db.v[5] = 1.20;
    
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data mgts_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 6.6;
    SS_ref_db.gbase[3] 		= mgts_eq.gb;
    SS_ref_db.gbase[4] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mgts_eq.gb + 2.0;
    SS_ref_db.gbase[5] 		= 0.005*SS_ref_db.P + 0.000211*SS_ref_db.T + di_eq.gb - 0.1;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= di_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= mgts_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mgts_eq.C[i];
        SS_ref_db.Comp[5][i] 	= di_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    

    if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}

	/* pin: odi (CaO) - p[odi]=x3, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_g
*/
SS_ref G_SS_mb_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"py","alm","gr","kho"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","z","f"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgX","xFeX","xCaX","xAlY","xFe3Y"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 2.50;
    SS_ref_db.W[1] = 31.0;
    SS_ref_db.W[2] = 5.40;
    SS_ref_db.W[3] = 5.00;
    SS_ref_db.W[4] = 22.6;
    SS_ref_db.W[5] = -15.3;
    
    SS_ref_db.v[0] = 1.00;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 2.70;
    SS_ref_db.v[3] = 1.00;
    
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    SS_ref_db.gbase[2] 		= gr_eq.gb;
    SS_ref_db.gbase[3] 		= andr_eq.gb -gr_eq.gb + py_eq.gb + 27.0;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= andr_eq.ElShearMod -gr_eq.ElShearMod + py_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
        SS_ref_db.Comp[2][i] 	= gr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= andr_eq.C[i] -gr_eq.C[i] + py_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;

	/* pin: gr (CaO) - p[gr]=x1, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}

    if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}


    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_ol
*/
SS_ref G_SS_mb_ol_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ol_H11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"fo","fa"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM","xFeM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 9.00;
    
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= fo_eq.gb;
    SS_ref_db.gbase[1] 		= fa_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= fo_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fa_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= fo_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fa_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_fsp
*/
SS_ref G_SS_mb_fsp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fsp_H22");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ab","an","san"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xKA","xAlTB","xSiTB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = -0.04*SS_ref_db.P - 0.00935*SS_ref_db.T + 14.6;
    SS_ref_db.W[1] = 0.338*SS_ref_db.P - 0.00957*SS_ref_db.T + 24.1;
    SS_ref_db.W[2] = 48.5 - 0.13*SS_ref_db.P;
    
    SS_ref_db.v[0] = 0.674;
    SS_ref_db.v[1] = 0.550;
    SS_ref_db.v[2] = 1.00;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    SS_ref_db.gbase[2] 		= san_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	/* an=p[1]=x0 (CaO), san=p[2]=x1 (K2O), ab=p[0]=1-x0-x1 (Na2O, baseline - no bare pin).
	   A soft penalty alone cannot force the ab baseline exactly to 0 (NLopt just
	   settles at a small nonzero residual) - it only works combined with a bound
	   that clamps the OTHER variable to the opposite extreme (1), making x0+x1=1
	   exact. CaO=Na2O=0 forces x0=0 (an) AND x1=1 (san pure); K2O=Na2O=0 forces
	   x1=0 (san) AND x0=1 (an pure). All-three-zero has no valid corner at all
	   (p[0]+p[1]+p[2]=1 always) - handled as a whole-phase disable in the dispatch
	   table. Only CaO!=0 && K2O!=0 && Na2O==0 has no exact pin available (x0+x1=1
	   is a linear constraint, not a box constraint) - kept on the soft penalty
	   (documented residual-leak limitation). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;
		SS_ref_db.bounds_ref[1][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	else {
		/* pin: an (CaO) - p[an]=x0, single var, clean */
		if (z_b.bulk_rock[z_b.CaO_id] == 0.){
			SS_ref_db.z_em[1]          = 0.0;
			SS_ref_db.d_em[1]          = 1.0;
			SS_ref_db.bounds_ref[0][0] = 0.0;
			SS_ref_db.bounds_ref[0][1] = 0.0;
		}
		/* pin: san (K2O) - p[san]=x1, single var, clean */
		if (z_b.bulk_rock[z_b.K2O_id] == 0.){
			SS_ref_db.z_em[2]          = 0.0;
			SS_ref_db.d_em[2]          = 1.0;
			SS_ref_db.bounds_ref[1][0] = 0.0;
			SS_ref_db.bounds_ref[1][1] = 0.0;
		}
		/* penalty: ab (Na2O, baseline, unpinnable in this branch) - p[ab]=1-x0-x1 */
		if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
			double na_penalty_coeff = 1.0e6;
			for (i = 0; i < n_em; i++){
				SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
			}
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_abc
*/
SS_ref G_SS_mb_abc_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"abc_H11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"abm","anm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 3.40;
    
    SS_ref_db.v[0] = 0.640;
    SS_ref_db.v[1] = 1.00;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 0.002*SS_ref_db.T + ab_eq.gb - 1.746;
    SS_ref_db.gbase[1] 		= an_eq.gb + 10.0;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

	/* abc is a 2-endmember complementary binary (like fper's per/wu): p[abm]=1-x0, p[anm]=x0.
	   Both directions cleanly pinnable via the single variable x0. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		/* pin: anm (CaO) - p[anm]=x0 */
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		/* pin: abm (Na2O) - p[abm]=1-x0, forcing x0 to its upper bound zeroes it (only one
		   other endmember, same class as fper/mb_spl's inverted pins) */
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_k4tr
*/
SS_ref G_SS_mb_k4tr_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fsp_H22");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ab","an","san"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"na","ca"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xKA","xAlTB","xSiTB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = -0.04*SS_ref_db.P - 0.00935*SS_ref_db.T + 14.6;
    SS_ref_db.W[1] = 0.338*SS_ref_db.P - 0.00957*SS_ref_db.T + 24.1;
    SS_ref_db.W[2] = 48.5 - 0.13*SS_ref_db.P;
    
    SS_ref_db.v[0] = 0.674;
    SS_ref_db.v[1] = 0.550;
    SS_ref_db.v[2] = 1.00;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    SS_ref_db.gbase[2] 		= san_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_spl
*/
SS_ref G_SS_mb_spl_function(SS_ref SS_ref_db, char* research_group, int EM_database, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"spl_W02");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"herc","sp","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };

    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };

    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xAl","xTi","xMg","xFe2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 0.0;
    SS_ref_db.W[1] = 27.;
    SS_ref_db.W[2] = 30.;
    
    
    em_data herc_eq 		= get_em_data(		research_group, EM_database, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"equilibrium"	);
    
    em_data sp_eq 		= get_em_data(		research_group, EM_database, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"equilibrium"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_database, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= herc_eq.gb;
    SS_ref_db.gbase[1] 		= sp_eq.gb;
    SS_ref_db.gbase[2] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= herc_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= herc_eq.C[i];
        SS_ref_db.Comp[1][i] 	= sp_eq.C[i];
        SS_ref_db.Comp[2][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    

	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 	    //TiO2			
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0; 
		SS_ref_db.bounds_ref[1][1] = 1.0;	
	}


    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mb_sp
*/
SS_ref G_SS_mb_sp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"sp_W02");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"herc","sp","mt","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xAl","xFe3","xTi","xMg","xFe2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 0.0;
    SS_ref_db.W[1] = 18.5;
    SS_ref_db.W[2] = 27.0;
    SS_ref_db.W[3] = 40.0;
    SS_ref_db.W[4] = 30.0;
    SS_ref_db.W[5] = 0.0;
    
    
    em_data herc_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"equilibrium"	);
    
    em_data sp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"equilibrium"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= herc_eq.gb;
    SS_ref_db.gbase[1] 		= sp_eq.gb;
    SS_ref_db.gbase[2] 		= mt_eq.gb;
    SS_ref_db.gbase[3] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= herc_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= herc_eq.C[i];
        SS_ref_db.Comp[1][i] 	= sp_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[3][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    
	/* NOTE: "sp" (this function) is only ever dispatched when O!=0 - G_SS_mb_EM_function
	   whole-phase-disables it for O==0 and switches to "spl" (the O-free 3-endmember
	   variant) instead. So the old "&& O!=0" guard here was always true when reached
	   (harmless but redundant) - dropped for clarity. No O-specific pin/penalty is needed
	   in this function at all: mt (the O-bearing endmember) is only ever evaluated in the
	   O!=0 regime. */
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 		//TiO2 - p[usp]=x2, bare, single var, clean
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0]  = 0.0;
		SS_ref_db.bounds_ref[2][1]  = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_ilm
*/
SS_ref G_SS_mb_ilm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilm_W00");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","dhem"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFe2A","xTiA","xFe3A","xFe2B","xTiB","xFe3B"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
  
    SS_ref_db.W[0] = 15.6;
    SS_ref_db.W[1] = 26.6;
    SS_ref_db.W[2] = 11.0;
    
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"disordered"	);
    
    SS_ref_db.gbase[0] 		= 0.009426*SS_ref_db.T + ilm_di.gb - 13.6075;
    SS_ref_db.gbase[1] 		= -0.0021*SS_ref_db.T + ilm_di.gb + 1.9928;
    SS_ref_db.gbase[2] 		= hem_di.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_di.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_di.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = -1.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O				
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0; 
		SS_ref_db.bounds_ref[0][1] = 1.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 		//TiO2	
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	

		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[1] = -1.0;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_ilmm
*/
SS_ref G_SS_mb_ilmm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilmm_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","dhem","geik"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"c","t","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeA","xTiA","xMgA","xFe3A","xFeB","xTiB","xFe3B"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 15.6;
    SS_ref_db.W[1] = 26.6;
    SS_ref_db.W[2] = 4.00;
    SS_ref_db.W[3] = 11.0;
    SS_ref_db.W[4] = 4.00;
    SS_ref_db.W[5] = 36.0;
    
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"disordered"	);
    
    em_data geik_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 0.009426*SS_ref_db.T + ilm_di.gb - 13.6075;
    SS_ref_db.gbase[1] 		= -0.0021*SS_ref_db.T + ilm_di.gb + 1.9928;
    SS_ref_db.gbase[2] 		= hem_di.gb;
    SS_ref_db.gbase[3] 		= geik_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_di.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= geik_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_di.C[i];
        SS_ref_db.Comp[3][i] 	= geik_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    
	/* NOTE: ilmm is only ever dispatched when TiO2!=0 (G_SS_mb_EM_function whole-phase-
	   disables it whenever TiO2==0, alongside "ilm" - the two are mutually-exclusive
	   variants selected by gv.mbIlm). So no TiO2 pin is needed here at all - oilm/dilm/geik
	   (the Ti-bearing endmembers) are only ever evaluated in the TiO2!=0 regime. */
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_ep
*/
SS_ref G_SS_mb_ep_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ep_H11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"cz","ep","fep"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"f","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeM1","xAlM1","xFeM3","xAlM3"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 1.00;
    SS_ref_db.W[1] = 3.00;
    SS_ref_db.W[2] = 1.00;
    
    
    em_data cz_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cz", 
    										"equilibrium"	);
    
    em_data ep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ep", 
    										"equilibrium"	);
    
    em_data fep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fep", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= cz_eq.gb;
    SS_ref_db.gbase[1] 		= ep_eq.gb;
    SS_ref_db.gbase[2] 		= fep_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= cz_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ep_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fep_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= cz_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ep_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fep_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = -0.5+eps;  SS_ref_db.bounds_ref[1][1] = 0.5-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O			
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_bi
*/
SS_ref G_SS_mb_bi_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"bi_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"phl","annm","obi","east","tbi","fbi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","t","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xFeM3","xFe3M3","xTiM3","xAlM3","xMgM12","xFeM12","xSiT","xAlT","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.0;
    SS_ref_db.W[1] = 4.00;
    SS_ref_db.W[2] = 10.0;
    SS_ref_db.W[3] = 30.0;
    SS_ref_db.W[4] = 8.00;
    SS_ref_db.W[5] = 8.00;
    SS_ref_db.W[6] = 15.0;
    SS_ref_db.W[7] = 32.0;
    SS_ref_db.W[8] = 13.6;
    SS_ref_db.W[9] = 7.00;
    SS_ref_db.W[10] = 24.0;
    SS_ref_db.W[11] = 5.60;
    SS_ref_db.W[12] = 40.0;
    SS_ref_db.W[13] = 1.00;
    SS_ref_db.W[14] = 40.0;
    
    
    em_data phl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"phl", 
    										"equilibrium"	);
    
    em_data ann_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ann", 
    										"equilibrium"	);
    
    em_data east_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"east", 
    										"equilibrium"	);
    
    em_data br_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"br", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= phl_eq.gb;
    SS_ref_db.gbase[1] 		= ann_eq.gb - 3.0;
    SS_ref_db.gbase[2] 		= 1.0/3.0*ann_eq.gb + 2.0/3.0*phl_eq.gb - 3.0;
    SS_ref_db.gbase[3] 		= east_eq.gb;
    SS_ref_db.gbase[4] 		= -br_eq.gb + phl_eq.gb + ru_eq.gb + 55.0;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb + east_eq.gb - 0.5*gr_eq.gb - 3.0;
    
    SS_ref_db.ElShearMod[0] 	= phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ann_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 1.0/3.0*ann_eq.ElShearMod + 2.0/3.0*phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= east_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -br_eq.ElShearMod + phl_eq.ElShearMod + ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod + east_eq.ElShearMod - 0.5*gr_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= phl_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ann_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 1.0/3.0*ann_eq.C[i] + 2.0/3.0*phl_eq.C[i];
        SS_ref_db.Comp[3][i] 	= east_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -br_eq.C[i] + phl_eq.C[i] + ru_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] + east_eq.C[i] - 0.5*gr_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O				
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 		//TiO2	
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0]  = 0.0; 
		SS_ref_db.bounds_ref[3][1]  = 0.0;	
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_mu
*/
SS_ref G_SS_mb_mu_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mu_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mu","cel","fcel","pa","mam","fmu"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","n","c"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xKA","xNaA","xCaA","xMgM2A","xFeM2A","xAlM2A","xAlM2B","xFe3M2B","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 0.2*SS_ref_db.P;
    SS_ref_db.W[1] = 0.2*SS_ref_db.P;
    SS_ref_db.W[2] = 0.353*SS_ref_db.P + 0.0034*SS_ref_db.T + 10.12;
    SS_ref_db.W[3] = 35.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[7] = 50.0;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[10] = 50.0;
    SS_ref_db.W[11] = 0.0;
    SS_ref_db.W[12] = 15.0;
    SS_ref_db.W[13] = 30.0;
    SS_ref_db.W[14] = 35.0;
    
    SS_ref_db.v[0] = 0.630;
    SS_ref_db.v[1] = 0.630;
    SS_ref_db.v[2] = 0.630;
    SS_ref_db.v[3] = 0.370;
    SS_ref_db.v[4] = 0.630;
    SS_ref_db.v[5] = 0.630;
    
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data cel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cel", 
    										"equilibrium"	);
    
    em_data fcel_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcel", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data ma_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ma", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mu_eq.gb;
    SS_ref_db.gbase[1] 		= cel_eq.gb;
    SS_ref_db.gbase[2] 		= fcel_eq.gb;
    SS_ref_db.gbase[3] 		= pa_eq.gb;
    SS_ref_db.gbase[4] 		= ma_eq.gb + 5.0;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mu_eq.gb + 25.0;
    
    SS_ref_db.ElShearMod[0] 	= mu_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= cel_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fcel_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= pa_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= ma_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mu_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mu_eq.C[i];
        SS_ref_db.Comp[1][i] 	= cel_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fcel_eq.C[i];
        SS_ref_db.Comp[3][i] 	= pa_eq.C[i];
        SS_ref_db.Comp[4][i] 	= ma_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mu_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O				
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	/* pin: pa (Na2O) - p[pa]=x3, single var, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* pin: mam (CaO) - p[mam]=x4, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* penalty: mu/cel/fcel (K2O) - all carry K on the interlayer site; mu (baseline) is
	   unpinnable, cel/fcel entangled via product x0*x1 - loop over every endmember rather
	   than hand-picking indices (pa/mam naturally carry Comp[][K2O_id]=0). */
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		double k_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += k_penalty_coeff * SS_ref_db.Comp[i][z_b.K2O_id];
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_chl
*/
SS_ref G_SS_mb_chl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"chl_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"clin","afchl","ames","daph","ochl1","ochl4","f3clin"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","QAl","Q1","Q4"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xMgM23","xFeM23","xMgM4","xFeM4","xFe3M4","xAlM4","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 17.0;
    SS_ref_db.W[1] = 17.0;
    SS_ref_db.W[2] = 20.0;
    SS_ref_db.W[3] = 30.0;
    SS_ref_db.W[4] = 21.0;
    SS_ref_db.W[5] = 2.00;
    SS_ref_db.W[6] = 16.0;
    SS_ref_db.W[7] = 37.0;
    SS_ref_db.W[8] = 20.0;
    SS_ref_db.W[9] = 4.00;
    SS_ref_db.W[10] = 15.0;
    SS_ref_db.W[11] = 30.0;
    SS_ref_db.W[12] = 29.0;
    SS_ref_db.W[13] = 13.0;
    SS_ref_db.W[14] = 19.0;
    SS_ref_db.W[15] = 18.0;
    SS_ref_db.W[16] = 33.0;
    SS_ref_db.W[17] = 22.0;
    SS_ref_db.W[18] = 24.0;
    SS_ref_db.W[19] = 28.6;
    SS_ref_db.W[20] = 19.0;
    
    
    em_data clin_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"clin", 
    										"equilibrium"	);
    
    em_data afchl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"afchl", 
    										"equilibrium"	);
    
    em_data ames_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ames", 
    										"equilibrium"	);
    
    em_data daph_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"daph", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= clin_eq.gb;
    SS_ref_db.gbase[1] 		= afchl_eq.gb;
    SS_ref_db.gbase[2] 		= ames_eq.gb;
    SS_ref_db.gbase[3] 		= daph_eq.gb;
    SS_ref_db.gbase[4] 		= afchl_eq.gb -clin_eq.gb + daph_eq.gb + 3.0;
    SS_ref_db.gbase[5] 		= afchl_eq.gb - 0.2*clin_eq.gb + 0.2*daph_eq.gb + 2.4;
    SS_ref_db.gbase[6] 		= 0.5*andr_eq.gb + clin_eq.gb - 0.5*gr_eq.gb + 2.0;
    
    SS_ref_db.ElShearMod[0] 	= clin_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= afchl_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= ames_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= afchl_eq.ElShearMod -clin_eq.ElShearMod + daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= afchl_eq.ElShearMod - 0.2*clin_eq.ElShearMod + 0.2*daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*andr_eq.ElShearMod + clin_eq.ElShearMod - 0.5*gr_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= clin_eq.C[i];
        SS_ref_db.Comp[1][i] 	= afchl_eq.C[i];
        SS_ref_db.Comp[2][i] 	= ames_eq.C[i];
        SS_ref_db.Comp[3][i] 	= daph_eq.C[i];
        SS_ref_db.Comp[4][i] 	= afchl_eq.C[i] -clin_eq.C[i] + daph_eq.C[i];
        SS_ref_db.Comp[5][i] 	= afchl_eq.C[i] - 0.2*clin_eq.C[i] + 0.2*daph_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*andr_eq.C[i] + clin_eq.C[i] - 0.5*gr_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O				
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mb_oamp
*/
SS_ref G_SS_mb_oamp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"oamp_D12");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"anth","ged","ompa","omgl","otr","fanth","omrb","amoa","amob"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","c","f","q1","q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xvA","xNaA","xCaM4","xNaM4","xMgM4","xFeM4","xMgM13","xFeM13","xAlM2","xFe3M2","xMgM2","xFeM2","xAlT1","xSiT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 25.;
    SS_ref_db.W[1] = 25.;
    SS_ref_db.W[2] = 65.;
    SS_ref_db.W[3] = 45.;
    SS_ref_db.W[4] = 33.;
    SS_ref_db.W[5] = 52.;
    SS_ref_db.W[6] = 18.;
    SS_ref_db.W[7] = 23.;
    SS_ref_db.W[8] = -40.;
    SS_ref_db.W[9] = 25.;
    SS_ref_db.W[10] = 70.;
    SS_ref_db.W[11] = 39.5;
    SS_ref_db.W[12] = 20.;
    SS_ref_db.W[13] = 29.;
    SS_ref_db.W[14] = 34.6;
    SS_ref_db.W[15] = 50.;
    SS_ref_db.W[16] = 90.;
    SS_ref_db.W[17] = 45.;
    SS_ref_db.W[18] = 40.;
    SS_ref_db.W[19] = 33.2;
    SS_ref_db.W[20] = 36.;
    SS_ref_db.W[21] = 65.;
    SS_ref_db.W[22] = 81.2;
    SS_ref_db.W[23] = 0.0;
    SS_ref_db.W[24] = 65.5;
    SS_ref_db.W[25] = 78.4;
    SS_ref_db.W[26] = 75.;
    SS_ref_db.W[27] = 52.;
    SS_ref_db.W[28] = 57.;
    SS_ref_db.W[29] = 63.;
    SS_ref_db.W[30] = 65.;
    SS_ref_db.W[31] = 12.;
    SS_ref_db.W[32] = 8.0;
    SS_ref_db.W[33] = 52.;
    SS_ref_db.W[34] = 63.;
    SS_ref_db.W[35] = 20.;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.5;
    SS_ref_db.v[2] = 1.7;
    SS_ref_db.v[3] = 0.80;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 0.80;
    SS_ref_db.v[7] = 1.0;
    SS_ref_db.v[8] = 1.0;
    
    
    em_data anth_eq 		= get_em_data(	research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"anth", 
    										"equilibrium"	);
    
    em_data ged_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ged", 
    										"equilibrium"	);
    
    em_data tr_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data parg_eq 		= get_em_data(	research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"parg", 
    										"equilibrium"	);
    
    em_data omgl_eq 		= get_em_data(	research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data otr_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data fanth_eq 		= get_em_data(	research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fanth", 
    										"equilibrium"	);
    
    em_data gl_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= anth_eq.gb;
    SS_ref_db.gbase[1] 		= ged_eq.gb + 40.0;
    SS_ref_db.gbase[2] 		= anth_eq.gb + parg_eq.gb -tr_eq.gb + 3.0;
    SS_ref_db.gbase[3] 		= omgl_eq.gb;
    SS_ref_db.gbase[4] 		= otr_eq.gb;
    SS_ref_db.gbase[5] 		= fanth_eq.gb + 7.0;
    SS_ref_db.gbase[6] 		= andr_eq.gb + gl_eq.gb -gr_eq.gb + 33.0;
    SS_ref_db.gbase[7] 		= 0.428571428571429*anth_eq.gb + 0.571428571428571*fanth_eq.gb - 5.5;
    SS_ref_db.gbase[8] 		= 0.285714285714286*anth_eq.gb + 0.714285714285714*fanth_eq.gb - 6.7;
    
    SS_ref_db.ElShearMod[0] 	= anth_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ged_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= anth_eq.ElShearMod + parg_eq.ElShearMod -tr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= omgl_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= otr_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= fanth_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= andr_eq.ElShearMod + gl_eq.ElShearMod -gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.428571428571429*anth_eq.ElShearMod + 0.571428571428571*fanth_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= 0.285714285714286*anth_eq.ElShearMod + 0.714285714285714*fanth_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= anth_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ged_eq.C[i];
        SS_ref_db.Comp[2][i] 	= anth_eq.C[i] + parg_eq.C[i] -tr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= omgl_eq.C[i];
        SS_ref_db.Comp[4][i] 	= otr_eq.C[i];
        SS_ref_db.Comp[5][i] 	= fanth_eq.C[i];
        SS_ref_db.Comp[6][i] 	= andr_eq.C[i] + gl_eq.C[i] -gr_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.428571428571429*anth_eq.C[i] + 0.571428571428571*fanth_eq.C[i];
        SS_ref_db.Comp[8][i] 	= 0.285714285714286*anth_eq.C[i] + 0.714285714285714*fanth_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = -1.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = -1.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;

    if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
        SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
        SS_ref_db.bounds_ref[5][0] = 0.0;
        SS_ref_db.bounds_ref[5][1] = 0.0;
    }
	/* pin: ompa (Na2O) - p[ompa]=x3 ("a"), single var, bare, clean (anth+parg-tr: parg's
	   and tr's CaO cancel exactly, leaving only parg's Na). */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* ompa */
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
		/* pin: omgl+omrb (Na2O). p[omgl]=x2-x5, p[omrb]=x5 (px_mb_oamp), so
		   p[omgl]+p[omrb]=x2 - same combined-pin class as amp's glm/mrb: pinning x2("z")
		   alone only zeroes that sum, x5("f") must ALSO be pinned - same variable the O
		   check above already pins, reused here as an independent trigger. */
		SS_ref_db.z_em[3]          = 0.0;      /* omgl */
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[6]          = 0.0;      /* omrb */
		SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
	/* pin: otr (CaO) - p[otr]=x4 ("c"), single var, bare, clean. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;      /* otr */
		SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mb_ta
*/
SS_ref G_SS_mb_ta_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
     strcpy(SS_ref_db.fName,"ta_EF21");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ta","fta","ota","tap","tats"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xvM1","xMgM1","xFeM1","xMgM23","xFeM23","xAlM23","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 12.;
    SS_ref_db.W[1] = 8.0;
    SS_ref_db.W[2] = 55.;
    SS_ref_db.W[3] = 10.;
    SS_ref_db.W[4] = 4.0;
    SS_ref_db.W[5] = 43.;
    SS_ref_db.W[6] = 16.5;
    SS_ref_db.W[7] = 52.;
    SS_ref_db.W[8] = 12.5;
    SS_ref_db.W[9] = 65.;
    
    
    em_data ta_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ta", 
    										"equilibrium"	);
    
    em_data fta_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fta", 
    										"equilibrium"	);
    
    em_data tap_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tap", 
    										"equilibrium"	);
    
    em_data tats_eq 		= get_em_data(	research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tats", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ta_eq.gb;
    SS_ref_db.gbase[1] 		= fta_eq.gb;
    SS_ref_db.gbase[2] 		= 2.0/3.0*fta_eq.gb + 1.0/3.0*ta_eq.gb - 2.0;
    SS_ref_db.gbase[3] 		= tap_eq.gb;
    SS_ref_db.gbase[4] 		= tats_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ta_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fta_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 2.0/3.0*fta_eq.ElShearMod + 1.0/3.0*ta_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= tap_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= tats_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ta_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fta_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 2.0/3.0*fta_eq.C[i] + 1.0/3.0*ta_eq.C[i];
        SS_ref_db.Comp[3][i] 	= tap_eq.C[i];
        SS_ref_db.Comp[4][i] 	= tats_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    
    return SS_ref_db;
}


/**************************************************************************************/
/**************************************************************************************/
/************************METAPELITE DATABASE (White al., 2011)*************************/
/**************************************************************************************/
/**************************************************************************************/

/**
   retrieve reference thermodynamic data for mp_liq
*/
SS_ref G_SS_mp_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"liq_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"q4L","abL","kspL","anL","slL","fo2L","fa2L","h2oL"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"q","fsp","na","an","ol","x","h2o"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"fac","pq","xab","xksp","pan","psil","pol","xFe","xMg","ph2o"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 12.0 - 0.4*SS_ref_db.P;
        SS_ref_db.W[1] = -0.5*SS_ref_db.P - 2.0;
        SS_ref_db.W[2] = 5.0;
        SS_ref_db.W[3] = 12.0;
        SS_ref_db.W[4] = 12.0 - 0.4*SS_ref_db.P;
        SS_ref_db.W[5] = 14.0;
        SS_ref_db.W[6] = 17.0 - 0.5*SS_ref_db.P;
        SS_ref_db.W[7] = 3.0*SS_ref_db.P - 6.0;
        SS_ref_db.W[8] = 0.0;
        SS_ref_db.W[9] = 12.0;
        SS_ref_db.W[10] = 10.0;
        SS_ref_db.W[11] = 2.0;
        SS_ref_db.W[12] = -0.3*SS_ref_db.P - 1.5;
        SS_ref_db.W[13] = -SS_ref_db.P;
        SS_ref_db.W[14] = 12.0;
        SS_ref_db.W[15] = 12.0;
        SS_ref_db.W[16] = 12.0;
        SS_ref_db.W[17] = 9.5 - 0.3*SS_ref_db.P;
        SS_ref_db.W[18] = 0.0;
        SS_ref_db.W[19] = 0.0;
        SS_ref_db.W[20] = 0.0;
        SS_ref_db.W[21] = 7.5 - 0.5*SS_ref_db.P;
        SS_ref_db.W[22] = 12.0;
        SS_ref_db.W[23] = 12.0;
        SS_ref_db.W[24] = 11.0;
        SS_ref_db.W[25] = 18.0;
        SS_ref_db.W[26] = 11.0- 0.5*SS_ref_db.P;
        SS_ref_db.W[27] = 12.0;
    }
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data kspL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data anL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"anL", 
    										"equilibrium"	);
    
    em_data silL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data h2oL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"h2oL", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 4.0*qL_eq.gb;
    SS_ref_db.gbase[1] 		= abL_eq.gb;
    SS_ref_db.gbase[2] 		= kspL_eq.gb;
    SS_ref_db.gbase[3] 		= anL_eq.gb;
    SS_ref_db.gbase[4] 		= 1.6*silL_eq.gb - 23.0;
    SS_ref_db.gbase[5] 		= 2.0*foL_eq.gb - 10.0;
    SS_ref_db.gbase[6] 		= -1.3*SS_ref_db.P + 2.0*faL_eq.gb - 9.0;
    SS_ref_db.gbase[7] 		= h2oL_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= 4.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= abL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= kspL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= anL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 1.6*silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= h2oL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= abL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= kspL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= anL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 1.6*silL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= h2oL_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
		SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}

	/* pin: abL+kspL (Na2O/K2O). p[abL]=x1*x2, p[kspL]=x1*(1-x2) - x2 ("na") is the Na/(Na+K)
	   split within the total alkali-feldspar-liquid fraction x1 ("fsp"). x1 appears nowhere
	   else as a bare factor (only a safe additive term in slL's baseline), so when BOTH
	   Na2O=0 and K2O=0 it must be x1 that gets pinned (kills both regardless of x2) -
	   pinning only x2 in that combined case is the dueling-pin bug already caught once in
	   mb's liq (x2=0 from Na2O silently overwritten by x2=1 from K2O). When only ONE of the
	   two oxides is zero, x2 alone is still the clean, correct pin. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;      /* abL */
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;      /* kspL */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		/* pin: abL (Na2O) - forcing x2=0 leaves kspL=x1, abL=0 */
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		/* pin: kspL (K2O) - forcing x2=1 leaves abL=x1, kspL=0 */
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 1.0;
		SS_ref_db.bounds_ref[2][1] = 1.0;
	}
	/* pin: anL (CaO) - p[anL]=x3, single var, bare, clean (no entangled Ca-bearing partner
	   here, unlike mb's liq where wo1L/anoL needed a dual-pin). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_bi
*/
SS_ref G_SS_mp_bi_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"bi_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"phl","annm","obi","east","tbi","fbi","mmbi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","y","f","t","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xMnM3","xFeM3","xFe3M3","xTiM3","xAlM3","xMgM12","xMnM12","xFeM12","xSiT","xAlT","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 12.0;
        SS_ref_db.W[1] = 4.0;
        SS_ref_db.W[2] = 10.0;
        SS_ref_db.W[3] = 30.0;
        SS_ref_db.W[4] = 8.0;
        SS_ref_db.W[5] = 9.0;
        SS_ref_db.W[6] = 8.0;
        SS_ref_db.W[7] = 15.0;
        SS_ref_db.W[8] = 32.0;
        SS_ref_db.W[9] = 13.6;
        SS_ref_db.W[10] = 6.3;
        SS_ref_db.W[11] = 7.0;
        SS_ref_db.W[12] = 24.0;
        SS_ref_db.W[13] = 5.6;
        SS_ref_db.W[14] = 8.1;
        SS_ref_db.W[15] = 40.0;
        SS_ref_db.W[16] = 1.0;
        SS_ref_db.W[17] = 13.0;
        SS_ref_db.W[18] = 40.0;
        SS_ref_db.W[19] = 30.0;
        SS_ref_db.W[20] = 11.6;
    }
    
    em_data phl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"phl", 
    										"equilibrium"	);
    
    em_data ann_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ann", 
    										"equilibrium"	);
    
    em_data east_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"east", 
    										"equilibrium"	);
    
    em_data br_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"br", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data mnbi_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnbi", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= phl_eq.gb;
    SS_ref_db.gbase[1] 		= ann_eq.gb - 3.0;
    SS_ref_db.gbase[2] 		= 1.0/3.0*ann_eq.gb + 2.0/3.0*phl_eq.gb - 3.0;
    SS_ref_db.gbase[3] 		= east_eq.gb;
    SS_ref_db.gbase[4] 		= -br_eq.gb + phl_eq.gb + ru_eq.gb + 55.0;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb + east_eq.gb - 0.5*gr_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= mnbi_eq.gb - 7.89;
    
    SS_ref_db.ElShearMod[0] 	= phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ann_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 1.0/3.0*ann_eq.ElShearMod + 2.0/3.0*phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= east_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -br_eq.ElShearMod + phl_eq.ElShearMod + ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod + east_eq.ElShearMod - 0.5*gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= mnbi_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= phl_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ann_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 1.0/3.0*ann_eq.C[i] + 2.0/3.0*phl_eq.C[i];
        SS_ref_db.Comp[3][i] 	= east_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -br_eq.C[i] + phl_eq.C[i] + ru_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] + east_eq.C[i] - 0.5*gr_eq.C[i];
        SS_ref_db.Comp[6][i] 	= mnbi_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;

 	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}   

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}

 	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}   
	if (z_b.bulk_rock[z_b.FeO_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.z_em[5]          = 0.0;
		SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_cd
*/
SS_ref G_SS_mp_cd_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cd_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"crd","fcrd","hcrd","mncd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","h"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeX","xMgX","xMnX","xH2OH","xvH"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 8.0;
        SS_ref_db.W[1] = 0.0;
        SS_ref_db.W[2] = 6.0;
        SS_ref_db.W[3] = 9.0;
        SS_ref_db.W[4] = 4.0;
        SS_ref_db.W[5] = 6.0;
    }
    
    em_data crd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"crd", 
    										"equilibrium"	);
    
    em_data fcrd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcrd", 
    										"equilibrium"	);
    
    em_data hcrd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hcrd", 
    										"equilibrium"	);
    
    em_data mncrd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mncrd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= crd_eq.gb;
    SS_ref_db.gbase[1] 		= fcrd_eq.gb;
    SS_ref_db.gbase[2] 		= hcrd_eq.gb;
    SS_ref_db.gbase[3] 		= mncrd_eq.gb - 4.21;
    
    SS_ref_db.ElShearMod[0] 	= crd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fcrd_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hcrd_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= mncrd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= crd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fcrd_eq.C[i];
        SS_ref_db.Comp[2][i] 	= hcrd_eq.C[i];
        SS_ref_db.Comp[3][i] 	= mncrd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_chl
*/
SS_ref G_SS_mp_chl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"chl_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"clin","afchl","ames","daph","ochl1","ochl4","f3clin","mmchl"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","m","QAl","Q1","Q4"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xMnM1","xFeM1","xAlM1","xMgM23","xFeM23","xMgM4","xFeM4","xFe3M4","xAlM4","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 17.0;
        SS_ref_db.W[1] = 17.0;
        SS_ref_db.W[2] = 20.0;
        SS_ref_db.W[3] = 30.0;
        SS_ref_db.W[4] = 21.0;
        SS_ref_db.W[5] = 2.0;
        SS_ref_db.W[6] = 6.0;
        SS_ref_db.W[7] = 16.0;
        SS_ref_db.W[8] = 37.0;
        SS_ref_db.W[9] = 20.0;
        SS_ref_db.W[10] = 4.0;
        SS_ref_db.W[11] = 15.0;
        SS_ref_db.W[12] = 23.0;
        SS_ref_db.W[13] = 30.0;
        SS_ref_db.W[14] = 29.0;
        SS_ref_db.W[15] = 13.0;
        SS_ref_db.W[16] = 19.0;
        SS_ref_db.W[17] = 17.0;
        SS_ref_db.W[18] = 18.0;
        SS_ref_db.W[19] = 33.0;
        SS_ref_db.W[20] = 22.0;
        SS_ref_db.W[21] = 4.0;
        SS_ref_db.W[22] = 24.0;
        SS_ref_db.W[23] = 28.6;
        SS_ref_db.W[24] = 19.0;
        SS_ref_db.W[25] = 19.0;
        SS_ref_db.W[26] = 22.0;
        SS_ref_db.W[27] = 8.0;
    }
    
    em_data clin_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"clin", 
    										"equilibrium"	);
    
    em_data afchl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"afchl", 
    										"equilibrium"	);
    
    em_data ames_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ames", 
    										"equilibrium"	);
    
    em_data daph_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"daph", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data mnchl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnchl", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= clin_eq.gb;
    SS_ref_db.gbase[1] 		= afchl_eq.gb;
    SS_ref_db.gbase[2] 		= ames_eq.gb;
    SS_ref_db.gbase[3] 		= daph_eq.gb;
    SS_ref_db.gbase[4] 		= afchl_eq.gb - clin_eq.gb + daph_eq.gb + 3.0;
    SS_ref_db.gbase[5] 		= afchl_eq.gb - 0.2*clin_eq.gb + 0.2*daph_eq.gb + 2.4;
    SS_ref_db.gbase[6] 		= 0.5*andr_eq.gb + clin_eq.gb - 0.5*gr_eq.gb + 2.0;
    SS_ref_db.gbase[7] 		= mnchl_eq.gb - 5.67;
    
    SS_ref_db.ElShearMod[0] 	= clin_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= afchl_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= ames_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= afchl_eq.ElShearMod - clin_eq.ElShearMod + daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= afchl_eq.ElShearMod - 0.2*clin_eq.ElShearMod + 0.2*daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*andr_eq.ElShearMod + clin_eq.ElShearMod - 0.5*gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= mnchl_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= clin_eq.C[i];
        SS_ref_db.Comp[1][i] 	= afchl_eq.C[i];
        SS_ref_db.Comp[2][i] 	= ames_eq.C[i];
        SS_ref_db.Comp[3][i] 	= daph_eq.C[i];
        SS_ref_db.Comp[4][i] 	= afchl_eq.C[i] - clin_eq.C[i] + daph_eq.C[i];
        SS_ref_db.Comp[5][i] 	= afchl_eq.C[i] - 0.2*clin_eq.C[i] + 0.2*daph_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*andr_eq.C[i] + clin_eq.C[i] - 0.5*gr_eq.C[i];
        SS_ref_db.Comp[7][i] 	= mnchl_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = -1.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
    /* this lists the index of the order variables */
    // SS_ref_db.orderVar      = 1;
    // SS_ref_db.idOrderVar[3] = -1.0;
    // SS_ref_db.idOrderVar[4] = -1.0;   
    // SS_ref_db.idOrderVar[5] = -1.0;
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_ctd
*/
SS_ref G_SS_mp_ctd_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ctd_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mctd","fctd","mnct","ctdo"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","f"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xAlM1A","xFe3M1A","xFeM1B","xMgM1B","xMnM1B"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 4.0;
        SS_ref_db.W[1] = 3.0;
        SS_ref_db.W[2] = 1.0;
        SS_ref_db.W[3] = 3.0;
        SS_ref_db.W[4] = 5.0;
        SS_ref_db.W[5] = 4.0;
    }
    
    em_data mctd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mctd", 
    										"equilibrium"	);
    
    em_data fctd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fctd", 
    										"equilibrium"	);
    
    em_data mnctd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnctd", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mctd_eq.gb;
    SS_ref_db.gbase[1] 		= fctd_eq.gb;
    SS_ref_db.gbase[2] 		= mnctd_eq.gb + 0.66;
    SS_ref_db.gbase[3] 		= 0.25*andr_eq.gb - 0.25*gr_eq.gb + mctd_eq.gb + 13.5;
    
    SS_ref_db.ElShearMod[0] 	= mctd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fctd_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mnctd_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.25*andr_eq.ElShearMod - 0.25*gr_eq.ElShearMod + mctd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mctd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fctd_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mnctd_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.25*andr_eq.C[i] - 0.25*gr_eq.C[i] + mctd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_ep
*/
SS_ref G_SS_mp_ep_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ep_H11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"cz","ep","fep"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"f","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeM1","xAlM1","xFeM3","xAlM3"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 1.0;
        SS_ref_db.W[1] = 3.0;
        SS_ref_db.W[2] = 1.0;
    }
    
    em_data cz_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cz", 
    										"equilibrium"	);
    
    em_data ep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ep", 
    										"equilibrium"	);
    
    em_data fep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fep", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= cz_eq.gb;
    SS_ref_db.gbase[1] 		= ep_eq.gb;
    SS_ref_db.gbase[2] 		= fep_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= cz_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ep_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fep_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= cz_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ep_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fep_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = -0.5+eps;  SS_ref_db.bounds_ref[1][1] = 0.5-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
	}
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_g
*/
SS_ref G_SS_mp_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"py","alm","spss","gr","kho"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","z","m","f"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgX","xFeX","xMnX","xCaX","xAlY","xFe3Y"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 2.5;
        SS_ref_db.W[1] = 2.0;
        SS_ref_db.W[2] = 31.0;
        SS_ref_db.W[3] = 5.4;
        SS_ref_db.W[4] = 2.0;
        SS_ref_db.W[5] = 5.0;
        SS_ref_db.W[6] = 22.6;
        SS_ref_db.W[7] = 0.0;
        SS_ref_db.W[8] = 29.4;
        SS_ref_db.W[9] = -15.3;
        
        SS_ref_db.v[0] = 1.0;
        SS_ref_db.v[1] = 1.0;
        SS_ref_db.v[2] = 1.0;
        SS_ref_db.v[3] = 2.7;
        SS_ref_db.v[4] = 1.0;
    }
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    em_data spss_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"spss", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    SS_ref_db.gbase[2] 		= spss_eq.gb;
    SS_ref_db.gbase[3] 		= gr_eq.gb;
    SS_ref_db.gbase[4] 		= andr_eq.gb - gr_eq.gb + py_eq.gb + 27.0;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= spss_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= andr_eq.ElShearMod - gr_eq.ElShearMod + py_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
        SS_ref_db.Comp[2][i] 	= spss_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gr_eq.C[i];
        SS_ref_db.Comp[4][i] 	= andr_eq.C[i] - gr_eq.C[i] + py_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

	/* pin: gr (CaO) - p[gr]=x1, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mb_ilm
*/
SS_ref G_SS_mp_ilm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilm_W00");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","dhem"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFe2A","xTiA","xFe3A","xFe2B","xTiB","xFe3B"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 15.6;
        SS_ref_db.W[1] = 26.6;
        SS_ref_db.W[2] = 11.0;
    }
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"disordered"	);
    
    SS_ref_db.gbase[0] 		= 0.009426*SS_ref_db.T + ilm_di.gb - 13.6075;
    SS_ref_db.gbase[1] 		= -0.0021*SS_ref_db.T + ilm_di.gb + 1.9928;
    SS_ref_db.gbase[2] 		= hem_di.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_di.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_di.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = -1.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 		//TiO2
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;

		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[1] = -1.0;


    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mp_ilmm
*/
SS_ref G_SS_mp_ilmm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilmmn_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","dhem","geik","pnt"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"i","g","m","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeA","xTiA","xMgA","xMnA","xFe3A","xFeB","xTiB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 15.6;
        SS_ref_db.W[1] = 26.6;
        SS_ref_db.W[2] = 4.0;
        SS_ref_db.W[3] = 2.0;
        SS_ref_db.W[4] = 11.0;
        SS_ref_db.W[5] = 4.0;
        SS_ref_db.W[6] = 2.0;
        SS_ref_db.W[7] = 36.0;
        SS_ref_db.W[8] = 25.0;
        SS_ref_db.W[9] = 4.0;
    }
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"disordered"	);
    
    em_data geik_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"equilibrium"	);
    
    em_data pnt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pnt", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 0.009426*SS_ref_db.T + ilm_di.gb - 13.6075;
    SS_ref_db.gbase[1] 		= -0.0021*SS_ref_db.T + ilm_di.gb + 1.9928;
    SS_ref_db.gbase[2] 		= hem_di.gb;
    SS_ref_db.gbase[3] 		= geik_eq.gb;
    SS_ref_db.gbase[4] 		= pnt_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_di.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= geik_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= pnt_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_di.C[i];
        SS_ref_db.Comp[3][i] 	= geik_eq.C[i];
        SS_ref_db.Comp[4][i] 	= pnt_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;


	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0; 
		SS_ref_db.bounds_ref[0][1] = 1.0;	
	}

	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[3] = -1.0;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_ma
*/
SS_ref G_SS_mp_ma_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ma_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mut","celt","fcelt","pat","ma","fmu"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","n","c"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xKA","xNaA","xCaA","xMgM2A","xFeM2A","xAlM2A","xAlM2B","xFe3M2B","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 0.2*SS_ref_db.P;
        SS_ref_db.W[1] = 0.2*SS_ref_db.P;
        SS_ref_db.W[2] = 0.353*SS_ref_db.P + 0.0034*SS_ref_db.T + 10.12;
        SS_ref_db.W[3] = 34.0;
        SS_ref_db.W[4] = 0.0;
        SS_ref_db.W[5] = 0.0;
        SS_ref_db.W[6] = 0.25*SS_ref_db.P + 45.0;
        SS_ref_db.W[7] = 50.0;
        SS_ref_db.W[8] = 0.0;
        SS_ref_db.W[9] = 0.25*SS_ref_db.P + 45.0;
        SS_ref_db.W[10] = 50.0;
        SS_ref_db.W[11] = 0.0;
        SS_ref_db.W[12] = 18.0;
        SS_ref_db.W[13] = 30.0;
        SS_ref_db.W[14] = 35.0;
        
        SS_ref_db.v[0] = 0.63;
        SS_ref_db.v[1] = 0.63;
        SS_ref_db.v[2] = 0.63;
        SS_ref_db.v[3] = 0.37;
        SS_ref_db.v[4] = 0.63;
        SS_ref_db.v[5] = 0.63;
    }
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data cel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cel", 
    										"equilibrium"	);
    
    em_data fcel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcel", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data ma_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ma", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mu_eq.gb + 1.0;
    SS_ref_db.gbase[1] 		= cel_eq.gb + 5.0;
    SS_ref_db.gbase[2] 		= fcel_eq.gb + 5.0;
    SS_ref_db.gbase[3] 		= pa_eq.gb + 4.0;
    SS_ref_db.gbase[4] 		= ma_eq.gb;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mu_eq.gb + 25.0;
    
    SS_ref_db.ElShearMod[0] 	= mu_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= cel_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fcel_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= pa_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= ma_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mu_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mu_eq.C[i];
        SS_ref_db.Comp[1][i] 	= cel_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fcel_eq.C[i];
        SS_ref_db.Comp[3][i] 	= pa_eq.C[i];
        SS_ref_db.Comp[4][i] 	= ma_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mu_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	/* pin: pat (Na2O) - p[pat]=x3, single var, bare, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* pin: ma (CaO, margarite endmember) - p[ma]=x4, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* penalty: mut/cel/fcel (K2O) - all carry K on the interlayer site; mut (baseline) is
	   unpinnable, cel/fcel entangled via product x0*x1 - loop over every endmember rather
	   than hand-picking indices (pat/ma naturally carry Comp[][K2O_id]=0). */
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		double k_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += k_penalty_coeff * SS_ref_db.Comp[i][z_b.K2O_id];
		}
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_mt
*/
SS_ref G_SS_mp_mt_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mt_W00");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"imt","dmt","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xTiM","xFe3M","xFeM","xFe3T","xFeT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 2.4;
        SS_ref_db.W[1] = 1.0;
        SS_ref_db.W[2] = -5.0;
    }
    
    em_data mt_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"disordered"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 0.003166*SS_ref_db.T + mt_di.gb - 1.8595;
    SS_ref_db.gbase[1] 		= -0.001184*SS_ref_db.T + mt_di.gb + 1.3305;
    SS_ref_db.gbase[2] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mt_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= mt_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mt_di.C[i];
        SS_ref_db.Comp[1][i] 	= mt_di.C[i];
        SS_ref_db.Comp[2][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0; 
		SS_ref_db.bounds_ref[0][1] = 1.0;	
	}

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_mu
*/
SS_ref G_SS_mp_mu_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mu_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mut","cel","fcel","pat","ma","fmu"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","n","c"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xKA","xNaA","xCaA","xMgM2A","xFeM2A","xAlM2A","xAlM2B","xFe3M2B","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 0.2*SS_ref_db.P;
        SS_ref_db.W[1] = 0.2*SS_ref_db.P;
        SS_ref_db.W[2] = 0.353*SS_ref_db.P + 0.0034*SS_ref_db.T + 10.12;
        SS_ref_db.W[3] = 35.0;
        SS_ref_db.W[4] = 0.0;
        SS_ref_db.W[5] = 0.0;
        SS_ref_db.W[6] = 0.25*SS_ref_db.P + 45.0;
        SS_ref_db.W[7] = 50.0;
        SS_ref_db.W[8] = 0.0;
        SS_ref_db.W[9] = 0.25*SS_ref_db.P + 45.0;
        SS_ref_db.W[10] = 50.0;
        SS_ref_db.W[11] = 0.0;
        SS_ref_db.W[12] = 15.0;
        SS_ref_db.W[13] = 30.0;
        SS_ref_db.W[14] = 35.0;
        
        SS_ref_db.v[0] = 0.63;
        SS_ref_db.v[1] = 0.63;
        SS_ref_db.v[2] = 0.63;
        SS_ref_db.v[3] = 0.37;
        SS_ref_db.v[4] = 0.63;
        SS_ref_db.v[5] = 0.63;
    }
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data cel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cel", 
    										"equilibrium"	);
    
    em_data fcel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcel", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data ma_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ma", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mu_eq.gb;
    SS_ref_db.gbase[1] 		= cel_eq.gb;
    SS_ref_db.gbase[2] 		= fcel_eq.gb;
    SS_ref_db.gbase[3] 		= pa_eq.gb;
    SS_ref_db.gbase[4] 		= ma_eq.gb + 5.0;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mu_eq.gb + 25.0;
    
    SS_ref_db.ElShearMod[0] 	= mu_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= cel_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fcel_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= pa_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= ma_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mu_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mu_eq.C[i];
        SS_ref_db.Comp[1][i] 	= cel_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fcel_eq.C[i];
        SS_ref_db.Comp[3][i] 	= pa_eq.C[i];
        SS_ref_db.Comp[4][i] 	= ma_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mu_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	/* pin: pat (Na2O) - p[pat]=x3, single var, bare, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* pin: ma (CaO, margarite endmember) - p[ma]=x4, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* penalty: mut/cel/fcel (K2O) - all carry K on the interlayer site; mut (baseline) is
	   unpinnable, cel/fcel entangled via product x0*x1 - loop over every endmember rather
	   than hand-picking indices (pat/ma naturally carry Comp[][K2O_id]=0). */
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		double k_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += k_penalty_coeff * SS_ref_db.Comp[i][z_b.K2O_id];
		}
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_opx
*/
SS_ref G_SS_mp_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","mgts","fopx","mnopx","odi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","y","f","c","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xMnM1","xFe3M1","xAlM1","xMgM2","xFeM2","xMnM2","xCaM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 7.0;
        SS_ref_db.W[1] = 4.0;
        SS_ref_db.W[2] = 13.0 - 0.15*SS_ref_db.P;
        SS_ref_db.W[3] = 11.0 - 0.15*SS_ref_db.P;
        SS_ref_db.W[4] = 5.0;
        SS_ref_db.W[5] = 0.12*SS_ref_db.P + 32.2;
        SS_ref_db.W[6] = 4.0;
        SS_ref_db.W[7] = 13.0 - 0.15*SS_ref_db.P;
        SS_ref_db.W[8] = 11.6 - 0.15*SS_ref_db.P;
        SS_ref_db.W[9] = 4.2;
        SS_ref_db.W[10] = 0.084*SS_ref_db.P + 25.54;
        SS_ref_db.W[11] = 17.0 - 0.15*SS_ref_db.P;
        SS_ref_db.W[12] = 15.0 - 0.15*SS_ref_db.P;
        SS_ref_db.W[13] = 5.1;
        SS_ref_db.W[14] = 0.084*SS_ref_db.P + 22.54;
        SS_ref_db.W[15] = 1.0;
        SS_ref_db.W[16] = 12.0 - 0.15*SS_ref_db.P;
        SS_ref_db.W[17] = 75.4 - 0.94*SS_ref_db.P;
        SS_ref_db.W[18] = 10.6 - 0.15*SS_ref_db.P;
        SS_ref_db.W[19] = 73.4 - 0.94*SS_ref_db.P;
        SS_ref_db.W[20] = 0.084*SS_ref_db.P + 24.54;
        
        SS_ref_db.v[0] = 1.0;
        SS_ref_db.v[1] = 1.0;
        SS_ref_db.v[2] = 1.0;
        SS_ref_db.v[3] = 1.0;
        SS_ref_db.v[4] = 1.0;
        SS_ref_db.v[5] = 1.0;
        SS_ref_db.v[6] = 1.2;
    }
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data mgts_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data pxmn_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pxmn", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 6.6;
    SS_ref_db.gbase[3] 		= mgts_eq.gb;
    SS_ref_db.gbase[4] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mgts_eq.gb + 2.0;
    SS_ref_db.gbase[5] 		= 2.0*pxmn_eq.gb + 6.68;
    SS_ref_db.gbase[6] 		= 0.005*SS_ref_db.P + 0.000211*SS_ref_db.T + di_eq.gb - 0.1;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 2.0*pxmn_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= di_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= mgts_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mgts_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 2.0*pxmn_eq.C[i];
        SS_ref_db.Comp[6][i] 	= di_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 2.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
 	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}   
	/* pin: odi (CaO) - p[odi]=x4, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_fsp
*/
SS_ref G_SS_mp_fsp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fsp_H22");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ab","an","san"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xKA","xAlTB","xSiTB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = -0.04*SS_ref_db.P - 0.00935*SS_ref_db.T + 14.6;
        SS_ref_db.W[1] = 0.338*SS_ref_db.P - 0.00957*SS_ref_db.T + 24.1;
        SS_ref_db.W[2] = 48.5 - 0.13*SS_ref_db.P;

        SS_ref_db.v[0] = 0.674;
        SS_ref_db.v[1] = 0.55;
        SS_ref_db.v[2] = 1.0;
    }

    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    SS_ref_db.gbase[2] 		= san_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    
	/* an=p[1]=x0 (CaO), san=p[2]=x1 (K2O), ab=p[0]=1-x0-x1 (Na2O, baseline - no bare pin).
	   A soft penalty alone cannot force the ab baseline exactly to 0 (NLopt just
	   settles at a small nonzero residual) - it only works combined with a bound
	   that clamps the OTHER variable to the opposite extreme (1), making x0+x1=1
	   exact. CaO=Na2O=0 forces x0=0 (an) AND x1=1 (san pure); K2O=Na2O=0 forces
	   x1=0 (san) AND x0=1 (an pure). All-three-zero has no valid corner at all
	   (p[0]+p[1]+p[2]=1 always) - handled as a whole-phase disable in the dispatch
	   table. Only CaO!=0 && K2O!=0 && Na2O==0 has no exact pin available (x0+x1=1
	   is a linear constraint, not a box constraint) - kept on the soft penalty
	   (documented residual-leak limitation). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;
		SS_ref_db.bounds_ref[1][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	else {
		/* pin: an (CaO) - p[an]=x0, single var, clean */
		if (z_b.bulk_rock[z_b.CaO_id] == 0.){
			SS_ref_db.z_em[1]          = 0.0;
			SS_ref_db.d_em[1]          = 1.0;
			SS_ref_db.bounds_ref[0][0] = 0.0;
			SS_ref_db.bounds_ref[0][1] = 0.0;
		}
		/* pin: san (K2O) - p[san]=x1, single var, clean */
		if (z_b.bulk_rock[z_b.K2O_id] == 0.){
			SS_ref_db.z_em[2]          = 0.0;
			SS_ref_db.d_em[2]          = 1.0;
			SS_ref_db.bounds_ref[1][0] = 0.0;
			SS_ref_db.bounds_ref[1][1] = 0.0;
		}
		/* penalty: ab (Na2O, baseline, unpinnable in this branch) - p[ab]=1-x0-x1 */
		if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
			double na_penalty_coeff = 1.0e6;
			for (i = 0; i < n_em; i++){
				SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
			}
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_sa
*/
SS_ref G_SS_mp_sa_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"sa_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"spr4","spr5","fspm","spro","ospr"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xFeM3","xFe3M3","xAlM3","xMgM456","xFeM456","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 10. - 0.02*SS_ref_db.P;
        SS_ref_db.W[1] = 16.;
        SS_ref_db.W[2] = 12.;
        SS_ref_db.W[3] = 8. - 0.02*SS_ref_db.P;
        SS_ref_db.W[4] = 19. - 0.02*SS_ref_db.P;
        SS_ref_db.W[5] = 22. - 0.02*SS_ref_db.P;
        SS_ref_db.W[6] = 1.;
        SS_ref_db.W[7] = 4.;
        SS_ref_db.W[8] = 17.6 - 0.02*SS_ref_db.P;
        SS_ref_db.W[9] = 20. - 0.02*SS_ref_db.P;
    }
    
    em_data spr4_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"spr4", 
    										"equilibrium"	);
    
    em_data spr5_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"spr5", 
    										"equilibrium"	);
    
    em_data fspr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fspr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= spr4_eq.gb;
    SS_ref_db.gbase[1] 		= spr5_eq.gb;
    SS_ref_db.gbase[2] 		= fspr_eq.gb - 2.0;
    SS_ref_db.gbase[3] 		= 0.75*fspr_eq.gb + 0.25*spr4_eq.gb - 3.5;
    SS_ref_db.gbase[4] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + spr5_eq.gb - 16.0;
    
    SS_ref_db.ElShearMod[0] 	= spr4_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= spr5_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fspr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.75*fspr_eq.ElShearMod + 0.25*spr4_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + spr5_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= spr4_eq.C[i];
        SS_ref_db.Comp[1][i] 	= spr5_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fspr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.75*fspr_eq.C[i] + 0.25*spr4_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + spr5_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_sp
*/
SS_ref G_SS_mp_sp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"sp_W02");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"herc","sp","mt","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xAl","xFe3","xTi","xMg","xFe2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 0.0;
        SS_ref_db.W[1] = 18.5;
        SS_ref_db.W[2] = 27.0;
        SS_ref_db.W[3] = 40.0;
        SS_ref_db.W[4] = 30.0;
        SS_ref_db.W[5] = 0.0;
    }
    
    em_data herc_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"equilibrium"	);
    
    em_data sp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"equilibrium"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= herc_eq.gb;
    SS_ref_db.gbase[1] 		= sp_eq.gb;
    SS_ref_db.gbase[2] 		= mt_eq.gb;
    SS_ref_db.gbase[3] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= herc_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= herc_eq.C[i];
        SS_ref_db.Comp[1][i] 	= sp_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[3][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

	// if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
	// 	SS_ref_db.z_em[2]          = 0.0;
    //     SS_ref_db.d_em[2]          = 1.0;
	// 	SS_ref_db.bounds_ref[1][0] = 0.0; 
	// 	SS_ref_db.bounds_ref[1][1] = 0.0;	
	// }
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_st
*/
SS_ref G_SS_mp_st_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"st_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mstm","fst","mnstm","msto","mstt"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","f","t"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgX","xFeX","xMnX","xAlY","xFe3Y","xTiY","xvY"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    if (SS_ref_db.override == 0){
        SS_ref_db.W[0] = 16.;
        SS_ref_db.W[1] = 12.;
        SS_ref_db.W[2] = 2.;
        SS_ref_db.W[3] = 20.;
        SS_ref_db.W[4] = 8.;
        SS_ref_db.W[5] = 18.;
        SS_ref_db.W[6] = 36.;
        SS_ref_db.W[7] = 14.;
        SS_ref_db.W[8] = 32.;
        SS_ref_db.W[9] = 30.;
    }
    
    em_data mst_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mst", 
    										"equilibrium"	);
    
    em_data fst_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fst", 
    										"equilibrium"	);
    
    em_data mnst_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnst", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mst_eq.gb - 8.0;
    SS_ref_db.gbase[1] 		= fst_eq.gb;
    SS_ref_db.gbase[2] 		= mnst_eq.gb - 0.19;
    SS_ref_db.gbase[3] 		= andr_eq.gb - gr_eq.gb + mst_eq.gb + 9.0;
    SS_ref_db.gbase[4] 		= -cor_eq.gb + mst_eq.gb + 1.5*ru_eq.gb + 13.0;
    
    SS_ref_db.ElShearMod[0] 	= mst_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fst_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mnst_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= andr_eq.ElShearMod - gr_eq.ElShearMod + mst_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -cor_eq.ElShearMod + mst_eq.ElShearMod + 1.5*ru_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mst_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fst_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mnst_eq.C[i];
        SS_ref_db.Comp[3][i] 	= andr_eq.C[i] - gr_eq.C[i] + mst_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -cor_eq.C[i] + mst_eq.C[i] + 1.5*ru_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

  	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}  
  	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}  
	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for igp_fper_S11
*/
SS_ref G_SS_ig_fper_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fper");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"per","wu"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFe","xMg"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 13.0;

    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data wu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"wu", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= per_eq.gb; //tentative correction to fix Stiruxe data
    SS_ref_db.gbase[1] 		= wu_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= per_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= wu_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= per_eq.C[i];
        SS_ref_db.Comp[1][i] 	= wu_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

    return SS_ref_db;
}

/**
  retrieve reference thermodynamic data for biotite 
*/
SS_ref G_SS_ig_bi_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info  z_b, double eps){	
    strcpy(SS_ref_db.fName,"bi_G25");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"phl","annm","obi","eas","tbi","fbi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","t","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xFeM3","xFe3M3","xTiM3","xAlM3","xMgM12","xFeM12","xSiT","xAlT","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.00;
    SS_ref_db.W[1] = 4.000;
    SS_ref_db.W[2] = 10.00;
    SS_ref_db.W[3] = 30.00;
    SS_ref_db.W[4] = 14.00;
    SS_ref_db.W[5] = 8.000;
    SS_ref_db.W[6] = 0.0;
    SS_ref_db.W[7] = 32.00;
    SS_ref_db.W[8] = 4.000;
    SS_ref_db.W[9] = 7.000;
    SS_ref_db.W[10] = 24.00;
    SS_ref_db.W[11] = 7.000;
    SS_ref_db.W[12] = 40.00;
    SS_ref_db.W[13] = 1.000;
    SS_ref_db.W[14] = 40.00;
    
    
    em_data phl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"phl", 
    										"equilibrium"	);
    
    em_data ann_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ann", 
    										"equilibrium"	);
    
    em_data east_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"east", 
    										"equilibrium"	);
    
    em_data br_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"br", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= phl_eq.gb;
    SS_ref_db.gbase[1] 		= ann_eq.gb - 3.0;
    SS_ref_db.gbase[2] 		= 1.0/3.0*ann_eq.gb + 2.0/3.0*phl_eq.gb - 6.0;
    SS_ref_db.gbase[3] 		= east_eq.gb + 2.2;
    SS_ref_db.gbase[4] 		= -br_eq.gb + phl_eq.gb + ru_eq.gb + 55.0;
    SS_ref_db.gbase[5] 		= acm_eq.gb + east_eq.gb - jd_eq.gb - 7.2;
    
    SS_ref_db.ElShearMod[0] 	= phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ann_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 1.0/3.0*ann_eq.ElShearMod + 2.0/3.0*phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= east_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -br_eq.ElShearMod + phl_eq.ElShearMod + ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= acm_eq.ElShearMod + east_eq.ElShearMod - jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= phl_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ann_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 1.0/3.0*ann_eq.C[i] + 2.0/3.0*phl_eq.C[i];
        SS_ref_db.Comp[3][i] 	= east_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -br_eq.C[i] + phl_eq.C[i] + ru_eq.C[i];
        SS_ref_db.Comp[5][i] 	= acm_eq.C[i] + east_eq.C[i] - jd_eq.C[i];
    }
	
	
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
	SS_ref_db.bounds_ref[4][0] = -1.0+eps;	SS_ref_db.bounds_ref[4][1] = 1.0-eps;	

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}


    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[4] = -1.0;

    return SS_ref_db;
}

/**
  retrieve reference thermodynamic data for biotite
*/
SS_ref G_SS_ig_bi_ed_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info  z_b, double eps){	
    strcpy(SS_ref_db.fName,"bi_G25");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"phl","annm","obi","eas","tbi","fbi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","t","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xFeM3","xFe3M3","xTiM3","xAlM3","xMgM12","xFeM12","xSiT","xAlT","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.00;
    SS_ref_db.W[1] = 4.000;
    SS_ref_db.W[2] = 10.00;
    SS_ref_db.W[3] = 30.00;
    SS_ref_db.W[4] = 14.00;
    SS_ref_db.W[5] = 8.000;
    SS_ref_db.W[6] = 0.0;
    SS_ref_db.W[7] = 32.00;
    SS_ref_db.W[8] = 4.000;
    SS_ref_db.W[9] = 7.000;
    SS_ref_db.W[10] = 24.00;
    SS_ref_db.W[11] = 7.000;
    SS_ref_db.W[12] = 40.00;
    SS_ref_db.W[13] = 1.000;
    SS_ref_db.W[14] = 40.00;
    
    
    em_data phl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"phl", 
    										"equilibrium"	);
    
    em_data ann_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ann", 
    										"equilibrium"	);
    
    em_data east_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"east", 
    										"equilibrium"	);
    
    em_data br_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"br", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= phl_eq.gb;
    SS_ref_db.gbase[1] 		= ann_eq.gb; // - 3.0;
    SS_ref_db.gbase[2] 		= 1.0/3.0*ann_eq.gb + 2.0/3.0*phl_eq.gb - 6.0;
    SS_ref_db.gbase[3] 		= east_eq.gb + 2.2;
    SS_ref_db.gbase[4] 		= -br_eq.gb + phl_eq.gb + ru_eq.gb + 55.0;
    SS_ref_db.gbase[5] 		= acm_eq.gb + east_eq.gb - jd_eq.gb -3.0; // - 7.2;
    
    SS_ref_db.ElShearMod[0] 	= phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ann_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 1.0/3.0*ann_eq.ElShearMod + 2.0/3.0*phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= east_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -br_eq.ElShearMod + phl_eq.ElShearMod + ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= acm_eq.ElShearMod + east_eq.ElShearMod - jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= phl_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ann_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 1.0/3.0*ann_eq.C[i] + 2.0/3.0*phl_eq.C[i];
        SS_ref_db.Comp[3][i] 	= east_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -br_eq.C[i] + phl_eq.C[i] + ru_eq.C[i];
        SS_ref_db.Comp[5][i] 	= acm_eq.C[i] + east_eq.C[i] - jd_eq.C[i];
    }
	
	
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
	SS_ref_db.bounds_ref[4][0] = -1.0+eps;	SS_ref_db.bounds_ref[4][1] = 1.0-eps;	

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}


    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[4] = -1.0;

    return SS_ref_db;
}
/**
  retrieve reference thermodynamic data for clinopyroxene 
*/
SS_ref G_SS_ig_cpx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cpx_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"di","cfs","cats","crdi","cess","cbuf","jd","cen","cfm","kjd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","o","n","Q","f","cr","t","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xCrM1","xTiM1","xMgM2","xFeM2","xCaM2","xNaM2","xKM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 25.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[1] = 13.0 - 0.06*SS_ref_db.P;
    SS_ref_db.W[2] = 8.00;
    SS_ref_db.W[3] = 8.00;
    SS_ref_db.W[4] = 8.00;
    SS_ref_db.W[5] = 26.0;
    SS_ref_db.W[6] = 29.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[7] = 20.6 - 0.03*SS_ref_db.P;
    SS_ref_db.W[8] = 26.0;
    SS_ref_db.W[9] = 25.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[10] = 38.30;
    SS_ref_db.W[11] = 43.30;
    SS_ref_db.W[12] = 24.0;
    SS_ref_db.W[13] = 24.0;
    SS_ref_db.W[14] = 2.30;
    SS_ref_db.W[15] = 3.50;
    SS_ref_db.W[16] = 24.0;
    SS_ref_db.W[17] = 2.00;
    SS_ref_db.W[18] = 2.00;
    SS_ref_db.W[19] = 6.00;
    SS_ref_db.W[20] = 6.00;
    SS_ref_db.W[21] = 45.2 - 0.35*SS_ref_db.P;
    SS_ref_db.W[22] = 27.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[23] = 6.00;
    SS_ref_db.W[24] = 2.00;
    SS_ref_db.W[25] = 6.00;
    SS_ref_db.W[26] = 3.00;
    SS_ref_db.W[27] = 52.30;
    SS_ref_db.W[28] = 40.30;
    SS_ref_db.W[29] = 3.00;
    SS_ref_db.W[30] = 6.00;
    SS_ref_db.W[31] = 3.00;
    SS_ref_db.W[32] = 57.30;
    SS_ref_db.W[33] = 45.30;
    SS_ref_db.W[34] = 3.00;
    SS_ref_db.W[35] = 16.0;
    SS_ref_db.W[36] = 24.0;
    SS_ref_db.W[37] = 22.0;
    SS_ref_db.W[38] = 16.0;
    SS_ref_db.W[39] = 40.0;
    SS_ref_db.W[40] = 26.0;
    SS_ref_db.W[41] = 28.0;
    SS_ref_db.W[42] = 4.00;
    SS_ref_db.W[43] = 40.0;
    SS_ref_db.W[44] = 40.0;
    
    SS_ref_db.v[0] = 1.20;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 1.90;
    SS_ref_db.v[3] = 1.90;
    SS_ref_db.v[4] = 1.90;
    SS_ref_db.v[5] = 1.90;
    SS_ref_db.v[6] = 1.20;
    SS_ref_db.v[7] = 1.00;
    SS_ref_db.v[8] = 1.00;
    SS_ref_db.v[9] = 1.20;
  
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data cats_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cats", 
    										"equilibrium"	);
    
    em_data kos_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"kos", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data cats_di 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cats", 
    										"disordered"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data abh_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"abh", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= di_eq.gb;
    SS_ref_db.gbase[1] 		= 0.045*SS_ref_db.P - 0.002*SS_ref_db.T + fs_eq.gb + 2.1;
    SS_ref_db.gbase[2] 		= cats_eq.gb;
    SS_ref_db.gbase[3] 		= cats_eq.gb -jd_eq.gb + kos_eq.gb + 4.85;
    SS_ref_db.gbase[4] 		= acm_eq.gb + cats_eq.gb -jd_eq.gb - 3.46;
    SS_ref_db.gbase[5] 		= 0.248*SS_ref_db.P - 0.0012*SS_ref_db.T - 0.5*cor_eq.gb + cats_eq.gb + 0.5*per_eq.gb + 0.5*ru_eq.gb - 20.89;
    SS_ref_db.gbase[6] 		= jd_eq.gb;
    SS_ref_db.gbase[7] 		= 0.048*SS_ref_db.P - 0.002*SS_ref_db.T + en_eq.gb + 3.5;
    SS_ref_db.gbase[8] 		= 0.0465*SS_ref_db.P - 0.002*SS_ref_db.T + 0.5*en_eq.gb + 0.5*fs_eq.gb - 1.6;
    SS_ref_db.gbase[9] 		= 0.6*SS_ref_db.P -abh_eq.gb + san_eq.gb + jd_eq.gb + 10.82;
    
    SS_ref_db.ElShearMod[0] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= cats_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= cats_eq.ElShearMod -jd_eq.ElShearMod + kos_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= acm_eq.ElShearMod + cats_eq.ElShearMod -jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -0.5*cor_eq.ElShearMod + cats_eq.ElShearMod + 0.5*per_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= -abh_eq.ElShearMod + san_eq.ElShearMod + jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= di_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= cats_eq.C[i];
        SS_ref_db.Comp[3][i] 	= cats_eq.C[i] -jd_eq.C[i] + kos_eq.C[i];
        SS_ref_db.Comp[4][i] 	= acm_eq.C[i] + cats_eq.C[i] -jd_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -0.5*cor_eq.C[i] + cats_eq.C[i] + 0.5*per_eq.C[i] + 0.5*ru_eq.C[i];
        SS_ref_db.Comp[6][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[7][i] 	= en_eq.C[i];
        SS_ref_db.Comp[8][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[9][i] 	= -abh_eq.C[i] + san_eq.C[i] + jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
  	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	} 
    if (z_b.bulk_rock[z_b.K2O_id] == 0.){ 					
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0; 
		SS_ref_db.bounds_ref[8][1] = 0.0;	
	}

	/* pin: jd (Na2O) - p[jd]=x3, single var, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* penalty: di (baseline, unpinnable) + any other endmember carrying uncancelled Ca -
	   loop over every endmember rather than hand-picking indices */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}
    return SS_ref_db;
}



/**
  retrieve reference thermodynamic data for cordierite 
*/
SS_ref G_SS_ig_cd_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cd_G25");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"crd","fcrd","hcrd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","h"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeX","xMgX","xH2OH","xvH"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 2.5;
    SS_ref_db.W[1] = 0.0;
    SS_ref_db.W[2] = 2.0;
    
    
    em_data crd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"crd", 
    										"equilibrium"	);
    
    em_data fcrd_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"fcrd", 
    										"equilibrium"	);
    
    em_data hcrd_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"hcrd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= crd_eq.gb;
    SS_ref_db.gbase[1] 		= fcrd_eq.gb;
    SS_ref_db.gbase[2] 		= hcrd_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= crd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fcrd_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hcrd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= crd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fcrd_eq.C[i];
        SS_ref_db.Comp[2][i] 	= hcrd_eq.C[i];
    }
    
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

    return SS_ref_db;
}



/**
  retrieve reference thermodynamic data for epidote 
*/
SS_ref G_SS_ig_ep_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ep_H11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"cz","ep","fep"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"f","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeM1","xAlM1","xFeM3","xAlM3"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 1.0;
    SS_ref_db.W[1] = 3.0;
    SS_ref_db.W[2] = 1.0;
    
    
    em_data cz_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cz", 
    										"equilibrium"	);
    
    em_data ep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ep", 
    										"equilibrium"	);
    
    em_data fep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"fep", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= cz_eq.gb;
    SS_ref_db.gbase[1] 		= ep_eq.gb;
    SS_ref_db.gbase[2] 		= fep_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= cz_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ep_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fep_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= cz_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ep_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fep_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] =  0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = -0.5+eps;  SS_ref_db.bounds_ref[1][1] = 0.5-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
	}
    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[1] = -1.0;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ig_flH
*/
SS_ref G_SS_ig_fl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fl_G25");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"qfL","slfL","wofL","fofL","fafL","jdfL","hmfL","ekfL","tifL","kjfL","H2O"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"wo","sl","fo","fa","jd","hm","ek","ti","kj","h2o"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"pq","psl","pwo","pfo","pfa","pjd","phm","pek","pti","pkj","ph2o","fac"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 0.0;
    SS_ref_db.W[1] = 0.0;
    SS_ref_db.W[2] = 0.0;
    SS_ref_db.W[3] = 0.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 0.0;
    SS_ref_db.W[7] = 0.0;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 71.5 - 0.89*SS_ref_db.P;
    SS_ref_db.W[10] = 0.0;
    SS_ref_db.W[11] = 0.0;
    SS_ref_db.W[12] = 0.0;
    SS_ref_db.W[13] = 0.0;
    SS_ref_db.W[14] = 0.0;
    SS_ref_db.W[15] = 0.0;
    SS_ref_db.W[16] = 0.0;
    SS_ref_db.W[17] = 0.0;
    SS_ref_db.W[18] = 55.4 - 0.91*SS_ref_db.P;
    SS_ref_db.W[19] = 0.0;
    SS_ref_db.W[20] = 0.0;
    SS_ref_db.W[21] = 0.0;
    SS_ref_db.W[22] = 0.0;
    SS_ref_db.W[23] = 0.0;
    SS_ref_db.W[24] = 0.0;
    SS_ref_db.W[25] = 0.0;
    SS_ref_db.W[26] = 83.7 - 0.61*SS_ref_db.P;
    SS_ref_db.W[27] = 0.0;
    SS_ref_db.W[28] = 0.0;
    SS_ref_db.W[29] = 0.0;
    SS_ref_db.W[30] = 0.0;
    SS_ref_db.W[31] = 0.0;
    SS_ref_db.W[32] = 0.0;
    SS_ref_db.W[33] = 82.9 - 1.26*SS_ref_db.P;
    SS_ref_db.W[34] = 0.0;
    SS_ref_db.W[35] = 0.0;
    SS_ref_db.W[36] = 0.0;
    SS_ref_db.W[37] = 0.0;
    SS_ref_db.W[38] = 0.0;
    SS_ref_db.W[39] = 77.7 - 1.41*SS_ref_db.P;
    SS_ref_db.W[40] = 0.0;
    SS_ref_db.W[41] = 0.0;
    SS_ref_db.W[42] = 0.0;
    SS_ref_db.W[43] = 0.0;
    SS_ref_db.W[44] = 46.1 - 0.83*SS_ref_db.P;
    SS_ref_db.W[45] = 0.0;
    SS_ref_db.W[46] = 0.0;
    SS_ref_db.W[47] = 0.0;
    SS_ref_db.W[48] = 73.0 - 0.66*SS_ref_db.P;
    SS_ref_db.W[49] = 0.0;
    SS_ref_db.W[50] = 0.0;
    SS_ref_db.W[51] = 73.0 - 0.66*SS_ref_db.P;
    SS_ref_db.W[52] = 0.0;
    SS_ref_db.W[53] = 75.9 - 0.66*SS_ref_db.P;
    SS_ref_db.W[54] = 49.6 - 1.31*SS_ref_db.P;
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data silL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data hemL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hemL", 
    										"equilibrium"	);
    
    em_data eskL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"eskL", 
    										"equilibrium"	);
    
    em_data ruL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ruL", 
    										"equilibrium"	);
    
    em_data kspL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data H2O_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"H2O", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= -0.071*SS_ref_db.P + 4.0*qL_eq.gb + 2.65;
    SS_ref_db.gbase[1] 		= -0.386*SS_ref_db.P + silL_eq.gb + 6.29;
    SS_ref_db.gbase[2] 		= -0.161*SS_ref_db.P + woL_eq.gb - 0.2;
    SS_ref_db.gbase[3] 		= -0.125*SS_ref_db.P + 2.0*foL_eq.gb + 7.56;
    SS_ref_db.gbase[4] 		= -0.103*SS_ref_db.P + 2.0*faL_eq.gb + 15.54;
    SS_ref_db.gbase[5] 		= -0.385*SS_ref_db.P + abL_eq.gb - qL_eq.gb + 10.59;
    SS_ref_db.gbase[6] 		= -0.077*SS_ref_db.P + hemL_eq.gb/2.0 + 4.05;
    SS_ref_db.gbase[7] 		= 0.245*SS_ref_db.P + eskL_eq.gb/2.0 + 24.75;
    SS_ref_db.gbase[8] 		= -0.484*SS_ref_db.P + ruL_eq.gb + 5.69;
    SS_ref_db.gbase[9] 		= -0.345*SS_ref_db.P + kspL_eq.gb - qL_eq.gb + 12.21;
    SS_ref_db.gbase[10] 	= H2O_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= 4.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= abL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*hemL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*eskL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= ruL_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= kspL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= H2O_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= silL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 2.*foL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 2.*faL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= abL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= hemL_eq.C[i]/2.;
        SS_ref_db.Comp[7][i] 	= eskL_eq.C[i]/2.;
        SS_ref_db.Comp[8][i] 	= ruL_eq.C[i];
        SS_ref_db.Comp[9][i] 	= kspL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[10][i] 	= H2O_eq.C[i];
    }
    
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 0.25-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = 0.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){
		SS_ref_db.z_em[10]         = 0.0;
		SS_ref_db.bounds_ref[9][0] = eps;  
		SS_ref_db.bounds_ref[9][1] = eps;	
	}
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){ 					
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0; 
		SS_ref_db.bounds_ref[8][1] = 0.0;	
	}

	/* pin: wofL (CaO) - p[wofL]=x0, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
	}
	/* pin: jdfL (Na2O) - p[jdfL]=x4, single var, clean, mirrors liq's jdL */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	return SS_ref_db;
}

/**
  retrieve reference thermodynamic data for garnet 
*/
SS_ref G_SS_ig_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"py","alm","gr","andr","knom","tig"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","c","f","cr","t"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xCaM1","xAlM2","xCrM2","xFe3M2","xMgM2","xTiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 0.1*SS_ref_db.P + 4.0;
    SS_ref_db.W[1] = 0.04*SS_ref_db.P - 0.01*SS_ref_db.T + 45.4;
    SS_ref_db.W[2] = -0.036*SS_ref_db.P - 0.01*SS_ref_db.T + 107.0;
    SS_ref_db.W[3] = 2.000;
    SS_ref_db.W[4] = 1.000;
    SS_ref_db.W[5] = 0.1*SS_ref_db.P - 0.01*SS_ref_db.T + 17.0;
    SS_ref_db.W[6] = 0.039*SS_ref_db.P - 0.01*SS_ref_db.T + 65.0;
    SS_ref_db.W[7] = 0.01*SS_ref_db.P + 8.2;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 2.000;
    SS_ref_db.W[10] = 0.18*SS_ref_db.P - 0.01*SS_ref_db.T + 5.0;
    SS_ref_db.W[11] = -3.000;
    SS_ref_db.W[12] = 0.1*SS_ref_db.P - 0.01*SS_ref_db.T + 63.0;
    SS_ref_db.W[13] = -1.000;
    SS_ref_db.W[14] = 0.0;
    
    SS_ref_db.v[0] = 1.000;
    SS_ref_db.v[1] = 1.000;
    SS_ref_db.v[2] = 2.500;
    SS_ref_db.v[3] = 2.500;
    SS_ref_db.v[4] = 1.000;
    SS_ref_db.v[5] = 1.000;
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data knor_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"knor", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    SS_ref_db.gbase[2] 		= gr_eq.gb;
    SS_ref_db.gbase[3] 		= andr_eq.gb;
    SS_ref_db.gbase[4] 		= knor_eq.gb;
    SS_ref_db.gbase[5] 		= -0.0173*SS_ref_db.T - 0.5*cor_eq.gb + 0.5*per_eq.gb + py_eq.gb + 0.5*ru_eq.gb + 42.3;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= andr_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= knor_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -0.5*cor_eq.ElShearMod + 0.5*per_eq.ElShearMod + py_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
        SS_ref_db.Comp[2][i] 	= gr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= andr_eq.C[i];
        SS_ref_db.Comp[4][i] 	= knor_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -0.5*cor_eq.C[i] + 0.5*per_eq.C[i] + py_eq.C[i] + 0.5*ru_eq.C[i];
    }
    
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}

	/* pin: gr+andr (CaO). p[gr]=x1-x2, p[andr]=x2 (px_ig_g), so p[gr]+p[andr]=x1 - pinning
	   x1("c") alone only zeroes that SUM (the same glm/mrb mistake as ig_amp: gr ends up
	   = -andr, a near-cancellation, not each individually 0). x2("f") must ALSO be pinned -
	   it's the same variable the O==0 block above already pins, so this just adds a second,
	   independent trigger for it. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* gr */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;      /* andr */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	return SS_ref_db;
}

/**
  retrieve reference thermodynamic data for horblende 
*/
SS_ref G_SS_ig_amp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"amp_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"tr","tsm","prgm","glm","cumm","grnm","a","b","mrb","kprg","tts"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","k","c","f","t","Q1","Q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xvA","xNaA","xKA","xMgM13","xFeM13","xMgM2","xFeM2","xAlM2","xFe3M2","xTiM2","xCaM4","xMgM4","xFeM4","xNaM4","xSiT1","xAlT1","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 20.0;
    SS_ref_db.W[1] = 25.0;
    SS_ref_db.W[2] = 65.0;
    SS_ref_db.W[3] = 45.0;
    SS_ref_db.W[4] = 75.0;
    SS_ref_db.W[5] = 57.0;
    SS_ref_db.W[6] = 63.0;
    SS_ref_db.W[7] = 52.0;
    SS_ref_db.W[8] = 30.0;
    SS_ref_db.W[9] = 85.0;
    SS_ref_db.W[10] = -40.0;
    SS_ref_db.W[11] = 25.0;
    SS_ref_db.W[12] = 70.0;
    SS_ref_db.W[13] = 80.0;
    SS_ref_db.W[14] = 70.0;
    SS_ref_db.W[15] = 72.5;
    SS_ref_db.W[16] = 20.0;
    SS_ref_db.W[17] = -40.0;
    SS_ref_db.W[18] = 35.0;
    SS_ref_db.W[19] = 50.0;
    SS_ref_db.W[20] = 90.0;
    SS_ref_db.W[21] = 106.7;
    SS_ref_db.W[22] = 94.8;
    SS_ref_db.W[23] = 94.8;
    SS_ref_db.W[24] = 40.0;
    SS_ref_db.W[25] = 8.0;
    SS_ref_db.W[26] = 15.0;
    SS_ref_db.W[27] = 100.0;
    SS_ref_db.W[28] = 113.5;
    SS_ref_db.W[29] = 100.0;
    SS_ref_db.W[30] = 111.2;
    SS_ref_db.W[31] = 0.0;
    SS_ref_db.W[32] = 54.0;
    SS_ref_db.W[33] = 75.0;
    SS_ref_db.W[34] = 33.0;
    SS_ref_db.W[35] = 18.0;
    SS_ref_db.W[36] = 23.0;
    SS_ref_db.W[37] = 80.0;
    SS_ref_db.W[38] = 87.0;
    SS_ref_db.W[39] = 100.0;
    SS_ref_db.W[40] = 12.0;
    SS_ref_db.W[41] = 8.0;
    SS_ref_db.W[42] = 91.0;
    SS_ref_db.W[43] = 96.0;
    SS_ref_db.W[44] = 65.0;
    SS_ref_db.W[45] = 20.0;
    SS_ref_db.W[46] = 80.0;
    SS_ref_db.W[47] = 94.0;
    SS_ref_db.W[48] = 95.0;
    SS_ref_db.W[49] = 90.0;
    SS_ref_db.W[50] = 94.0;
    SS_ref_db.W[51] = 95.0;
    SS_ref_db.W[52] = 50.0;
    SS_ref_db.W[53] = 50.0;
    SS_ref_db.W[54] = 35.0;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.5;
    SS_ref_db.v[2] = 1.7;
    SS_ref_db.v[3] = 0.8;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.0;
    SS_ref_db.v[7] = 1.0;
    SS_ref_db.v[8] = 0.8;
    SS_ref_db.v[9] = 1.7;
    SS_ref_db.v[10] = 1.5;
    
    
    em_data tr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data ts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ts", 
    										"equilibrium"	);
    
    em_data parg_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"parg", 
    										"equilibrium"	);
    
    em_data gl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data cumm_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cumm", 
    										"equilibrium"	);
    
    em_data grun_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"grun", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data dsp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"dsp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= tr_eq.gb;
    SS_ref_db.gbase[1] 		= ts_eq.gb + 10.0;
    SS_ref_db.gbase[2] 		= parg_eq.gb - 10.0;
    SS_ref_db.gbase[3] 		= gl_eq.gb - 3.0;
    SS_ref_db.gbase[4] 		= cumm_eq.gb;
    SS_ref_db.gbase[5] 		= grun_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= 3.0/7.0*cumm_eq.gb + 4.0/7.0*grun_eq.gb - 11.2;
    SS_ref_db.gbase[7] 		= 2.0/7.0*cumm_eq.gb + 5.0/7.0*grun_eq.gb - 13.8;
    SS_ref_db.gbase[8] 		= andr_eq.gb + gl_eq.gb - gr_eq.gb;
    SS_ref_db.gbase[9] 		= 0.02*SS_ref_db.T + mu_eq.gb - pa_eq.gb + parg_eq.gb - 7.06;
    SS_ref_db.gbase[10] 		= -2.0*dsp_eq.gb + 2.0*ru_eq.gb + ts_eq.gb + 95.0;
    
    SS_ref_db.ElShearMod[0] 	= tr_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ts_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gl_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= cumm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 3.0/7.0*cumm_eq.ElShearMod + 4.0/7.0*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 2.0/7.0*cumm_eq.ElShearMod + 5.0/7.0*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= andr_eq.ElShearMod + gl_eq.ElShearMod - gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= mu_eq.ElShearMod - pa_eq.ElShearMod + parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -2.0*dsp_eq.ElShearMod + 2.0*ru_eq.ElShearMod + ts_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= tr_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ts_eq.C[i];
        SS_ref_db.Comp[2][i] 	= parg_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gl_eq.C[i];
        SS_ref_db.Comp[4][i] 	= cumm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= grun_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 3.0/7.0*cumm_eq.C[i] + 4.0/7.0*grun_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 2.0/7.0*cumm_eq.C[i] + 5.0/7.0*grun_eq.C[i];
        SS_ref_db.Comp[8][i] 	= andr_eq.C[i] + gl_eq.C[i] - gr_eq.C[i];
        SS_ref_db.Comp[9][i] 	= mu_eq.C[i] - pa_eq.C[i] + parg_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -2.0*dsp_eq.C[i] + 2.0*ru_eq.C[i] + ts_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = -1.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = -1.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[10]          = 0.0;
        SS_ref_db.d_em[10]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
    if (z_b.bulk_rock[z_b.K2O_id] == 0.){ 					
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    // SS_ref_db.orderVar      = 1;
    // SS_ref_db.idOrderVar[8] = -1.0;
    // SS_ref_db.idOrderVar[9] = -1.0;



	/* pin: glm+mrb (Na2O). p[glm]=x2-x6, p[mrb]=x6 (px_ig_amp), so p[glm]+p[mrb]=x2 - pinning
	   x2("z") alone only zeroes that SUM (glm ends up = -mrb, a near-cancellation, not each
	   individually 0 - this was the original ig_amp mistake). x6("f") must ALSO be pinned -
	   it's the same variable the O==0 block above already pins, so this just adds a second,
	   independent trigger for it. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;      /* glm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[8]          = 0.0;      /* mrb */
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}
	/* penalty: prgm+kprg (Na2O) - p[prgm]=x3*(1-x4), p[kprg]=x3*x4 (px_ig_amp), product-coupled
	   via the shared "a" variable x3 - genuinely not separable the way glm/mrb are, since x3=0
	   would incorrectly also kill kprg (a legitimate K2O-only endmember) even when K2O>0. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		double na_penalty_coeff = 1.0e6;
		SS_ref_db.ox_penalty[2] += na_penalty_coeff * SS_ref_db.Comp[2][z_b.Na2O_id]; /* prgm */
		SS_ref_db.ox_penalty[9] += na_penalty_coeff * SS_ref_db.Comp[9][z_b.Na2O_id]; /* kprg */
	}
	/* penalty: any endmember carrying CaO - tr (em0) is amp's own baseline/reference
	   endmember (like fsp's ab), unconditionally calcic, so unpinnable; tsm/prgm/kprg/tts
	   also carry Ca per their gbase formulas. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}
	return SS_ref_db;
}


/**
  retrieve reference thermodynamic data for horblende 
*/
SS_ref G_SS_ig_amp_ed_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"amp_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"tr","tsm","prgm","glm","cumm","grnm","a","b","mrb","kprg","tts"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","k","c","f","t","Q1","Q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xvA","xNaA","xKA","xMgM13","xFeM13","xMgM2","xFeM2","xAlM2","xFe3M2","xTiM2","xCaM4","xMgM4","xFeM4","xNaM4","xSiT1","xAlT1","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 20.0;
    SS_ref_db.W[1] = 25.0;
    SS_ref_db.W[2] = 65.0;
    SS_ref_db.W[3] = 45.0;
    SS_ref_db.W[4] = 75.0;
    SS_ref_db.W[5] = 57.0;
    SS_ref_db.W[6] = 63.0;
    SS_ref_db.W[7] = 52.0;
    SS_ref_db.W[8] = 30.0;
    SS_ref_db.W[9] = 85.0;
    SS_ref_db.W[10] = -40.0;
    SS_ref_db.W[11] = 25.0;
    SS_ref_db.W[12] = 70.0;
    SS_ref_db.W[13] = 80.0;
    SS_ref_db.W[14] = 70.0;
    SS_ref_db.W[15] = 72.5;
    SS_ref_db.W[16] = 20.0;
    SS_ref_db.W[17] = -40.0;
    SS_ref_db.W[18] = 35.0;
    SS_ref_db.W[19] = 50.0;
    SS_ref_db.W[20] = 90.0;
    SS_ref_db.W[21] = 106.7;
    SS_ref_db.W[22] = 94.8;
    SS_ref_db.W[23] = 94.8;
    SS_ref_db.W[24] = 40.0;
    SS_ref_db.W[25] = 8.0;
    SS_ref_db.W[26] = 15.0;
    SS_ref_db.W[27] = 100.0;
    SS_ref_db.W[28] = 113.5;
    SS_ref_db.W[29] = 100.0;
    SS_ref_db.W[30] = 111.2;
    SS_ref_db.W[31] = 0.0;
    SS_ref_db.W[32] = 54.0;
    SS_ref_db.W[33] = 75.0;
    SS_ref_db.W[34] = 33.0;
    SS_ref_db.W[35] = 18.0;
    SS_ref_db.W[36] = 23.0;
    SS_ref_db.W[37] = 80.0;
    SS_ref_db.W[38] = 87.0;
    SS_ref_db.W[39] = 100.0;
    SS_ref_db.W[40] = 12.0;
    SS_ref_db.W[41] = 8.0;
    SS_ref_db.W[42] = 91.0;
    SS_ref_db.W[43] = 96.0;
    SS_ref_db.W[44] = 65.0;
    SS_ref_db.W[45] = 20.0;
    SS_ref_db.W[46] = 80.0;
    SS_ref_db.W[47] = 94.0;
    SS_ref_db.W[48] = 95.0;
    SS_ref_db.W[49] = 90.0;
    SS_ref_db.W[50] = 94.0;
    SS_ref_db.W[51] = 95.0;
    SS_ref_db.W[52] = 50.0;
    SS_ref_db.W[53] = 50.0;
    SS_ref_db.W[54] = 35.0;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.5;
    SS_ref_db.v[2] = 1.7;
    SS_ref_db.v[3] = 0.8;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.0;
    SS_ref_db.v[7] = 1.0;
    SS_ref_db.v[8] = 0.8;
    SS_ref_db.v[9] = 1.7;
    SS_ref_db.v[10] = 1.5;
    
    
    em_data tr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data ts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ts", 
    										"equilibrium"	);
    
    em_data parg_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"parg", 
    										"equilibrium"	);
    
    em_data gl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data cumm_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cumm", 
    										"equilibrium"	);
    
    em_data grun_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"grun", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data dsp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"dsp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= tr_eq.gb;
    SS_ref_db.gbase[1] 		= ts_eq.gb; // + 10.0;
    SS_ref_db.gbase[2] 		= parg_eq.gb -5.0;// - 10.0;
    SS_ref_db.gbase[3] 		= gl_eq.gb - 3.0;
    SS_ref_db.gbase[4] 		= cumm_eq.gb;
    SS_ref_db.gbase[5] 		= grun_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= 3.0/7.0*cumm_eq.gb + 4.0/7.0*grun_eq.gb - 11.2;
    SS_ref_db.gbase[7] 		= 2.0/7.0*cumm_eq.gb + 5.0/7.0*grun_eq.gb - 13.8;
    SS_ref_db.gbase[8] 		= andr_eq.gb + gl_eq.gb - gr_eq.gb;
    SS_ref_db.gbase[9] 		=  mu_eq.gb - pa_eq.gb + parg_eq.gb + 10.0; //+ 0.02*SS_ref_db.T +- 7.06;
    SS_ref_db.gbase[10] 	= -2.0*dsp_eq.gb + 2.0*ru_eq.gb + ts_eq.gb + 95.0;
    
    SS_ref_db.ElShearMod[0] 	= tr_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ts_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gl_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= cumm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 3.0/7.0*cumm_eq.ElShearMod + 4.0/7.0*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 2.0/7.0*cumm_eq.ElShearMod + 5.0/7.0*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= andr_eq.ElShearMod + gl_eq.ElShearMod - gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= mu_eq.ElShearMod - pa_eq.ElShearMod + parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -2.0*dsp_eq.ElShearMod + 2.0*ru_eq.ElShearMod + ts_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= tr_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ts_eq.C[i];
        SS_ref_db.Comp[2][i] 	= parg_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gl_eq.C[i];
        SS_ref_db.Comp[4][i] 	= cumm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= grun_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 3.0/7.0*cumm_eq.C[i] + 4.0/7.0*grun_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 2.0/7.0*cumm_eq.C[i] + 5.0/7.0*grun_eq.C[i];
        SS_ref_db.Comp[8][i] 	= andr_eq.C[i] + gl_eq.C[i] - gr_eq.C[i];
        SS_ref_db.Comp[9][i] 	= mu_eq.C[i] - pa_eq.C[i] + parg_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -2.0*dsp_eq.C[i] + 2.0*ru_eq.C[i] + ts_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = -1.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = -1.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[10]          = 0.0;
        SS_ref_db.d_em[10]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
    if (z_b.bulk_rock[z_b.K2O_id] == 0.){ 					
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    // SS_ref_db.orderVar      = 1;
    // SS_ref_db.idOrderVar[8] = -1.0;
    // SS_ref_db.idOrderVar[9] = -1.0;


	return SS_ref_db;	
}
/**
   retrieve reference thermodynamic data for ig_ilm
*/
SS_ref G_SS_ig_ilm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilm_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","hm","ogk","dgk"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"i","m","Q","Qt"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeA","xTiA","xFe3A","xMgA","xFeB","xTiB","xFe3B","xMgB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 0.13*SS_ref_db.P + 7.05;
    SS_ref_db.W[1] = 14.30;
    SS_ref_db.W[2] = -7.60;
    SS_ref_db.W[3] = 0.60;
    SS_ref_db.W[4] = 7.25 - 0.13*SS_ref_db.P;
    SS_ref_db.W[5] = -5.50;
    SS_ref_db.W[6] = -2.20;
    SS_ref_db.W[7] = 12.50;
    SS_ref_db.W[8] = 2.70;
    SS_ref_db.W[9] = 8.30;
    
    
    em_data ilm_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"ordered"	);
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"equilibrium"	);
    
    em_data geik_or 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"ordered"	);
    
    em_data geik_di 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"disordered"	);
    
    SS_ref_db.gbase[0] 		= ilm_or.gb;
    SS_ref_db.gbase[1] 		= ilm_di.gb;
    SS_ref_db.gbase[2] 		= hem_eq.gb;
    SS_ref_db.gbase[3] 		= geik_or.gb;
    SS_ref_db.gbase[4] 		= geik_di.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_or.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= geik_or.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= geik_di.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_or.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_eq.C[i];
        SS_ref_db.Comp[3][i] 	= geik_or.C[i];
        SS_ref_db.Comp[4][i] 	= geik_di.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -1.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0; 
		SS_ref_db.bounds_ref[0][1] = 1.0;	
	}
    
    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[2] = -1.0;
    SS_ref_db.idOrderVar[3] = -1.0;

    return SS_ref_db;
}
/**
   retrieve reference thermodynamic data for ig_liqHw
*/
SS_ref G_SS_ig_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"liq_G25w");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"q4L","slL","wo1L","fo2L","fa2L","jdL","hmL","ekL","tiL","kjL","ctL","h2o1L"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"wo","sl","fo","fa","jd","hm","ek","ti","kj","yct","h2o"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"pq","psl","pwo","pjd","phm","pek","pti","pkj","pct","pol","sumT","mgM","feM","CaM","AlM","sumM","xh","xv"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 9.2 - 0.08*SS_ref_db.P;
    SS_ref_db.W[1] = -10.30;
    SS_ref_db.W[2] = -4.31*SS_ref_db.P - 47.6;
    SS_ref_db.W[3] = -0.53*SS_ref_db.P - 13.1;
    SS_ref_db.W[4] = -0.11*SS_ref_db.P - 15.5;
    SS_ref_db.W[5] = 20.0;
    SS_ref_db.W[6] = 0.0;
    SS_ref_db.W[7] = 24.10;
    SS_ref_db.W[8] = -0.05*SS_ref_db.P - 20.1;
    SS_ref_db.W[9] = 0.03*SS_ref_db.P - 14.2;
    SS_ref_db.W[10] = 18.7 - 0.71*SS_ref_db.P;
    SS_ref_db.W[11] = 0.83*SS_ref_db.P - 28.5;
    SS_ref_db.W[12] = 0.1*SS_ref_db.P + 1.2;
    SS_ref_db.W[13] = 2.50;
    SS_ref_db.W[14] = 0.04*SS_ref_db.P + 18.8;
    SS_ref_db.W[15] = -5.00;
    SS_ref_db.W[16] = 0.0;
    SS_ref_db.W[17] = 16.2 - 0.04*SS_ref_db.P;
    SS_ref_db.W[18] = 0.1*SS_ref_db.P + 6.9;
    SS_ref_db.W[19] = 3.70;
    SS_ref_db.W[20] = 24.3 - 0.94*SS_ref_db.P;
    SS_ref_db.W[21] = 0.07*SS_ref_db.P + 25.9;
    SS_ref_db.W[22] = 13.90;
    SS_ref_db.W[23] = 0.1 - 0.03*SS_ref_db.P;
    SS_ref_db.W[24] = 0.0;
    SS_ref_db.W[25] = 0.0;
    SS_ref_db.W[26] = 17.90;
    SS_ref_db.W[27] = 0.1*SS_ref_db.P - 0.5;
    SS_ref_db.W[28] = 9.6 - 0.04*SS_ref_db.P;
    SS_ref_db.W[29] = 53.2 - 1.1*SS_ref_db.P;
    SS_ref_db.W[30] = 0.03*SS_ref_db.P + 17.9;
    SS_ref_db.W[31] = 0.07*SS_ref_db.P + 0.1;
    SS_ref_db.W[32] = 0.0;
    SS_ref_db.W[33] = 0.0;
    SS_ref_db.W[34] = 9.00;
    SS_ref_db.W[35] = 0.07*SS_ref_db.P + 3.8;
    SS_ref_db.W[36] = -7.60;
    SS_ref_db.W[37] = 21.0 - 1.67*SS_ref_db.P;
    SS_ref_db.W[38] = 8.3 - 0.04*SS_ref_db.P;
    SS_ref_db.W[39] = -30.0;
    SS_ref_db.W[40] = 0.0;
    SS_ref_db.W[41] = -4.10;
    SS_ref_db.W[42] = 0.1*SS_ref_db.P + 9.4;
    SS_ref_db.W[43] = -6.10;
    SS_ref_db.W[44] = 20.9 - 1.6*SS_ref_db.P;
    SS_ref_db.W[45] = 0.01*SS_ref_db.P + 9.8;
    SS_ref_db.W[46] = 0.0;
    SS_ref_db.W[47] = 0.14*SS_ref_db.P + 15.4;
    SS_ref_db.W[48] = 0.1*SS_ref_db.P - 4.7;
    SS_ref_db.W[49] = 6.80;
    SS_ref_db.W[50] = -0.06*SS_ref_db.P - 10.1;
    SS_ref_db.W[51] = 0.0;
    SS_ref_db.W[52] = 0.0;
    SS_ref_db.W[53] = 0.1*SS_ref_db.P + 8.9;
    SS_ref_db.W[54] = 0.0;
    SS_ref_db.W[55] = 57.4 - 0.66*SS_ref_db.P;
    SS_ref_db.W[56] = 0.0;
    SS_ref_db.W[57] = 0.0;
    SS_ref_db.W[58] = 0.0;
    SS_ref_db.W[59] = 60.0 - 0.66*SS_ref_db.P;
    SS_ref_db.W[60] = 0.04*SS_ref_db.P + 9.6;
    SS_ref_db.W[61] = 0.0;
    SS_ref_db.W[62] = 50.0 - 0.2*SS_ref_db.P;
    SS_ref_db.W[63] = -5.40;
    SS_ref_db.W[64] = 0.06*SS_ref_db.P + 2.0;
    SS_ref_db.W[65] = 8.9 - 0.03*SS_ref_db.P;
    
    SS_ref_db.v[0] = 100.0;
    SS_ref_db.v[1] = 120.0;
    SS_ref_db.v[2] = 140.0;
    SS_ref_db.v[3] = 240.0;
    SS_ref_db.v[4] = 100.0;
    SS_ref_db.v[5] = 120.0;
    SS_ref_db.v[6] = 100.0;
    SS_ref_db.v[7] = 100.0;
    SS_ref_db.v[8] = 100.0;
    SS_ref_db.v[9] = 100.0;
    SS_ref_db.v[10] = 100.0;
    SS_ref_db.v[11] = 65.0;
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data silL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data hemL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hemL", 
    										"equilibrium"	);
    
    em_data eskL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"eskL", 
    										"equilibrium"	);
    
    em_data ruL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ruL", 
    										"equilibrium"	);
    
    em_data kspL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data h2oL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"h2oL", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] = -0.031*SS_ref_db.P + 4.0*qL_eq.gb + 1.57;
    SS_ref_db.gbase[1] = -0.334*SS_ref_db.P + silL_eq.gb + 7.07;
    SS_ref_db.gbase[2] = -0.130*SS_ref_db.P + woL_eq.gb + 0.65;
    SS_ref_db.gbase[3] = -0.156*SS_ref_db.P + 2.0*foL_eq.gb + 7.74;
    SS_ref_db.gbase[4] = -0.054*SS_ref_db.P + 2.0*faL_eq.gb + 13.85;
    SS_ref_db.gbase[5] = -0.092*SS_ref_db.P + abL_eq.gb - qL_eq.gb + 11.31;
    SS_ref_db.gbase[6] = -0.041*SS_ref_db.P + 0.5*hemL_eq.gb + 2.93;
    SS_ref_db.gbase[7] = 0.244*SS_ref_db.P + 0.5*eskL_eq.gb + 25.02;
    SS_ref_db.gbase[8] = -0.235*SS_ref_db.P + ruL_eq.gb - 6.24;
    SS_ref_db.gbase[9] = -0.202*SS_ref_db.P + kspL_eq.gb - qL_eq.gb + 11.69;
    SS_ref_db.gbase[10] = 0.052*SS_ref_db.P + 0.055*SS_ref_db.T - qL_eq.gb + silL_eq.gb + woL_eq.gb - 106.16;
    SS_ref_db.gbase[11] = 0.00065*SS_ref_db.P - 0.0041*SS_ref_db.T + h2oL_eq.gb + 3.59;
    
    SS_ref_db.ElShearMod[0] 	= 4.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= abL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*hemL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*eskL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= ruL_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= kspL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -qL_eq.ElShearMod + silL_eq.ElShearMod + woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[11] 	= h2oL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= silL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= abL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*hemL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*eskL_eq.C[i];
        SS_ref_db.Comp[8][i] 	= ruL_eq.C[i];
        SS_ref_db.Comp[9][i] 	= kspL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -qL_eq.C[i] + silL_eq.C[i] + woL_eq.C[i];
        SS_ref_db.Comp[11][i] 	= h2oL_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 0.25-eps; //test to fix TiO2 pure melt
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = 0.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    SS_ref_db.bounds_ref[10][0] = 0.0+eps;  SS_ref_db.bounds_ref[10][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){ 					
		SS_ref_db.z_em[11]          = 0.0;
        SS_ref_db.d_em[11]           = 1.0;
		SS_ref_db.bounds_ref[10][0] = 0.0; 
		SS_ref_db.bounds_ref[10][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0;
		SS_ref_db.bounds_ref[8][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}


	/* pin: wo1L+ctL (CaO). p[wo1L]=0.75*x0*x9+x0-x9, p[ctL]=x9 (px_ig_liq), so
	   p[wo1L]+p[ctL]=x0*(0.75*x9+1) - pinning x0("wo") alone only zeroes that SUM (same
	   glm/mrb mistake as ig_amp: wo1L ends up = -ctL, a near-cancellation, not each
	   individually 0). x9("yct", the order parameter) must ALSO be pinned. This is safe for
	   every other endmember: x9 only ever appears there as an additive "+x[k]" term inside a
	   (0.75*x9+1)-type bracket, never as its own bare factor, so pinning it to 0 just removes
	   the order-parameter correction rather than zeroing anything else (verified via
	   px_ig_liq, same check that caught the ig_amp/ig_fper mistakes). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* wo1L */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.z_em[10]         = 0.0;      /* ctL */
        SS_ref_db.d_em[10]         = 1.0;
		SS_ref_db.bounds_ref[9][0] = 0.0;
		SS_ref_db.bounds_ref[9][1] = 0.0;
	}
    return SS_ref_db;
}


SS_ref G_SS_igmn_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"liqmn_R27");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"q4L","slL","wo1L","fo2L","fa2L","jdL","hmL","ekL","tiL","kjL","ctL","h2o1L","mn2L"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"wo","sl","fo","fa","jd","hm","ek","ti","kj","yct","h2o","mn"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"pq","psl","pwo","pjd","phm","pek","pti","pkj","pct","pol","sumT","mgM","feM","CaM","AlM","sumM","xh","xv","mnM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    double Wl[66];
    Wl[0] = 9.2 - 0.08*SS_ref_db.P;
    Wl[1] = -10.30;
    Wl[2] = -4.31*SS_ref_db.P - 47.6;
    Wl[3] = -0.53*SS_ref_db.P - 13.1;
    Wl[4] = -0.11*SS_ref_db.P - 15.5;
    Wl[5] = 20.0;
    Wl[6] = 0.0;
    Wl[7] = 24.10;
    Wl[8] = -0.05*SS_ref_db.P - 20.1;
    Wl[9] = 0.03*SS_ref_db.P - 14.2;
    Wl[10] = 18.7 - 0.71*SS_ref_db.P;
    Wl[11] = 0.83*SS_ref_db.P - 28.5;
    Wl[12] = 0.1*SS_ref_db.P + 1.2;
    Wl[13] = 2.50;
    Wl[14] = 0.04*SS_ref_db.P + 18.8;
    Wl[15] = -5.00;
    Wl[16] = 0.0;
    Wl[17] = 16.2 - 0.04*SS_ref_db.P;
    Wl[18] = 0.1*SS_ref_db.P + 6.9;
    Wl[19] = 3.70;
    Wl[20] = 24.3 - 0.94*SS_ref_db.P;
    Wl[21] = 0.07*SS_ref_db.P + 25.9;
    Wl[22] = 13.90;
    Wl[23] = 0.1 - 0.03*SS_ref_db.P;
    Wl[24] = 0.0;
    Wl[25] = 0.0;
    Wl[26] = 17.90;
    Wl[27] = 0.1*SS_ref_db.P - 0.5;
    Wl[28] = 9.6 - 0.04*SS_ref_db.P;
    Wl[29] = 53.2 - 1.1*SS_ref_db.P;
    Wl[30] = 0.03*SS_ref_db.P + 17.9;
    Wl[31] = 0.07*SS_ref_db.P + 0.1;
    Wl[32] = 0.0;
    Wl[33] = 0.0;
    Wl[34] = 9.00;
    Wl[35] = 0.07*SS_ref_db.P + 3.8;
    Wl[36] = -7.60;
    Wl[37] = 21.0 - 1.67*SS_ref_db.P;
    Wl[38] = 8.3 - 0.04*SS_ref_db.P;
    Wl[39] = -30.0;
    Wl[40] = 0.0;
    Wl[41] = -4.10;
    Wl[42] = 0.1*SS_ref_db.P + 9.4;
    Wl[43] = -6.10;
    Wl[44] = 20.9 - 1.6*SS_ref_db.P;
    Wl[45] = 0.01*SS_ref_db.P + 9.8;
    Wl[46] = 0.0;
    Wl[47] = 0.14*SS_ref_db.P + 15.4;
    Wl[48] = 0.1*SS_ref_db.P - 4.7;
    Wl[49] = 6.80;
    Wl[50] = -0.06*SS_ref_db.P - 10.1;
    Wl[51] = 0.0;
    Wl[52] = 0.0;
    Wl[53] = 0.1*SS_ref_db.P + 8.9;
    Wl[54] = 0.0;
    Wl[55] = 57.4 - 0.66*SS_ref_db.P;
    Wl[56] = 0.0;
    Wl[57] = 0.0;
    Wl[58] = 0.0;
    Wl[59] = 60.0 - 0.66*SS_ref_db.P;
    Wl[60] = 0.04*SS_ref_db.P + 9.6;
    Wl[61] = 0.0;
    Wl[62] = 50.0 - 0.2*SS_ref_db.P;
    Wl[63] = -5.40;
    Wl[64] = 0.06*SS_ref_db.P + 2.0;
    Wl[65] = 8.9 - 0.03*SS_ref_db.P;
    {
        int k = 0;
        for (int a = 0; a < 12; a++){
            for (int b = a + 1; b < 13; b++){
                if (b < 12){
                    SS_ref_db.W[k] = Wl[a*12 - a*(a+1)/2 + (b - a - 1)];
                }
                else if (a == 4){
                    SS_ref_db.W[k] = 0.0;
                }
                else {
                    int lo = a < 4 ? a : 4, hi = a < 4 ? 4 : a;
                    SS_ref_db.W[k] = Wl[lo*12 - lo*(lo+1)/2 + (hi - lo - 1)];
                }
                k++;
            }
        }
    }
    
    SS_ref_db.v[0] = 100.0;
    SS_ref_db.v[1] = 120.0;
    SS_ref_db.v[2] = 140.0;
    SS_ref_db.v[3] = 240.0;
    SS_ref_db.v[4] = 100.0;
    SS_ref_db.v[5] = 120.0;
    SS_ref_db.v[6] = 100.0;
    SS_ref_db.v[7] = 100.0;
    SS_ref_db.v[8] = 100.0;
    SS_ref_db.v[9] = 100.0;
    SS_ref_db.v[10] = 100.0;
    SS_ref_db.v[11] = 65.0;
    SS_ref_db.v[12] = SS_ref_db.v[4];
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data silL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data hemL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hemL", 
    										"equilibrium"	);
    
    em_data eskL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"eskL", 
    										"equilibrium"	);
    
    em_data ruL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ruL", 
    										"equilibrium"	);
    
    em_data kspL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data h2oL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"h2oL", 
    										"equilibrium"	);
    
    em_data teph_eq 		= get_em_data(	research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"teph",
    										"equilibrium"	);
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa",
    										"equilibrium"	);
    em_data faL_m 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										0.001,
    										1620.15,
    										"faL",
    										"equilibrium"	);
    em_data fa_m 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										0.001,
    										1620.15,
    										"fa",
    										"equilibrium"	);
    SS_ref_db.gbase[0] = -0.031*SS_ref_db.P + 4.0*qL_eq.gb + 1.57;
    SS_ref_db.gbase[1] = -0.334*SS_ref_db.P + silL_eq.gb + 7.07;
    SS_ref_db.gbase[2] = -0.130*SS_ref_db.P + woL_eq.gb + 0.65;
    SS_ref_db.gbase[3] = -0.156*SS_ref_db.P + 2.0*foL_eq.gb + 7.74;
    SS_ref_db.gbase[4] = -0.054*SS_ref_db.P + 2.0*faL_eq.gb + 13.85;
    SS_ref_db.gbase[5] = -0.092*SS_ref_db.P + abL_eq.gb - qL_eq.gb + 11.31;
    SS_ref_db.gbase[6] = -0.041*SS_ref_db.P + 0.5*hemL_eq.gb + 2.93;
    SS_ref_db.gbase[7] = 0.244*SS_ref_db.P + 0.5*eskL_eq.gb + 25.02;
    SS_ref_db.gbase[8] = -0.235*SS_ref_db.P + ruL_eq.gb - 6.24;
    SS_ref_db.gbase[9] = -0.202*SS_ref_db.P + kspL_eq.gb - qL_eq.gb + 11.69;
    SS_ref_db.gbase[10] = 0.052*SS_ref_db.P + 0.055*SS_ref_db.T - qL_eq.gb + silL_eq.gb + woL_eq.gb - 106.16;
    SS_ref_db.gbase[11] = 0.00065*SS_ref_db.P - 0.0041*SS_ref_db.T + h2oL_eq.gb + 3.59;
    {
        double D_fa  = (-0.054*SS_ref_db.P + 2.0*faL_eq.gb + 13.85) - 2.0*fa_eq.gb;
        double D_fa0 = (-0.054*0.001 + 2.0*faL_m.gb + 13.85) - 2.0*fa_m.gb;
        SS_ref_db.gbase[12] = 2.0*teph_eq.gb + D_fa - D_fa0;
    }
    
    SS_ref_db.ElShearMod[0] 	= 4.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= abL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*hemL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*eskL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= ruL_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= kspL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -qL_eq.ElShearMod + silL_eq.ElShearMod + woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[11] 	= h2oL_eq.ElShearMod;
    SS_ref_db.ElShearMod[12] 	= 2.0*faL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= silL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= abL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*hemL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*eskL_eq.C[i];
        SS_ref_db.Comp[8][i] 	= ruL_eq.C[i];
        SS_ref_db.Comp[9][i] 	= kspL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -qL_eq.C[i] + silL_eq.C[i] + woL_eq.C[i];
        SS_ref_db.Comp[11][i] 	= h2oL_eq.C[i];
        SS_ref_db.Comp[12][i] 	= 2.0*teph_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 0.25-eps; //test to fix TiO2 pure melt
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = 0.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    SS_ref_db.bounds_ref[10][0] = 0.0+eps;  SS_ref_db.bounds_ref[10][1] = 1.0-eps;
    SS_ref_db.bounds_ref[11][0] = 0.0+eps;  SS_ref_db.bounds_ref[11][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){ 					
		SS_ref_db.z_em[11]          = 0.0;
        SS_ref_db.d_em[11]           = 1.0;
		SS_ref_db.bounds_ref[10][0] = 0.0; 
		SS_ref_db.bounds_ref[10][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0;
		SS_ref_db.bounds_ref[8][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}


	/* pin: wo1L+ctL (CaO). p[wo1L]=0.75*x0*x9+x0-x9, p[ctL]=x9 (px_ig_liq), so
	   p[wo1L]+p[ctL]=x0*(0.75*x9+1) - pinning x0("wo") alone only zeroes that SUM (same
	   glm/mrb mistake as ig_amp: wo1L ends up = -ctL, a near-cancellation, not each
	   individually 0). x9("yct", the order parameter) must ALSO be pinned. This is safe for
	   every other endmember: x9 only ever appears there as an additive "+x[k]" term inside a
	   (0.75*x9+1)-type bracket, never as its own bare factor, so pinning it to 0 just removes
	   the order-parameter correction rather than zeroing anything else (verified via
	   px_ig_liq, same check that caught the ig_amp/ig_fper mistakes). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* wo1L */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.z_em[10]         = 0.0;      /* ctL */
        SS_ref_db.d_em[10]         = 1.0;
		SS_ref_db.bounds_ref[9][0] = 0.0;
		SS_ref_db.bounds_ref[9][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.MnO_id] == 0.){
		SS_ref_db.z_em[12]          = 0.0;
        SS_ref_db.d_em[12]          = 1.0;
		SS_ref_db.bounds_ref[11][0] = 0.0;
		SS_ref_db.bounds_ref[11][1] = 0.0;
	}
    return SS_ref_db;
}



/**
  retrieve reference thermodynamic data for muscovite
*/
SS_ref G_SS_ig_mu_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mu_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mu","cel","fcel","pa","mam","fmu"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","n","c"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xKA","xNaA","xCaA","xMgM2A","xFeM2A","xAlM2A","xAlM2B","xFe3M2B","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 0.2*SS_ref_db.P;
    SS_ref_db.W[1] = 0.2*SS_ref_db.P;
    SS_ref_db.W[2] = 0.353*SS_ref_db.P + 0.0034*SS_ref_db.T + 10.12;
    SS_ref_db.W[3] = 35.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[7] = 50.0;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[10] = 50.0;
    SS_ref_db.W[11] = 0.0;
    SS_ref_db.W[12] = 15.0;
    SS_ref_db.W[13] = 30.0;
    SS_ref_db.W[14] = 35.0;
    
    SS_ref_db.v[0] = 0.63;
    SS_ref_db.v[1] = 0.63;
    SS_ref_db.v[2] = 0.63;
    SS_ref_db.v[3] = 0.37;
    SS_ref_db.v[4] = 0.63;
    SS_ref_db.v[5] = 0.63;
    
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data cel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cel", 
    										"equilibrium"	);
    
    em_data fcel_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"fcel", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data ma_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ma", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mu_eq.gb;
    SS_ref_db.gbase[1] 		= cel_eq.gb;
    SS_ref_db.gbase[2] 		= fcel_eq.gb;
    SS_ref_db.gbase[3] 		= pa_eq.gb;
    SS_ref_db.gbase[4] 		= ma_eq.gb + 5.0; //6.5 from Eleanor?
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mu_eq.gb + 25.0;
    
    SS_ref_db.ElShearMod[0] 	= mu_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= cel_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fcel_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= pa_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= ma_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mu_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mu_eq.C[i];
        SS_ref_db.Comp[1][i] 	= cel_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fcel_eq.C[i];
        SS_ref_db.Comp[3][i] 	= pa_eq.C[i];
        SS_ref_db.Comp[4][i] 	= ma_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mu_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    
	/* define box bounds according to bulk-rock */
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
		SS_ref_db.bounds_ref[2][0] = eps;
		SS_ref_db.bounds_ref[2][1] = eps;
	}


	/* pin: mam (CaO) - p[mam]=x4, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* pin: pa (Na2O) - p[pa]=x3, single var, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	return SS_ref_db;
}

/**
  retrieve reference thermodynamic data for olivine
*/
SS_ref G_SS_ig_ol_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ol_H18");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mont","fa","fo","cfm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","c","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xMgM2","xFeM2","xCaM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 24.0;
    SS_ref_db.W[1] = 38.0;
    SS_ref_db.W[2] = 24.0;
    SS_ref_db.W[3] = 9.0;
    SS_ref_db.W[4] = 4.5;
    SS_ref_db.W[5] = 4.5;
    
    
    em_data mont_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"mont", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mont_eq.gb;
    SS_ref_db.gbase[1] 		= fa_eq.gb;
    SS_ref_db.gbase[2] 		= fo_eq.gb;
    SS_ref_db.gbase[3] 		= 0.5*fa_eq.gb + 0.5*fo_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mont_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fa_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fo_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.5*fa_eq.ElShearMod + 0.5*fo_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mont_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fa_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fo_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.5*fa_eq.C[i] + 0.5*fo_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -0.5+eps;  SS_ref_db.bounds_ref[2][1] = 0.5-eps;
    

	/* pin: mont (CaO) - p[mont]=x1, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
    return SS_ref_db;
}

/**
  retrieve reference thermodynamic data for orthopyroxene
*/
SS_ref G_SS_ig_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","odi","mgts","cren","obuf","mess","ojd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","Q","f","t","cr","j"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xCrM1","xTiM1","xMgM2","xFeM2","xCaM2","xNaM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 7.00;
    SS_ref_db.W[1] = 3.50;
    SS_ref_db.W[2] = 0.15*SS_ref_db.P + 29.0;
    SS_ref_db.W[3] = 12.5 - 0.04*SS_ref_db.P;
    SS_ref_db.W[4] = 8.00;
    SS_ref_db.W[5] = 6.00;
    SS_ref_db.W[6] = 8.00;
    SS_ref_db.W[7] = 35.0;
    SS_ref_db.W[8] = 4.50;
    SS_ref_db.W[9] = 0.08*SS_ref_db.P + 23.0;
    SS_ref_db.W[10] = 11.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[11] = 10.0;
    SS_ref_db.W[12] = 7.00;
    SS_ref_db.W[13] = 10.0;
    SS_ref_db.W[14] = 35.0;
    SS_ref_db.W[15] = 0.08*SS_ref_db.P + 19.0;
    SS_ref_db.W[16] = 15.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[17] = 12.0;
    SS_ref_db.W[18] = 8.00;
    SS_ref_db.W[19] = 12.0;
    SS_ref_db.W[20] = 35.0;
    SS_ref_db.W[21] = 75.5 - 0.84*SS_ref_db.P;
    SS_ref_db.W[22] = 20.0;
    SS_ref_db.W[23] = 40.0;
    SS_ref_db.W[24] = 20.0;
    SS_ref_db.W[25] = 35.0;
    SS_ref_db.W[26] = 2.00;
    SS_ref_db.W[27] = 10.0;
    SS_ref_db.W[28] = 2.00;
    SS_ref_db.W[29] = 7.00;
    SS_ref_db.W[30] = 6.00;
    SS_ref_db.W[31] = 2.00;
    SS_ref_db.W[32] = -11.0;
    SS_ref_db.W[33] = 6.00;
    SS_ref_db.W[34] = 20.0;
    SS_ref_db.W[35] = -11.0;
    
    SS_ref_db.v[0] = 1.00;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 1.00;
    SS_ref_db.v[3] = 1.20;
    SS_ref_db.v[4] = 1.00;
    SS_ref_db.v[5] = 1.00;
    SS_ref_db.v[6] = 1.00;
    SS_ref_db.v[7] = 1.00;
    SS_ref_db.v[8] = 1.20;
    
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data mgts_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    em_data cats_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data kos_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kos", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 6.6;
    SS_ref_db.gbase[3] 		= 0.005*SS_ref_db.P + di_eq.gb + 2.8;
    SS_ref_db.gbase[4] 		= mgts_eq.gb;
    SS_ref_db.gbase[5] 		= 0.14*SS_ref_db.P -di_eq.gb + cats_eq.gb + en_eq.gb -jd_eq.gb + kos_eq.gb - 6.0;
    SS_ref_db.gbase[6] 		= 0.37*SS_ref_db.P - 0.0051*SS_ref_db.T - 0.5*cor_eq.gb + mgts_eq.gb + 0.5*per_eq.gb + 0.5*ru_eq.gb - 3.91;
    SS_ref_db.gbase[7] 		= acm_eq.gb -jd_eq.gb + mgts_eq.gb + 3.0;
    SS_ref_db.gbase[8] 		= jd_eq.gb + 18.2;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -di_eq.ElShearMod + cats_eq.ElShearMod + en_eq.ElShearMod -jd_eq.ElShearMod + kos_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= -0.5*cor_eq.ElShearMod + mgts_eq.ElShearMod + 0.5*per_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= acm_eq.ElShearMod -jd_eq.ElShearMod + mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= di_eq.C[i];
        SS_ref_db.Comp[4][i] 	= mgts_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -di_eq.C[i] + cats_eq.C[i] + en_eq.C[i] -jd_eq.C[i] + kos_eq.C[i];
        SS_ref_db.Comp[6][i] 	= -0.5*cor_eq.C[i] + mgts_eq.C[i] + 0.5*per_eq.C[i] + 0.5*ru_eq.C[i];
        SS_ref_db.Comp[7][i] 	= acm_eq.C[i] -jd_eq.C[i] + mgts_eq.C[i];
        SS_ref_db.Comp[8][i] 	= jd_eq.C[i];
    }
    
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
    

	/* pin: odi (CaO) - p[odi]=x2, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* pin: ojd (Na2O) - p[ojd]=x7, single var, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0;
		SS_ref_db.bounds_ref[7][1] = 0.0;
	}
    return SS_ref_db;
}

/**
  retrieve reference thermodynamic data for plagioclase4T (late 2021 update of TC, given by Eleanor)
*/
SS_ref G_SS_ig_fsp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fsp_H22");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ab","an","san"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xKA","xAlTB","xSiTB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = -0.04*SS_ref_db.P - 0.00935*SS_ref_db.T + 14.6;
    SS_ref_db.W[1] = 0.338*SS_ref_db.P - 0.00957*SS_ref_db.T + 24.1;
    SS_ref_db.W[2] = 48.5 - 0.13*SS_ref_db.P;
    
    SS_ref_db.v[0] = 0.674;
    SS_ref_db.v[1] = 0.55;
    SS_ref_db.v[2] = 1.0;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    SS_ref_db.gbase[2] 		= san_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

    if (z_b.bulk_rock[z_b.K2O_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}

	/* an=p[1]=x0 (CaO), san=p[2]=x1 (K2O), ab=p[0]=1-x0-x1 (Na2O, baseline - no bare pin).
	   A soft penalty alone cannot force the ab baseline exactly to 0 (NLopt just
	   settles at a small nonzero residual) - it only works combined with a bound
	   that clamps the OTHER variable to the opposite extreme (1), making x0+x1=1
	   exact. CaO=Na2O=0 forces x0=0 (an) AND x1=1 (san pure); K2O=Na2O=0 forces
	   x1=0 (san) AND x0=1 (an pure). All-three-zero has no valid corner at all
	   (p[0]+p[1]+p[2]=1 always) - handled as a whole-phase disable in the dispatch
	   table. Only CaO!=0 && K2O!=0 && Na2O==0 has no exact pin available (x0+x1=1
	   is a linear constraint, not a box constraint) - kept on the soft penalty
	   (documented residual-leak limitation). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;
		SS_ref_db.bounds_ref[1][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	else {
		/* pin: an (CaO) - p[an]=x0, single var, clean */
		if (z_b.bulk_rock[z_b.CaO_id] == 0.){
			SS_ref_db.z_em[1]          = 0.0;
			SS_ref_db.d_em[1]          = 1.0;
			SS_ref_db.bounds_ref[0][0] = 0.0;
			SS_ref_db.bounds_ref[0][1] = 0.0;
		}
		/* pin: san (K2O) - p[san]=x1, single var, clean */
		if (z_b.bulk_rock[z_b.K2O_id] == 0.){
			SS_ref_db.z_em[2]          = 0.0;
			SS_ref_db.d_em[2]          = 1.0;
			SS_ref_db.bounds_ref[1][0] = 0.0;
			SS_ref_db.bounds_ref[1][1] = 0.0;
		}
		/* penalty: ab (Na2O, baseline, unpinnable in this branch) - p[ab]=1-x0-x1 */
		if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
			double na_penalty_coeff = 1.0e6;
			for (i = 0; i < n_em; i++){
				SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
			}
		}
	}

    return SS_ref_db;
}


/**
  retrieve reference thermodynamic data for spinel
*/
SS_ref G_SS_ig_spl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"spl_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"nsp","isp","nhc","ihc","nmt","imt","pcr","qndm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","t","Q1","Q2","Q3"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgT","xFeT","xAlT","xFe3T","xMgM","xFeM","xAlM","xFe3M","xCrM","xTiM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = -6.700;
    SS_ref_db.W[1] = 3.600;
    SS_ref_db.W[2] = -9.800;
    SS_ref_db.W[3] = 43.20;
    SS_ref_db.W[4] = 49.50;
    SS_ref_db.W[5] = -0.08*SS_ref_db.P - 38.4;
    SS_ref_db.W[6] = 40.00;
    SS_ref_db.W[7] = 2.700;
    SS_ref_db.W[8] = -3.500;
    SS_ref_db.W[9] = 36.80;
    SS_ref_db.W[10] = 20.70;
    SS_ref_db.W[11] = -0.08*SS_ref_db.P - 21.6;
    SS_ref_db.W[12] = 38.20;
    SS_ref_db.W[13] = -6.000;
    SS_ref_db.W[14] = 17.50;
    SS_ref_db.W[15] = 51.60;
    SS_ref_db.W[16] = -53.80;
    SS_ref_db.W[17] = 25.70;
    SS_ref_db.W[18] = -4.100;
    SS_ref_db.W[19] = 10.00;
    SS_ref_db.W[20] = -38.80;
    SS_ref_db.W[21] = 21.00;
    SS_ref_db.W[22] = 18.10;
    SS_ref_db.W[23] = 12.10;
    SS_ref_db.W[24] = 5.200;
    SS_ref_db.W[25] = -8.700;
    SS_ref_db.W[26] = 21.50;
    SS_ref_db.W[27] = 15.00;
    
    SS_ref_db.v[0] = 1.000;
    SS_ref_db.v[1] = 1.000;
    SS_ref_db.v[2] = 1.000;
    SS_ref_db.v[3] = 1.000;
    SS_ref_db.v[4] = 1.000;
    SS_ref_db.v[5] = 1.000;
    SS_ref_db.v[6] = 1.000;
    SS_ref_db.v[7] = 0.9000;
    
    
    em_data sp_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"ordered"	);
    
    em_data herc_or 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"ordered"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    em_data picr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"picr", 
    										"equilibrium"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    
    SS_ref_db.gbase[0] 		= sp_or.gb;
    SS_ref_db.gbase[1] 		= -0.005763*SS_ref_db.T + sp_or.gb + 23.5;
    SS_ref_db.gbase[2] 		= herc_or.gb;
    SS_ref_db.gbase[3] 		= -0.005763*SS_ref_db.T + herc_or.gb + 23.6;
    SS_ref_db.gbase[4] 		= 0.005763*SS_ref_db.T + mt_eq.gb;
    SS_ref_db.gbase[5] 		= mt_eq.gb + 0.3;
    SS_ref_db.gbase[6] 		= picr_eq.gb;
    SS_ref_db.gbase[7] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= picr_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= sp_or.C[i];
        SS_ref_db.Comp[1][i] 	= sp_or.C[i];
        SS_ref_db.Comp[2][i] 	= herc_or.C[i];
        SS_ref_db.Comp[3][i] 	= herc_or.C[i];
        SS_ref_db.Comp[4][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[5][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[6][i] 	= picr_eq.C[i];
        SS_ref_db.Comp[7][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = -1.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 
		SS_ref_db.z_em[6]          = 0.0;
		SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[4] = -1.0;
    SS_ref_db.idOrderVar[5] = -1.0;
    SS_ref_db.idOrderVar[6] = -1.0;

	return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mb_chl
*/
SS_ref G_SS_ig_chl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"chl_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"clin","afchl","ames","daph","ochl1","ochl4","f3clin"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","QAl","Q1","Q4"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xMgM23","xFeM23","xMgM4","xFeM4","xFe3M4","xAlM4","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 17.0;
    SS_ref_db.W[1] = 17.0;
    SS_ref_db.W[2] = 20.0;
    SS_ref_db.W[3] = 30.0;
    SS_ref_db.W[4] = 21.0;
    SS_ref_db.W[5] = 2.00;
    SS_ref_db.W[6] = 16.0;
    SS_ref_db.W[7] = 37.0;
    SS_ref_db.W[8] = 20.0;
    SS_ref_db.W[9] = 4.00;
    SS_ref_db.W[10] = 15.0;
    SS_ref_db.W[11] = 30.0;
    SS_ref_db.W[12] = 29.0;
    SS_ref_db.W[13] = 13.0;
    SS_ref_db.W[14] = 19.0;
    SS_ref_db.W[15] = 18.0;
    SS_ref_db.W[16] = 33.0;
    SS_ref_db.W[17] = 22.0;
    SS_ref_db.W[18] = 24.0;
    SS_ref_db.W[19] = 28.6;
    SS_ref_db.W[20] = 19.0;
    
    
    em_data clin_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"clin", 
    										"equilibrium"	);
    
    em_data afchl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"afchl", 
    										"equilibrium"	);
    
    em_data ames_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ames", 
    										"equilibrium"	);
    
    em_data daph_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"daph", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= clin_eq.gb;
    SS_ref_db.gbase[1] 		= afchl_eq.gb;
    SS_ref_db.gbase[2] 		= ames_eq.gb;
    SS_ref_db.gbase[3] 		= daph_eq.gb;
    SS_ref_db.gbase[4] 		= afchl_eq.gb -clin_eq.gb + daph_eq.gb + 3.0;
    SS_ref_db.gbase[5] 		= afchl_eq.gb - 0.2*clin_eq.gb + 0.2*daph_eq.gb + 2.4;
    SS_ref_db.gbase[6] 		= 0.5*andr_eq.gb + clin_eq.gb - 0.5*gr_eq.gb + 2.0;
    
    SS_ref_db.ElShearMod[0] 	= clin_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= afchl_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= ames_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= afchl_eq.ElShearMod -clin_eq.ElShearMod + daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= afchl_eq.ElShearMod - 0.2*clin_eq.ElShearMod + 0.2*daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*andr_eq.ElShearMod + clin_eq.ElShearMod - 0.5*gr_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= clin_eq.C[i];
        SS_ref_db.Comp[1][i] 	= afchl_eq.C[i];
        SS_ref_db.Comp[2][i] 	= ames_eq.C[i];
        SS_ref_db.Comp[3][i] 	= daph_eq.C[i];
        SS_ref_db.Comp[4][i] 	= afchl_eq.C[i] -clin_eq.C[i] + daph_eq.C[i];
        SS_ref_db.Comp[5][i] 	= afchl_eq.C[i] - 0.2*clin_eq.C[i] + 0.2*daph_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*andr_eq.C[i] + clin_eq.C[i] - 0.5*gr_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O				
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
    return SS_ref_db;
}

/**************************************************************************************/
/**************************************************************************************/
/*****************IGNEOUS ALKALINE DRY DATABASE (Weller et al., 2024)******************/
/**************************************************************************************/
/**************************************************************************************/
SS_ref G_SS_igaw_bi_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info  z_b, double eps){	
    strcpy(SS_ref_db.fName,"bi_H26");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"phl","annm","obi","eas","tbi","fbi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","t","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xFeM3","xFe3M3","xTiM3","xAlM3","xMgM12","xFeM12","xSiT","xAlT","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.00;
    SS_ref_db.W[1] = 4.000;
    SS_ref_db.W[2] = 10.00;
    SS_ref_db.W[3] = 30.00;
    SS_ref_db.W[4] = 14.00;
    SS_ref_db.W[5] = 8.000;
    SS_ref_db.W[6] = 0.0;
    SS_ref_db.W[7] = 32.00;
    SS_ref_db.W[8] = 4.000;
    SS_ref_db.W[9] = 7.000;
    SS_ref_db.W[10] = 24.00;
    SS_ref_db.W[11] = 7.000;
    SS_ref_db.W[12] = 40.00;
    SS_ref_db.W[13] = 1.000;
    SS_ref_db.W[14] = 40.00;
    
    
    em_data phl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"phl", 
    										"equilibrium"	);
    
    em_data ann_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ann", 
    										"equilibrium"	);
    
    em_data east_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"east", 
    										"equilibrium"	);
    
    em_data br_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"br", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= phl_eq.gb;
    SS_ref_db.gbase[1] 		= ann_eq.gb - 1.0;
    SS_ref_db.gbase[2] 		= 1.0/3.0*ann_eq.gb + 2.0/3.0*phl_eq.gb - 6.0;
    SS_ref_db.gbase[3] 		= east_eq.gb + 2.2;
    SS_ref_db.gbase[4] 		= -br_eq.gb + phl_eq.gb + ru_eq.gb + 55.0;
    SS_ref_db.gbase[5] 		= acm_eq.gb + east_eq.gb - jd_eq.gb - 7.2;
    
    SS_ref_db.ElShearMod[0] 	= phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ann_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 1.0/3.0*ann_eq.ElShearMod + 2.0/3.0*phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= east_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -br_eq.ElShearMod + phl_eq.ElShearMod + ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= acm_eq.ElShearMod + east_eq.ElShearMod - jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= phl_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ann_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 1.0/3.0*ann_eq.C[i] + 2.0/3.0*phl_eq.C[i];
        SS_ref_db.Comp[3][i] 	= east_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -br_eq.C[i] + phl_eq.C[i] + ru_eq.C[i];
        SS_ref_db.Comp[5][i] 	= acm_eq.C[i] + east_eq.C[i] - jd_eq.C[i];
    }
	
	
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
	SS_ref_db.bounds_ref[4][0] = -1.0+eps;	SS_ref_db.bounds_ref[4][1] = 1.0-eps;	

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}


    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[4] = -1.0;

    return SS_ref_db;
}

SS_ref G_SS_igaw_amp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"amp_H26");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"tr","tsm","prgm","glm","cumm","grnm","a","b","mrb","kprg","tts"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","k","c","f","t","Q1","Q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xvA","xNaA","xKA","xMgM13","xFeM13","xMgM2","xFeM2","xAlM2","xFe3M2","xTiM2","xCaM4","xMgM4","xFeM4","xNaM4","xSiT1","xAlT1","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 20.0;
    SS_ref_db.W[1] = 25.0;
    SS_ref_db.W[2] = 65.0;
    SS_ref_db.W[3] = 45.0;
    SS_ref_db.W[4] = 75.0;
    SS_ref_db.W[5] = 57.0;
    SS_ref_db.W[6] = 63.0;
    SS_ref_db.W[7] = 52.0;
    SS_ref_db.W[8] = 30.0;
    SS_ref_db.W[9] = 85.0;
    SS_ref_db.W[10] = -40.0;
    SS_ref_db.W[11] = 25.0;
    SS_ref_db.W[12] = 70.0;
    SS_ref_db.W[13] = 80.0;
    SS_ref_db.W[14] = 70.0;
    SS_ref_db.W[15] = 72.5;
    SS_ref_db.W[16] = 20.0;
    SS_ref_db.W[17] = -40.0;
    SS_ref_db.W[18] = 35.0;
    SS_ref_db.W[19] = 50.0;
    SS_ref_db.W[20] = 90.0;
    SS_ref_db.W[21] = 106.7;
    SS_ref_db.W[22] = 94.8;
    SS_ref_db.W[23] = 94.8;
    SS_ref_db.W[24] = 40.0;
    SS_ref_db.W[25] = 8.0;
    SS_ref_db.W[26] = 15.0;
    SS_ref_db.W[27] = 100.0;
    SS_ref_db.W[28] = 113.5;
    SS_ref_db.W[29] = 100.0;
    SS_ref_db.W[30] = 111.2;
    SS_ref_db.W[31] = 0.0;
    SS_ref_db.W[32] = 54.0;
    SS_ref_db.W[33] = 75.0;
    SS_ref_db.W[34] = 33.0;
    SS_ref_db.W[35] = 18.0;
    SS_ref_db.W[36] = 23.0;
    SS_ref_db.W[37] = 80.0;
    SS_ref_db.W[38] = 87.0;
    SS_ref_db.W[39] = 100.0;
    SS_ref_db.W[40] = 12.0;
    SS_ref_db.W[41] = 8.0;
    SS_ref_db.W[42] = 91.0;
    SS_ref_db.W[43] = 96.0;
    SS_ref_db.W[44] = 65.0;
    SS_ref_db.W[45] = 20.0;
    SS_ref_db.W[46] = 80.0;
    SS_ref_db.W[47] = 94.0;
    SS_ref_db.W[48] = 95.0;
    SS_ref_db.W[49] = 90.0;
    SS_ref_db.W[50] = 94.0;
    SS_ref_db.W[51] = 95.0;
    SS_ref_db.W[52] = 50.0;
    SS_ref_db.W[53] = 50.0;
    SS_ref_db.W[54] = 35.0;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.5;
    SS_ref_db.v[2] = 1.7;
    SS_ref_db.v[3] = 0.8;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.0;
    SS_ref_db.v[7] = 1.0;
    SS_ref_db.v[8] = 0.8;
    SS_ref_db.v[9] = 1.7;
    SS_ref_db.v[10] = 1.5;
    
    
    em_data tr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data ts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ts", 
    										"equilibrium"	);
    
    em_data parg_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"parg", 
    										"equilibrium"	);
    
    em_data gl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data cumm_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"cumm", 
    										"equilibrium"	);
    
    em_data grun_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"grun", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data dsp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
											SS_ref_db.P,
											SS_ref_db.T,
    										"dsp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= tr_eq.gb;
    SS_ref_db.gbase[1] 		= ts_eq.gb + 10.0;
    SS_ref_db.gbase[2] 		= parg_eq.gb - 10.0;
    SS_ref_db.gbase[3] 		= gl_eq.gb - 3.0;
    SS_ref_db.gbase[4] 		= cumm_eq.gb;
    SS_ref_db.gbase[5] 		= grun_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= 3.0/7.0*cumm_eq.gb + 4.0/7.0*grun_eq.gb - 11.2;
    SS_ref_db.gbase[7] 		= 2.0/7.0*cumm_eq.gb + 5.0/7.0*grun_eq.gb - 13.8;
    SS_ref_db.gbase[8] 		= andr_eq.gb + gl_eq.gb - gr_eq.gb;
    SS_ref_db.gbase[9] 		= mu_eq.gb - pa_eq.gb + parg_eq.gb + 10.0;
    SS_ref_db.gbase[10] 		= -2.0*dsp_eq.gb + 2.0*ru_eq.gb + ts_eq.gb + 95.0;
    
    SS_ref_db.ElShearMod[0] 	= tr_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ts_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gl_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= cumm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 3.0/7.0*cumm_eq.ElShearMod + 4.0/7.0*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 2.0/7.0*cumm_eq.ElShearMod + 5.0/7.0*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= andr_eq.ElShearMod + gl_eq.ElShearMod - gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= mu_eq.ElShearMod - pa_eq.ElShearMod + parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -2.0*dsp_eq.ElShearMod + 2.0*ru_eq.ElShearMod + ts_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= tr_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ts_eq.C[i];
        SS_ref_db.Comp[2][i] 	= parg_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gl_eq.C[i];
        SS_ref_db.Comp[4][i] 	= cumm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= grun_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 3.0/7.0*cumm_eq.C[i] + 4.0/7.0*grun_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 2.0/7.0*cumm_eq.C[i] + 5.0/7.0*grun_eq.C[i];
        SS_ref_db.Comp[8][i] 	= andr_eq.C[i] + gl_eq.C[i] - gr_eq.C[i];
        SS_ref_db.Comp[9][i] 	= mu_eq.C[i] - pa_eq.C[i] + parg_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -2.0*dsp_eq.C[i] + 2.0*ru_eq.C[i] + ts_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = -1.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = -1.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[10]          = 0.0;
        SS_ref_db.d_em[10]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
    if (z_b.bulk_rock[z_b.K2O_id] == 0.){ 					
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    // SS_ref_db.orderVar      = 1;
    // SS_ref_db.idOrderVar[8] = -1.0;
    // SS_ref_db.idOrderVar[9] = -1.0;



	/* pin: glm+mrb (Na2O). p[glm]=x2-x6, p[mrb]=x6 (px_ig_amp), so p[glm]+p[mrb]=x2 - pinning
	   x2("z") alone only zeroes that SUM (glm ends up = -mrb, a near-cancellation, not each
	   individually 0 - this was the original ig_amp mistake). x6("f") must ALSO be pinned -
	   it's the same variable the O==0 block above already pins, so this just adds a second,
	   independent trigger for it. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;      /* glm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[8]          = 0.0;      /* mrb */
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}
	/* penalty: prgm+kprg (Na2O) - p[prgm]=x3*(1-x4), p[kprg]=x3*x4 (px_ig_amp), product-coupled
	   via the shared "a" variable x3 - genuinely not separable the way glm/mrb are, since x3=0
	   would incorrectly also kill kprg (a legitimate K2O-only endmember) even when K2O>0. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		double na_penalty_coeff = 1.0e6;
		SS_ref_db.ox_penalty[2] += na_penalty_coeff * SS_ref_db.Comp[2][z_b.Na2O_id]; /* prgm */
		SS_ref_db.ox_penalty[9] += na_penalty_coeff * SS_ref_db.Comp[9][z_b.Na2O_id]; /* kprg */
	}
	/* penalty: any endmember carrying CaO - tr (em0) is amp's own baseline/reference
	   endmember (like fsp's ab), unconditionally calcic, so unpinnable; tsm/prgm/kprg/tts
	   also carry Ca per their gbase formulas. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}
	return SS_ref_db;
}

SS_ref G_SS_igaw_fl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fl_H26");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"qfL","slfL","wofL","fofL","fafL","jdfL","hmfL","ekfL","tifL","kjfL","H2O"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"wo","sl","fo","fa","jd","hm","ek","ti","kj","h2o"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"pq","psl","pwo","pfo","pfa","pjd","phm","pek","pti","pkj","ph2o","fac"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 0.0;
    SS_ref_db.W[1] = 0.0;
    SS_ref_db.W[2] = 0.0;
    SS_ref_db.W[3] = 0.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 0.0;
    SS_ref_db.W[7] = 0.0;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 71.5 - 0.89*SS_ref_db.P;
    SS_ref_db.W[10] = 0.0;
    SS_ref_db.W[11] = 0.0;
    SS_ref_db.W[12] = 0.0;
    SS_ref_db.W[13] = 0.0;
    SS_ref_db.W[14] = 0.0;
    SS_ref_db.W[15] = 0.0;
    SS_ref_db.W[16] = 0.0;
    SS_ref_db.W[17] = 0.0;
    SS_ref_db.W[18] = 55.4 - 0.91*SS_ref_db.P;
    SS_ref_db.W[19] = 0.0;
    SS_ref_db.W[20] = 0.0;
    SS_ref_db.W[21] = 0.0;
    SS_ref_db.W[22] = 0.0;
    SS_ref_db.W[23] = 0.0;
    SS_ref_db.W[24] = 0.0;
    SS_ref_db.W[25] = 0.0;
    SS_ref_db.W[26] = 83.7 - 0.61*SS_ref_db.P;
    SS_ref_db.W[27] = 0.0;
    SS_ref_db.W[28] = 0.0;
    SS_ref_db.W[29] = 0.0;
    SS_ref_db.W[30] = 0.0;
    SS_ref_db.W[31] = 0.0;
    SS_ref_db.W[32] = 0.0;
    SS_ref_db.W[33] = 82.9 - 1.26*SS_ref_db.P;
    SS_ref_db.W[34] = 0.0;
    SS_ref_db.W[35] = 0.0;
    SS_ref_db.W[36] = 0.0;
    SS_ref_db.W[37] = 0.0;
    SS_ref_db.W[38] = 0.0;
    SS_ref_db.W[39] = 77.7 - 1.41*SS_ref_db.P;
    SS_ref_db.W[40] = 0.0;
    SS_ref_db.W[41] = 0.0;
    SS_ref_db.W[42] = 0.0;
    SS_ref_db.W[43] = 0.0;
    SS_ref_db.W[44] = 46.1 - 0.83*SS_ref_db.P;
    SS_ref_db.W[45] = 0.0;
    SS_ref_db.W[46] = 0.0;
    SS_ref_db.W[47] = 0.0;
    SS_ref_db.W[48] = 73.0 - 0.66*SS_ref_db.P;
    SS_ref_db.W[49] = 0.0;
    SS_ref_db.W[50] = 0.0;
    SS_ref_db.W[51] = 73.0 - 0.66*SS_ref_db.P;
    SS_ref_db.W[52] = 0.0;
    SS_ref_db.W[53] = 75.9 - 0.66*SS_ref_db.P;
    SS_ref_db.W[54] = 49.6 - 1.31*SS_ref_db.P;
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data silL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data hemL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hemL", 
    										"equilibrium"	);
    
    em_data eskL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"eskL", 
    										"equilibrium"	);
    
    em_data ruL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ruL", 
    										"equilibrium"	);
    
    em_data kspL_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data H2O_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"H2O", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= -0.071*z_b.P + 4.0*qL_eq.gb + 2.65;
    SS_ref_db.gbase[1] 		= -0.386*z_b.P + silL_eq.gb + 6.29;
    SS_ref_db.gbase[2] 		= -0.161*z_b.P + woL_eq.gb - 0.2;
    SS_ref_db.gbase[3] 		= -0.125*z_b.P + 2.0*foL_eq.gb + 7.56;
    SS_ref_db.gbase[4] 		= -0.103*z_b.P + 2.0*faL_eq.gb + 15.54;
    SS_ref_db.gbase[5] 		= -0.385*z_b.P + abL_eq.gb - qL_eq.gb + 10.59;
    SS_ref_db.gbase[6] 		= -0.077*z_b.P + hemL_eq.gb/2.0 + 4.05;
    SS_ref_db.gbase[7] 		= 0.245*z_b.P + eskL_eq.gb/2.0 + 24.75;
    SS_ref_db.gbase[8] 		= -0.484*z_b.P + ruL_eq.gb + 5.69;
    SS_ref_db.gbase[9] 		= -0.345*z_b.P + kspL_eq.gb - qL_eq.gb + 12.21;
    SS_ref_db.gbase[10] 	= H2O_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= 4.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= abL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*hemL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*eskL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= ruL_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= kspL_eq.ElShearMod - qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= H2O_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= silL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 2.*foL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 2.*faL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= abL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= hemL_eq.C[i]/2.;
        SS_ref_db.Comp[7][i] 	= eskL_eq.C[i]/2.;
        SS_ref_db.Comp[8][i] 	= ruL_eq.C[i];
        SS_ref_db.Comp[9][i] 	= kspL_eq.C[i] - qL_eq.C[i];
        SS_ref_db.Comp[10][i] 	= H2O_eq.C[i];
    }
    
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = 0.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){
		SS_ref_db.z_em[10]         = 0.0;
		SS_ref_db.bounds_ref[9][0] = eps;  
		SS_ref_db.bounds_ref[9][1] = eps;	
	}
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){ 					
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0; 
		SS_ref_db.bounds_ref[8][1] = 0.0;	
	}

	/* pin: wofL (CaO) - p[wofL]=x0, single var, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
	}
	/* pin: jdfL (Na2O) - p[jdfL]=x4, single var, clean, mirrors liq's jdL */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	return SS_ref_db;
}

SS_ref G_SS_igaw_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"liq_H26");
     
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"q4L","sl1L","wo1L","fo2L","fa2L","nmL","hmL","ekL","tiL","kmL","ctL","jdL","enL","kjL","h2o1L"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"wo","sl","fo","fa","ns","hm","ek","ti","ks","h2o","yct","yjd","yen","ykj"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"pq","psl","pwo","pns","phm","pek","pti","pks","pjd","pct","pen","pkj","pol","sumT","xh","xv","mgM","feM","CaM","AlM","sumM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = -0.08*SS_ref_db.P + 12.7;
    SS_ref_db.W[1] = -13.00;
    SS_ref_db.W[2] = -4.24*SS_ref_db.P - 58.4;
    SS_ref_db.W[3] = -0.38*SS_ref_db.P - 14.4;
    SS_ref_db.W[4] = 2.66*SS_ref_db.P - 4.0;
    SS_ref_db.W[5] = 21.5;
    SS_ref_db.W[6] = -1.4;
    SS_ref_db.W[7] = 25.4;
    SS_ref_db.W[8] = 0.36*SS_ref_db.P - 9.2;
    SS_ref_db.W[9] = -15.1;
    SS_ref_db.W[10] = -17.7 - 0.10*SS_ref_db.P;
    SS_ref_db.W[11] = 29.0 - 0.24*SS_ref_db.P;
    SS_ref_db.W[12] = -0.43*SS_ref_db.P - 23.6;
    SS_ref_db.W[13] = -0.90*SS_ref_db.P + 16.3;
     
    SS_ref_db.W[14] = 0.77*SS_ref_db.P - 25.5;
    SS_ref_db.W[15] =  0.16*SS_ref_db.P + 2.1;
    SS_ref_db.W[16] = 3.20;
    SS_ref_db.W[17] = 0.10*SS_ref_db.P - 10.7;
    SS_ref_db.W[18] = -5.0;
    SS_ref_db.W[19] = -2.7;
    SS_ref_db.W[20] = 18.3;
    SS_ref_db.W[21] = -0.34*SS_ref_db.P - 13.5;
    SS_ref_db.W[22] = 3.6;
    SS_ref_db.W[23] = 17.1 - 0.12*SS_ref_db.P;
    SS_ref_db.W[24] = 8.3 - 0.03*SS_ref_db.P;
    SS_ref_db.W[25] = 3.0 + 0.15*SS_ref_db.P;
    SS_ref_db.W[26] = -1.06*SS_ref_db.P + 32.3;
    
    SS_ref_db.W[27] = 0.07*SS_ref_db.P + 20.6;  
    SS_ref_db.W[28] = 16.1;
    SS_ref_db.W[29] = -29.0;
    SS_ref_db.W[30] = 4.9;
    SS_ref_db.W[31] = 5.4;
    SS_ref_db.W[32] = 17.5;
    SS_ref_db.W[33] = -6.6 + 0.13*SS_ref_db.P;
    SS_ref_db.W[34] = 13.4;
    SS_ref_db.W[35] = 0.08*SS_ref_db.P - 1.7;
    SS_ref_db.W[36] = 0.13*SS_ref_db.P + 27.4;
    SS_ref_db.W[37] = -0.43*SS_ref_db.P + 10.6;
    SS_ref_db.W[38] = 0.14*SS_ref_db.P + 31.0;
    
    SS_ref_db.W[39] = 18.0;   
    SS_ref_db.W[40] = 20.9;
    SS_ref_db.W[41] = 5.0;
    SS_ref_db.W[42] = 0.0;
    SS_ref_db.W[43] = 7.1;
    SS_ref_db.W[44] = 0.61*SS_ref_db.P + 11.6;
    SS_ref_db.W[45] = -9.1;
    SS_ref_db.W[46] = 1.6;
    SS_ref_db.W[47] = 0.11*SS_ref_db.P + 0.0;
    SS_ref_db.W[48] = 0.39*SS_ref_db.P + 7.1;
    SS_ref_db.W[49] = 24.1 - 1.58*SS_ref_db.P;
    
    SS_ref_db.W[50] = 8.4;
    SS_ref_db.W[51] = -30.7;
    SS_ref_db.W[52] = 0.0;
    SS_ref_db.W[53] = -6.5;
    SS_ref_db.W[54] = 28.4;
    SS_ref_db.W[55] = -6.0;
    SS_ref_db.W[56] = 0.08*SS_ref_db.P + 11.5;
    SS_ref_db.W[57] = -10.1;
    SS_ref_db.W[58] = 0.08*SS_ref_db.P - 5.9;
    SS_ref_db.W[59] = -1.29*SS_ref_db.P + 15.8;
    
    SS_ref_db.W[60] = 0.0;
    SS_ref_db.W[61] = 0.0;
    SS_ref_db.W[62] = -4.9;
    SS_ref_db.W[63] = 0.55*SS_ref_db.P - 49.5;
    SS_ref_db.W[64] = 14.2;
    SS_ref_db.W[65] = -26.2 - 0.32*SS_ref_db.P;
    SS_ref_db.W[66] = 9.5;
    SS_ref_db.W[67] = 19.5 - 0.12*SS_ref_db.P;
    SS_ref_db.W[68] = -1.35*SS_ref_db.P - 14.1;
    
    SS_ref_db.W[69] = 1.3;
    SS_ref_db.W[70] = 6.5;
    SS_ref_db.W[71] = 0.0;
    SS_ref_db.W[72] = 0.0;
    SS_ref_db.W[73] = 0.01*SS_ref_db.P + 10.3;
    SS_ref_db.W[74] = 0.0;
    SS_ref_db.W[75] = 0.1*SS_ref_db.P + 8.9;
    SS_ref_db.W[76] = 55.0 -0.20*SS_ref_db.P;
    
    SS_ref_db.W[77] = 0.0;
    SS_ref_db.W[78] = 0.0;
    SS_ref_db.W[79] = 0.0;
    SS_ref_db.W[80] = 0.0;
    SS_ref_db.W[81] = -2.0;
    SS_ref_db.W[82] = -4.5;
    SS_ref_db.W[83] = 60.0 -0.20*SS_ref_db.P;
    
    SS_ref_db.W[84] = 0.0;
    SS_ref_db.W[85] = 0.0;
    SS_ref_db.W[86] = 0.0;
    SS_ref_db.W[87] = 8.4;
    SS_ref_db.W[88] = 10.4;
    SS_ref_db.W[89] = 50.0 - 0.22*SS_ref_db.P;
    
    SS_ref_db.W[90] = 10.0;
    SS_ref_db.W[91] = -18.8 + 0.17*SS_ref_db.P;
    SS_ref_db.W[92] = -0.06*SS_ref_db.P + 5.1;
    SS_ref_db.W[93] = 12.1 + 0.46*SS_ref_db.P;
    SS_ref_db.W[94] = -0.08*SS_ref_db.P - 36.4;
    
    SS_ref_db.W[95] = 0.0;
    SS_ref_db.W[96] = -7.0;
    SS_ref_db.W[97] = 25.9;
    SS_ref_db.W[98] = 7.8 - 0.32*SS_ref_db.P;
    
    SS_ref_db.W[99] = 10.0;
    SS_ref_db.W[100] = -0.24*SS_ref_db.P - 8.0;
    SS_ref_db.W[101] = -9.3 - 0.10*SS_ref_db.P;
    
    SS_ref_db.W[102] = 5.5;
    SS_ref_db.W[103] = 0.65*SS_ref_db.P + 4.8;
    
    SS_ref_db.W[104] = -0.10*SS_ref_db.P + 2.3;
    
    SS_ref_db.v[0] = 100.0;
    SS_ref_db.v[1] = 120.0;
    SS_ref_db.v[2] = 140.0;
    SS_ref_db.v[3] = 240.0;
    SS_ref_db.v[4] = 100.0;
    SS_ref_db.v[5] = 100.0;
    SS_ref_db.v[6] = 100.0;
    SS_ref_db.v[7] = 100.0;
    SS_ref_db.v[8] = 100.0;
    SS_ref_db.v[9] = 100.0;
    SS_ref_db.v[10] = 100.0;
    SS_ref_db.v[11] = 120.0;
    SS_ref_db.v[12] = 100.0;
    SS_ref_db.v[13] = 100.0;
    SS_ref_db.v[14] = 65.0;

    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data silL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data hemL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hemL", 
    										"equilibrium"	);
    
    em_data eskL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"eskL", 
    										"equilibrium"	);
    
    em_data ruL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ruL", 
    										"equilibrium"	);
    
    em_data kspL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data watL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"h2oL", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= -0.003*z_b.P + 4.0*qL_eq.gb + 0.73;
    SS_ref_db.gbase[1] 		= -0.292*z_b.P + silL_eq.gb + 5.46;
    SS_ref_db.gbase[2] 		= -0.094*z_b.P + woL_eq.gb + 1.23;
    SS_ref_db.gbase[3] 		= -0.181*z_b.P + 2.0*foL_eq.gb + 12.51;
    SS_ref_db.gbase[4] 		= -0.057*z_b.P + 2.0*faL_eq.gb + 12.88;
    SS_ref_db.gbase[5] 		= 0.482*z_b.P + abL_eq.gb - 2.0*qL_eq.gb - 0.5*silL_eq.gb + 81.89;
    SS_ref_db.gbase[6] 		= -0.059*z_b.P + 0.5*hemL_eq.gb + 4.25;
    SS_ref_db.gbase[7] 		= 0.243*z_b.P + 0.5*eskL_eq.gb + 23.44;
    SS_ref_db.gbase[8] 		= -0.201*z_b.P + ruL_eq.gb - 5.38;
    SS_ref_db.gbase[9] 		= 0.163*z_b.P + kspL_eq.gb - 2.0*qL_eq.gb - 0.5*silL_eq.gb + 78.82;
    SS_ref_db.gbase[10] 		= 0.053*z_b.P + 0.055*z_b.T - 1.0*qL_eq.gb + silL_eq.gb + woL_eq.gb - 110.39;
    SS_ref_db.gbase[11] 		= -0.094*z_b.P + abL_eq.gb - 1.0*qL_eq.gb + 12.92;
    SS_ref_db.gbase[12] 		= -0.077*z_b.P + foL_eq.gb + qL_eq.gb + 4.66;
    SS_ref_db.gbase[13] 		= -0.205*z_b.P + kspL_eq.gb - 1.0*qL_eq.gb + 14.79;
    SS_ref_db.gbase[14] 		= -0.029*z_b.P - 0.003*z_b.T + watL_eq.gb + 3.843;
    
    SS_ref_db.ElShearMod[0] 	= 4.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= abL_eq.ElShearMod - 2.0*qL_eq.ElShearMod - 0.5*silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*hemL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*eskL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= ruL_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= kspL_eq.ElShearMod - 2.0*qL_eq.ElShearMod - 0.5*silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -1.0*qL_eq.ElShearMod + silL_eq.ElShearMod + woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[11] 	= abL_eq.ElShearMod - 1.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[12] 	= foL_eq.ElShearMod + qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[13] 	= kspL_eq.ElShearMod - 1.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[14] 	= watL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= silL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= abL_eq.C[i] - 2.0*qL_eq.C[i] - 0.5*silL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*hemL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*eskL_eq.C[i];
        SS_ref_db.Comp[8][i] 	= ruL_eq.C[i];
        SS_ref_db.Comp[9][i] 	= kspL_eq.C[i] - 2.0*qL_eq.C[i] - 0.5*silL_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -1.0*qL_eq.C[i] + silL_eq.C[i] + woL_eq.C[i];
        SS_ref_db.Comp[11][i] 	= abL_eq.C[i] - 1.0*qL_eq.C[i];
        SS_ref_db.Comp[12][i] 	= foL_eq.C[i] + qL_eq.C[i];
        SS_ref_db.Comp[13][i] 	= kspL_eq.C[i] - 1.0*qL_eq.C[i];
        SS_ref_db.Comp[14][i] 	= watL_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = 0.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    SS_ref_db.bounds_ref[10][0] = 0.0+eps;  SS_ref_db.bounds_ref[10][1] = 1.0-eps;
    SS_ref_db.bounds_ref[11][0] = 0.0+eps;  SS_ref_db.bounds_ref[11][1] = 1.0-eps;
    SS_ref_db.bounds_ref[12][0] = 0.0+eps;  SS_ref_db.bounds_ref[12][1] = 1.0-eps;
    SS_ref_db.bounds_ref[13][0] = 0.0+eps;  SS_ref_db.bounds_ref[13][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.H2O_id] == 0.){
		SS_ref_db.z_em[14]         = 0.0;
        SS_ref_db.d_em[14]         = 1.0;
		SS_ref_db.bounds_ref[9][0] = 0.0; 
		SS_ref_db.bounds_ref[9][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0; 
		SS_ref_db.bounds_ref[8][1] = 0.0;	
		SS_ref_db.z_em[13]          = 0.0;
        SS_ref_db.d_em[13]          = 1.0;
		SS_ref_db.bounds_ref[13][0] = 0.0; 
		SS_ref_db.bounds_ref[13][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]           = 0.0;
        SS_ref_db.d_em[2]           = 1.0;
		SS_ref_db.bounds_ref[0][0]  = 0.0;
		SS_ref_db.bounds_ref[0][1]  = 0.0;
		SS_ref_db.z_em[10]          = 0.0;
        SS_ref_db.d_em[10]          = 1.0;
		SS_ref_db.bounds_ref[10][0] = 0.0;
		SS_ref_db.bounds_ref[10][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]           = 0.0;
        SS_ref_db.d_em[5]           = 1.0;
		SS_ref_db.bounds_ref[4][0]  = 0.0;
		SS_ref_db.bounds_ref[4][1]  = 0.0;
		SS_ref_db.z_em[11]          = 0.0;
        SS_ref_db.d_em[11]          = 1.0;
		SS_ref_db.bounds_ref[11][0] = 0.0;
		SS_ref_db.bounds_ref[11][1] = 0.0;
	}

    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for igad_liq
*/
SS_ref G_SS_igad_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"liq_W24d");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"q3L","sl1L","wo1L","fo2L","fa2L","nmL","hmL","ekL","tiL","kmL","anL","ab1L","enL","kfL"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"wo","sl","fo","fa","ns","hm","ek","ti","ks","yan","yab","yen","ykf"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"pq","psl","pwo","pns","phm","pek","pti","pks","pab","pan","pen","pkf","pol","mgM","feM","CaM","AlM","sumM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 16.1 - 0.1*SS_ref_db.P;
    SS_ref_db.W[1] = 6.800;
    SS_ref_db.W[2] = 43.1 - 0.5*SS_ref_db.P;
    SS_ref_db.W[3] = -0.58*SS_ref_db.P - 7.6;
    SS_ref_db.W[4] = 1.100;
    SS_ref_db.W[5] = 16.30;
    SS_ref_db.W[6] = -5.500;
    SS_ref_db.W[7] = 0.4*SS_ref_db.P + 12.1;
    SS_ref_db.W[8] = 0.96*SS_ref_db.P + 7.0;
    SS_ref_db.W[9] = 0.02*SS_ref_db.P - 6.7;
    SS_ref_db.W[10] = -0.1000;
    SS_ref_db.W[11] = 22.7 - 0.41*SS_ref_db.P;
    SS_ref_db.W[12] = -0.48*SS_ref_db.P - 10.2;
    SS_ref_db.W[13] = 0.85*SS_ref_db.P - 24.6;
    SS_ref_db.W[14] = 5.4 - 0.16*SS_ref_db.P;
    SS_ref_db.W[15] = 0.6000;
    SS_ref_db.W[16] = -0.01*SS_ref_db.P - 12.4;
    SS_ref_db.W[17] = -7.000;
    SS_ref_db.W[18] = -2.000;
    SS_ref_db.W[19] = 5.400;
    SS_ref_db.W[20] = 0.07*SS_ref_db.P - 33.0;
    SS_ref_db.W[21] = 1.000;
    SS_ref_db.W[22] = -0.05*SS_ref_db.P - 10.1;
    SS_ref_db.W[23] = 8.300;
    SS_ref_db.W[24] = 4.800;
    SS_ref_db.W[25] = 40.80;
    SS_ref_db.W[26] = 12.40;
    SS_ref_db.W[27] = 2.7 - 0.14*SS_ref_db.P;
    SS_ref_db.W[28] = 1.200;
    SS_ref_db.W[29] = -11.00;
    SS_ref_db.W[30] = 9.700;
    SS_ref_db.W[31] = 1.4 - 0.07*SS_ref_db.P;
    SS_ref_db.W[32] = 6.500;
    SS_ref_db.W[33] = -2.500;
    SS_ref_db.W[34] = 0.09*SS_ref_db.P + 18.3;
    SS_ref_db.W[35] = 13.60;
    SS_ref_db.W[36] = 18.0 - 0.16*SS_ref_db.P;
    SS_ref_db.W[37] = 16.9 - 0.12*SS_ref_db.P;
    SS_ref_db.W[38] = -2.500;
    SS_ref_db.W[39] = -3.000;
    SS_ref_db.W[40] = -0.16*SS_ref_db.P - 6.0;
    SS_ref_db.W[41] = 0.69*SS_ref_db.P + 26.0;
    SS_ref_db.W[42] = -4.900;
    SS_ref_db.W[43] = 12.90;
    SS_ref_db.W[44] = 0.2*SS_ref_db.P + 0.9;
    SS_ref_db.W[45] = -1.200;
    SS_ref_db.W[46] = 1.500;
    SS_ref_db.W[47] = -27.70;
    SS_ref_db.W[48] = 4.200;
    SS_ref_db.W[49] = -7.000;
    SS_ref_db.W[50] = 15.50;
    SS_ref_db.W[51] = -6.800;
    SS_ref_db.W[52] = 4.400;
    SS_ref_db.W[53] = 3.800;
    SS_ref_db.W[54] = -7.900;
    SS_ref_db.W[55] = 12.30;
    SS_ref_db.W[56] = -2.000;
    SS_ref_db.W[57] = 0.14*SS_ref_db.P + 9.9;
    SS_ref_db.W[58] = -0.02*SS_ref_db.P - 8.5;
    SS_ref_db.W[59] = -9.200;
    SS_ref_db.W[60] = 0.13*SS_ref_db.P - 1.1;
    SS_ref_db.W[61] = 1.400;
    SS_ref_db.W[62] = -7.500;
    SS_ref_db.W[63] = 0.0;
    SS_ref_db.W[64] = -1.400;
    SS_ref_db.W[65] = 8.900;
    SS_ref_db.W[66] = 1.600;
    SS_ref_db.W[67] = -1.400;
    SS_ref_db.W[68] = 0.1000;
    SS_ref_db.W[69] = -2.300;
    SS_ref_db.W[70] = -2.500;
    SS_ref_db.W[71] = 0.0;
    SS_ref_db.W[72] = 0.5000;
    SS_ref_db.W[73] = -2.000;
    SS_ref_db.W[74] = -2.000;
    SS_ref_db.W[75] = -1.500;
    SS_ref_db.W[76] = 4.800;
    SS_ref_db.W[77] = -8.700;
    SS_ref_db.W[78] = -1.800;
    SS_ref_db.W[79] = 6.400;
    SS_ref_db.W[80] = -10.00;
    SS_ref_db.W[81] = 17.70;
    SS_ref_db.W[82] = 19.80;
    SS_ref_db.W[83] = -1.200;
    SS_ref_db.W[84] = 0.46*SS_ref_db.P + 29.8;
    SS_ref_db.W[85] = -4.100;
    SS_ref_db.W[86] = 0.5000;
    SS_ref_db.W[87] = 12.90;
    SS_ref_db.W[88] = 0.4000;
    SS_ref_db.W[89] = 23.50;
    SS_ref_db.W[90] = 0.3000;
    
    SS_ref_db.v[0] = 100.0;
    SS_ref_db.v[1] = 145.0;
    SS_ref_db.v[2] = 145.0;
    SS_ref_db.v[3] = 200.0;
    SS_ref_db.v[4] = 200.0;
    SS_ref_db.v[5] = 85.00;
    SS_ref_db.v[6] = 50.00;
    SS_ref_db.v[7] = 50.00;
    SS_ref_db.v[8] = 50.00;
    SS_ref_db.v[9] = 85.00;
    SS_ref_db.v[10] = 100.0;
    SS_ref_db.v[11] = 100.0;
    SS_ref_db.v[12] = 100.0;
    SS_ref_db.v[13] = 100.0;
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data corL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"corL", 
    										"equilibrium"	);
    
    em_data woL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"woL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data neL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"neL", 
    										"equilibrium"	);
    
    em_data hemL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hemL", 
    										"equilibrium"	);
    
    em_data eskL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"eskL", 
    										"equilibrium"	);
    
    em_data ruL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ruL", 
    										"equilibrium"	);
    
    em_data ksL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ksL", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= -0.076*z_b.P + 3.0*qL_eq.gb + 0.97;
    SS_ref_db.gbase[1] 		= -0.246*z_b.P + corL_eq.gb + qL_eq.gb - 18.37;
    SS_ref_db.gbase[2] 		= -0.047*z_b.P + woL_eq.gb - 1.26;
    SS_ref_db.gbase[3] 		= -0.142*z_b.P + 2.0*foL_eq.gb + 13.24;
    SS_ref_db.gbase[4] 		= -0.027*z_b.P + 2.0*faL_eq.gb + 12.57;
    SS_ref_db.gbase[5] 		= -0.171*z_b.P - 0.007*z_b.T - 0.5*corL_eq.gb + neL_eq.gb - 0.5*qL_eq.gb + 49.09;
    SS_ref_db.gbase[6] 		= 0.002*z_b.P + 0.5*hemL_eq.gb + 5.9;
    SS_ref_db.gbase[7] 		= 0.19*z_b.P + 0.5*eskL_eq.gb + 23.51;
    SS_ref_db.gbase[8] 		= -0.228*z_b.P + ruL_eq.gb + 3.29;
    SS_ref_db.gbase[9] 		= 0.304*z_b.P - 0.025*z_b.T - 0.5*corL_eq.gb + ksL_eq.gb - 0.5*qL_eq.gb + 72.05;
    SS_ref_db.gbase[10] 		= 0.022*z_b.P + corL_eq.gb + qL_eq.gb + woL_eq.gb - 48.24;
    SS_ref_db.gbase[11] 		= -0.342*z_b.P - 0.032*z_b.T + neL_eq.gb + 2.0*qL_eq.gb + 18.29;
    SS_ref_db.gbase[12] 		= -0.338*z_b.P + foL_eq.gb + qL_eq.gb - 13.17;
    SS_ref_db.gbase[13] 		= -0.11*z_b.P - 0.02*z_b.T + ksL_eq.gb + 2.0*qL_eq.gb + 0.95;
    
    SS_ref_db.ElShearMod[0] 	= 3.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= corL_eq.ElShearMod + qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -0.5*corL_eq.ElShearMod + neL_eq.ElShearMod - 0.5*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*hemL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*eskL_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= ruL_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= -0.5*corL_eq.ElShearMod + ksL_eq.ElShearMod - 0.5*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= corL_eq.ElShearMod + qL_eq.ElShearMod + woL_eq.ElShearMod;
    SS_ref_db.ElShearMod[11] 	= neL_eq.ElShearMod + 2.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[12] 	= foL_eq.ElShearMod + qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[13] 	= ksL_eq.ElShearMod + 2.0*qL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 3.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= corL_eq.C[i] + qL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= woL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -0.5*corL_eq.C[i] + neL_eq.C[i] - 0.5*qL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*hemL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*eskL_eq.C[i];
        SS_ref_db.Comp[8][i] 	= ruL_eq.C[i];
        SS_ref_db.Comp[9][i] 	= -0.5*corL_eq.C[i] + ksL_eq.C[i] - 0.5*qL_eq.C[i];
        SS_ref_db.Comp[10][i] 	= corL_eq.C[i] + qL_eq.C[i] + woL_eq.C[i];
        SS_ref_db.Comp[11][i] 	= neL_eq.C[i] + 2.0*qL_eq.C[i];
        SS_ref_db.Comp[12][i] 	= foL_eq.C[i] + qL_eq.C[i];
        SS_ref_db.Comp[13][i] 	= ksL_eq.C[i] + 2.0*qL_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = 0.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;
    SS_ref_db.bounds_ref[10][0] = 0.0+eps;  SS_ref_db.bounds_ref[10][1] = 1.0-eps;
    SS_ref_db.bounds_ref[11][0] = 0.0+eps;  SS_ref_db.bounds_ref[11][1] = 1.0-eps;
    SS_ref_db.bounds_ref[12][0] = 0.0+eps;  SS_ref_db.bounds_ref[12][1] = 1.0-eps;
    
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
	/* CaO: wo1L (p[2]=x0*(...)-x9) and anL (p[10]=x9, bare) - dual-pin x0("wo") AND x9("yan") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.z_em[10]         = 0.0;
        SS_ref_db.d_em[10]         = 1.0;
		SS_ref_db.bounds_ref[9][0] = 0.0;
		SS_ref_db.bounds_ref[9][1] = 0.0;
	}
	/* Na2O: nmL (p[5]=x4*(...)-x10) and ab1L (p[11]=x10, bare) - dual-pin x4("ns") AND x10("yab") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
		SS_ref_db.z_em[11]         = 0.0;
        SS_ref_db.d_em[11]         = 1.0;
		SS_ref_db.bounds_ref[10][0] = 0.0;
		SS_ref_db.bounds_ref[10][1] = 0.0;
	}
	/* K2O: kmL (p[9]=x8*(...)-x12) and kfL (p[13]=x12, bare) - dual-pin x8("ks") AND x12("ykf") */
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0;
		SS_ref_db.bounds_ref[8][1] = 0.0;
		SS_ref_db.z_em[13]         = 0.0;
        SS_ref_db.d_em[13]         = 1.0;
		SS_ref_db.bounds_ref[12][0] = 0.0;
		SS_ref_db.bounds_ref[12][1] = 0.0;
	}
	/* TiO2: tiL (p[8]=x7*(...), single term) - clean single pin x7("ti") */
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0;
		SS_ref_db.bounds_ref[7][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_fsp
*/
SS_ref G_SS_igad_fsp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fsp_H22");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ab","an","san"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xKA","xAlTB","xSiTB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = -0.04*SS_ref_db.P - 0.00935*SS_ref_db.T + 14.6;
    SS_ref_db.W[1] = 0.338*SS_ref_db.P - 0.00957*SS_ref_db.T + 24.1;
    SS_ref_db.W[2] = 48.5 - 0.13*SS_ref_db.P;
    
    SS_ref_db.v[0] = 0.6740;
    SS_ref_db.v[1] = 0.5500;
    SS_ref_db.v[2] = 1.000;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    SS_ref_db.gbase[2] 		= san_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 3.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	/* an=p[1]=x0 (CaO), san=p[2]=x1 (K2O), ab=p[0]=1-x0-x1 (Na2O, baseline - no bare pin).
	   A soft penalty alone cannot force the ab baseline exactly to 0 - it only works
	   combined with a bound that clamps the OTHER variable to the opposite extreme (1),
	   making x0+x1=1 exact. CaO=Na2O=0 forces x0=0 (an) AND x1=1 (san pure); K2O=Na2O=0
	   forces x1=0 (san) AND x0=1 (an pure). All-three-zero has no valid corner at all
	   (p[0]+p[1]+p[2]=1 always) - handled as a whole-phase disable in the dispatch table.
	   Only CaO!=0 && K2O!=0 && Na2O==0 has no exact pin available - kept on the soft
	   penalty (documented residual-leak limitation). Same fix as ig/mb/mp's fsp. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;
		SS_ref_db.bounds_ref[1][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	else {
		if (z_b.bulk_rock[z_b.CaO_id] == 0.){
			SS_ref_db.z_em[1]          = 0.0;
			SS_ref_db.d_em[1]          = 1.0;
			SS_ref_db.bounds_ref[0][0] = 0.0;
			SS_ref_db.bounds_ref[0][1] = 0.0;
		}
		if (z_b.bulk_rock[z_b.K2O_id] == 0.){
			SS_ref_db.z_em[2]          = 0.0;
			SS_ref_db.d_em[2]          = 1.0;
			SS_ref_db.bounds_ref[1][0] = 0.0;
			SS_ref_db.bounds_ref[1][1] = 0.0;
		}
		if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
			double na_penalty_coeff = 1.0e6;
			for (i = 0; i < n_em; i++){
				SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
			}
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_spl
*/
SS_ref G_SS_igad_spl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"spl_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"nsp","isp","nhc","ihc","nmt","imt","pcr","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","t","Q1","Q2","Q3"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgT","xFeT","xAlT","xFe3T","xMgM","xFeM","xAlM","xFe3M","xCrM","xTiM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = -6.700;
    SS_ref_db.W[1] = 3.600;
    SS_ref_db.W[2] = -9.800;
    SS_ref_db.W[3] = 43.20;
    SS_ref_db.W[4] = 49.50;
    SS_ref_db.W[5] = -0.08*SS_ref_db.P - 38.4;
    SS_ref_db.W[6] = 40.00;
    SS_ref_db.W[7] = 2.700;
    SS_ref_db.W[8] = -3.500;
    SS_ref_db.W[9] = 36.80;
    SS_ref_db.W[10] = 20.70;
    SS_ref_db.W[11] = -0.08*SS_ref_db.P - 21.6;
    SS_ref_db.W[12] = 38.20;
    SS_ref_db.W[13] = -6.000;
    SS_ref_db.W[14] = 17.50;
    SS_ref_db.W[15] = 51.60;
    SS_ref_db.W[16] = -53.80;
    SS_ref_db.W[17] = 25.70;
    SS_ref_db.W[18] = -4.100;
    SS_ref_db.W[19] = 10.00;
    SS_ref_db.W[20] = -38.80;
    SS_ref_db.W[21] = 21.00;
    SS_ref_db.W[22] = 18.10;
    SS_ref_db.W[23] = 12.10;
    SS_ref_db.W[24] = 5.200;
    SS_ref_db.W[25] = -8.700;
    SS_ref_db.W[26] = 21.50;
    SS_ref_db.W[27] = 15.00;
    
    SS_ref_db.v[0] = 1.000;
    SS_ref_db.v[1] = 1.000;
    SS_ref_db.v[2] = 1.000;
    SS_ref_db.v[3] = 1.000;
    SS_ref_db.v[4] = 1.000;
    SS_ref_db.v[5] = 1.000;
    SS_ref_db.v[6] = 1.000;
    SS_ref_db.v[7] = 0.9000;
    
    
    em_data sp_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"ordered"	);
    
    em_data herc_or 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"ordered"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    em_data picr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"picr", 
    										"equilibrium"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= sp_or.gb;
    SS_ref_db.gbase[1] 		= -0.00576303*SS_ref_db.T + sp_or.gb + 23.5;
    SS_ref_db.gbase[2] 		= herc_or.gb;
    SS_ref_db.gbase[3] 		= -0.00576303*SS_ref_db.T + herc_or.gb + 23.6;
    SS_ref_db.gbase[4] 		= 0.00576303*SS_ref_db.T + mt_eq.gb;
    SS_ref_db.gbase[5] 		= mt_eq.gb + 0.3;
    SS_ref_db.gbase[6] 		= picr_eq.gb;
    SS_ref_db.gbase[7] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= picr_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= sp_or.C[i];
        SS_ref_db.Comp[1][i] 	= sp_or.C[i];
        SS_ref_db.Comp[2][i] 	= herc_or.C[i];
        SS_ref_db.Comp[3][i] 	= herc_or.C[i];
        SS_ref_db.Comp[4][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[5][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[6][i] 	= picr_eq.C[i];
        SS_ref_db.Comp[7][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = -1.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 
		SS_ref_db.z_em[6]          = 0.0;
		SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[4] = -1.0;
    SS_ref_db.idOrderVar[5] = -1.0;
    SS_ref_db.idOrderVar[6] = -1.0;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_g
*/
SS_ref G_SS_igad_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"py","alm","gr","andr","knr","tig"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","c","f","cr","t"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xCaM1","xAlM2","xCrM2","xFe3M2","xMgM2","xTiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 0.1*SS_ref_db.P + 4.0;
    SS_ref_db.W[1] = 0.04*SS_ref_db.P - 0.01*SS_ref_db.T + 45.4;
    SS_ref_db.W[2] = -0.036*SS_ref_db.P - 0.01*SS_ref_db.T + 107.0;
    SS_ref_db.W[3] = 2.000;
    SS_ref_db.W[4] = 1.000;
    SS_ref_db.W[5] = 0.1*SS_ref_db.P - 0.01*SS_ref_db.T + 17.0;
    SS_ref_db.W[6] = 0.039*SS_ref_db.P - 0.01*SS_ref_db.T + 65.0;
    SS_ref_db.W[7] = 0.01*SS_ref_db.P + 8.2;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 2.000;
    SS_ref_db.W[10] = 0.18*SS_ref_db.P - 0.01*SS_ref_db.T + 5.0;
    SS_ref_db.W[11] = -3.000;
    SS_ref_db.W[12] = 0.1*SS_ref_db.P - 0.01*SS_ref_db.T + 63.0;
    SS_ref_db.W[13] = -1.000;
    SS_ref_db.W[14] = 0.0;
    
    SS_ref_db.v[0] = 1.000;
    SS_ref_db.v[1] = 1.000;
    SS_ref_db.v[2] = 2.500;
    SS_ref_db.v[3] = 2.500;
    SS_ref_db.v[4] = 1.000;
    SS_ref_db.v[5] = 1.000;
    
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data knor_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"knor", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    SS_ref_db.gbase[2] 		= gr_eq.gb;
    SS_ref_db.gbase[3] 		= andr_eq.gb;
    SS_ref_db.gbase[4] 		= knor_eq.gb;
    SS_ref_db.gbase[5] 		= -0.0173*SS_ref_db.T - 0.5*cor_eq.gb + 0.5*per_eq.gb + py_eq.gb + 0.5*ru_eq.gb + 42.3;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= andr_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= knor_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -0.5*cor_eq.ElShearMod + 0.5*per_eq.ElShearMod + py_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
        SS_ref_db.Comp[2][i] 	= gr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= andr_eq.C[i];
        SS_ref_db.Comp[4][i] 	= knor_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -0.5*cor_eq.C[i] + 0.5*per_eq.C[i] + py_eq.C[i] + 0.5*ru_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* CaO: gr (p[2]=x1-x2) and andr (p[3]=x2, bare, andradite is itself a Ca-Fe3+
	   garnet so needs Ca regardless of O) - dual-pin x1("c") AND x2("f", O's own trigger) */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* TiO2: tig (p[5]=4*x4, bare) - clean single pin x4("t") */
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
		SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_ol
*/
SS_ref G_SS_igad_ol_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ol_H18");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mnt","fa","fo","cfm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","c","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xMgM2","xFeM2","xCaM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 24.00;
    SS_ref_db.W[1] = 38.00;
    SS_ref_db.W[2] = 24.00;
    SS_ref_db.W[3] = 9.000;
    SS_ref_db.W[4] = 4.500;
    SS_ref_db.W[5] = 4.500;
    
    
    em_data mont_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mont", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mont_eq.gb;
    SS_ref_db.gbase[1] 		= fa_eq.gb;
    SS_ref_db.gbase[2] 		= fo_eq.gb;
    SS_ref_db.gbase[3] 		= 0.5*fa_eq.gb + 0.5*fo_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mont_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fa_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fo_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.5*fa_eq.ElShearMod + 0.5*fo_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mont_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fa_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fo_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.5*fa_eq.C[i] + 0.5*fo_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -0.5+eps;  SS_ref_db.bounds_ref[2][1] = 0.5-eps;

	/* CaO: mnt (p[0]=x1, bare) - clean single pin x1("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_opx
*/
SS_ref G_SS_igad_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","odi","mgts","cren","obuf","mess","ojd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","Q","f","t","cr","j"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xCrM1","xTiM1","xMgM2","xFeM2","xCaM2","xNaM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 7.00;
    SS_ref_db.W[1] = 3.50;
    SS_ref_db.W[2] = 0.15*SS_ref_db.P + 29.0;
    SS_ref_db.W[3] = 12.5 - 0.04*SS_ref_db.P;
    SS_ref_db.W[4] = 8.00;
    SS_ref_db.W[5] = 6.00;
    SS_ref_db.W[6] = 8.00;
    SS_ref_db.W[7] = 35.0;
    SS_ref_db.W[8] = 4.50;
    SS_ref_db.W[9] = 0.08*SS_ref_db.P + 23.0;
    SS_ref_db.W[10] = 11.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[11] = 10.0;
    SS_ref_db.W[12] = 7.00;
    SS_ref_db.W[13] = 10.0;
    SS_ref_db.W[14] = 35.0;
    SS_ref_db.W[15] = 0.08*SS_ref_db.P + 19.0;
    SS_ref_db.W[16] = 15.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[17] = 12.0;
    SS_ref_db.W[18] = 8.00;
    SS_ref_db.W[19] = 12.0;
    SS_ref_db.W[20] = 35.0;
    SS_ref_db.W[21] = 75.5 - 0.84*SS_ref_db.P;
    SS_ref_db.W[22] = 20.0;
    SS_ref_db.W[23] = 40.0;
    SS_ref_db.W[24] = 20.0;
    SS_ref_db.W[25] = 35.0;
    SS_ref_db.W[26] = 2.00;
    SS_ref_db.W[27] = 10.0;
    SS_ref_db.W[28] = 2.00;
    SS_ref_db.W[29] = 7.00;
    SS_ref_db.W[30] = 6.00;
    SS_ref_db.W[31] = 2.00;
    SS_ref_db.W[32] = -11.0;
    SS_ref_db.W[33] = 6.00;
    SS_ref_db.W[34] = 20.0;
    SS_ref_db.W[35] = -11.0;
    
    SS_ref_db.v[0] = 1.00;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 1.00;
    SS_ref_db.v[3] = 1.20;
    SS_ref_db.v[4] = 1.00;
    SS_ref_db.v[5] = 1.00;
    SS_ref_db.v[6] = 1.00;
    SS_ref_db.v[7] = 1.00;
    SS_ref_db.v[8] = 1.20;
    
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data mgts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    em_data cats_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data kos_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kos", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 6.6;
    SS_ref_db.gbase[3] 		= 0.005*SS_ref_db.P + di_eq.gb + 2.8;
    SS_ref_db.gbase[4] 		= mgts_eq.gb;
    SS_ref_db.gbase[5] 		= 0.14*SS_ref_db.P -di_eq.gb + cats_eq.gb + en_eq.gb -jd_eq.gb + kos_eq.gb - 6.0;
    SS_ref_db.gbase[6] 		= 0.37*SS_ref_db.P - 0.0051*SS_ref_db.T - 0.5*cor_eq.gb + mgts_eq.gb + 0.5*per_eq.gb + 0.5*ru_eq.gb - 3.91;
    SS_ref_db.gbase[7] 		= acm_eq.gb -jd_eq.gb + mgts_eq.gb + 3.0;
    SS_ref_db.gbase[8] 		= jd_eq.gb + 18.2;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -di_eq.ElShearMod + cats_eq.ElShearMod + en_eq.ElShearMod -jd_eq.ElShearMod + kos_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= -0.5*cor_eq.ElShearMod + mgts_eq.ElShearMod + 0.5*per_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= acm_eq.ElShearMod -jd_eq.ElShearMod + mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= di_eq.C[i];
        SS_ref_db.Comp[4][i] 	= mgts_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -di_eq.C[i] + cats_eq.C[i] + en_eq.C[i] -jd_eq.C[i] + kos_eq.C[i];
        SS_ref_db.Comp[6][i] 	= -0.5*cor_eq.C[i] + mgts_eq.C[i] + 0.5*per_eq.C[i] + 0.5*ru_eq.C[i];
        SS_ref_db.Comp[7][i] 	= acm_eq.C[i] -jd_eq.C[i] + mgts_eq.C[i];
        SS_ref_db.Comp[8][i] 	= jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
	/* CaO: odi (p[3]=x2, bare) - clean single pin x2("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* Na2O: ojd (p[8]=x7, bare) - clean single pin x7("j") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[8]          = 0.0;
		SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0;
		SS_ref_db.bounds_ref[7][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_cpx
*/
SS_ref G_SS_igad_cpx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cpx_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"di","cfs","cats","crdi","cess","cbuf","jd","cen","cfm","kjd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","o","n","Q","f","cr","t","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xCrM1","xTiM1","xMgM2","xFeM2","xCaM2","xNaM2","xKM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 25.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[1] = 13.0 - 0.06*SS_ref_db.P;
    SS_ref_db.W[2] = 8.000;
    SS_ref_db.W[3] = 8.000;
    SS_ref_db.W[4] = 8.000;
    SS_ref_db.W[5] = 26.00;
    SS_ref_db.W[6] = 29.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[7] = 20.6 - 0.03*SS_ref_db.P;
    SS_ref_db.W[8] = 26.00;

    SS_ref_db.W[9] = 25.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[10] = 38.30;
    SS_ref_db.W[11] = 43.30;
    SS_ref_db.W[12] = 24.00;
    SS_ref_db.W[13] = 24.00;
    SS_ref_db.W[14] = 2.300;
    SS_ref_db.W[15] = 3.500;
    SS_ref_db.W[16] = 24.00;

    SS_ref_db.W[17] = 2.000;
    SS_ref_db.W[18] = 2.000;
    SS_ref_db.W[19] = 6.000;
    SS_ref_db.W[20] = 6.000;
    SS_ref_db.W[21] = 45.2 - 0.35*SS_ref_db.P;
    SS_ref_db.W[22] = 27.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[23] = 6.000;
    
    SS_ref_db.W[24] = 2.000;
    SS_ref_db.W[25] = 6.000;
    SS_ref_db.W[26] = 3.000;
    SS_ref_db.W[27] = 52.30;
    SS_ref_db.W[28] = 40.30;
    SS_ref_db.W[29] = 3.000;

    SS_ref_db.W[30] = 6.000;
    SS_ref_db.W[31] = 3.000;
    SS_ref_db.W[32] = 57.30;
    SS_ref_db.W[33] = 45.30;
    SS_ref_db.W[34] = 3.000;

    SS_ref_db.W[35] = 16.00;
    SS_ref_db.W[36] = 24.00;
    SS_ref_db.W[37] = 22.00;
    SS_ref_db.W[38] = 16.00;

    SS_ref_db.W[39] = 40.00;
    SS_ref_db.W[40] = 26.00;
    SS_ref_db.W[41] = 28.00;

    SS_ref_db.W[42] = 4.000;
    SS_ref_db.W[43] = 40.00;

    SS_ref_db.W[44] = 40.00;
    
    SS_ref_db.v[0] = 1.200;
    SS_ref_db.v[1] = 1.000;
    SS_ref_db.v[2] = 1.900;
    SS_ref_db.v[3] = 1.900;
    SS_ref_db.v[4] = 1.900;
    SS_ref_db.v[5] = 1.900;
    SS_ref_db.v[6] = 1.200;
    SS_ref_db.v[7] = 1.000;
    SS_ref_db.v[8] = 1.000;
    SS_ref_db.v[9] = 1.200;
    
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data cats_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data kos_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kos", 
    										"equilibrium"	);

    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data abh_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abh", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= di_eq.gb;
    SS_ref_db.gbase[1] 		= 0.045*SS_ref_db.P - 0.002*SS_ref_db.T + fs_eq.gb + 2.1;
    SS_ref_db.gbase[2] 		= cats_eq.gb;
    SS_ref_db.gbase[3] 		= cats_eq.gb - jd_eq.gb + kos_eq.gb + 4.85;
    SS_ref_db.gbase[4] 		= acm_eq.gb + cats_eq.gb - jd_eq.gb - 3.46;
    SS_ref_db.gbase[5] 		= 0.248*SS_ref_db.P - 0.0012*SS_ref_db.T - 0.5*cor_eq.gb + cats_eq.gb + 0.5*per_eq.gb + 0.5*ru_eq.gb - 20.89;
    SS_ref_db.gbase[6] 		= jd_eq.gb;
    SS_ref_db.gbase[7] 		= 0.048*SS_ref_db.P - 0.002*SS_ref_db.T + en_eq.gb + 3.5;
    SS_ref_db.gbase[8] 		= 0.0465*SS_ref_db.P - 0.002*SS_ref_db.T + 0.5*en_eq.gb + 0.5*fs_eq.gb - 1.6;
    SS_ref_db.gbase[9] 		= 0.6*SS_ref_db.P - abh_eq.gb + san_eq.gb + jd_eq.gb + 10.82;
    
    SS_ref_db.ElShearMod[0] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= cats_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= cats_eq.ElShearMod - jd_eq.ElShearMod + kos_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= acm_eq.ElShearMod + cats_eq.ElShearMod - jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= -0.5*cor_eq.ElShearMod + cats_eq.ElShearMod + 0.5*per_eq.ElShearMod + 0.5*ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= -abh_eq.ElShearMod + san_eq.ElShearMod + jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= di_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= cats_eq.C[i];
        SS_ref_db.Comp[3][i] 	= cats_eq.C[i] - jd_eq.C[i] + kos_eq.C[i];
        SS_ref_db.Comp[4][i] 	= acm_eq.C[i] + cats_eq.C[i] - jd_eq.C[i];
        SS_ref_db.Comp[5][i] 	= -0.5*cor_eq.C[i] + cats_eq.C[i] + 0.5*per_eq.C[i] + 0.5*ru_eq.C[i];
        SS_ref_db.Comp[6][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[7][i] 	= en_eq.C[i];
        SS_ref_db.Comp[8][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[9][i] 	= -abh_eq.C[i] + san_eq.C[i] + jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = 0.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0; 
		SS_ref_db.bounds_ref[6][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0; 
		SS_ref_db.bounds_ref[5][1] = 0.0;	
	}
  	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[7][0] = 0.0; 
		SS_ref_db.bounds_ref[7][1] = 0.0;	
	} 
    if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[8][0] = 0.0;
		SS_ref_db.bounds_ref[8][1] = 0.0;
	}
	/* Na2O: jd (p[6]=x3, bare) - clean single pin x3("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
		SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* CaO: di is the unpinnable baseline (p[0]=-x1-x2-x3-x8+1); crdi/cess/cbuf are
	   independent bare xeos pins (x6/x5/x7) but their REAL Comp[][] still carries Ca
	   (built from cats+... reactions) even though their p[] formula doesn't reference
	   x1 - so pinning x1 alone can't zero their Ca content. Same entangled-baseline
	   shape as ig/mb's cpx CaO - penalty (uniform loop) is the correct fix here. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[4] = -1.0;


    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_ilm
*/
SS_ref G_SS_igad_ilm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilm_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","hm","ogk","dgk"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"i","m","Q","Qt"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeA","xTiA","xFe3A","xMgA","xFeB","xTiB","xFe3B","xMgB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 0.13*SS_ref_db.P + 7.05;
    SS_ref_db.W[1] = 14.30;
    SS_ref_db.W[2] = -7.600;
    SS_ref_db.W[3] = 0.6000;
    SS_ref_db.W[4] = 7.25 - 0.13*SS_ref_db.P;
    SS_ref_db.W[5] = -5.500;
    SS_ref_db.W[6] = -2.200;
    SS_ref_db.W[7] = 12.50;
    SS_ref_db.W[8] = 2.700;
    SS_ref_db.W[9] = 8.300;
    
    
    em_data ilm_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"ordered"	);
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"equilibrium"	);
    
    em_data geik_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"ordered"	);
    
    em_data geik_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"disordered"	);
    
    SS_ref_db.gbase[0] 		= ilm_or.gb;
    SS_ref_db.gbase[1] 		= ilm_di.gb;
    SS_ref_db.gbase[2] 		= hem_eq.gb;
    SS_ref_db.gbase[3] 		= geik_or.gb;
    SS_ref_db.gbase[4] 		= geik_di.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_or.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= geik_or.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= geik_di.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_or.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_eq.C[i];
        SS_ref_db.Comp[3][i] 	= geik_or.C[i];
        SS_ref_db.Comp[4][i] 	= geik_di.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -1.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	/* TiO2: oilm+dilm+ogk+dgk together sum to x0 (p[0]+p[1]+p[3]+p[4]=x0*(1-x1)+x0*x1=x0);
	   hm=p[2]=1-x0 is the only Ti-free endmember. Zeroing x0 alone leaves p[0]=x2,
	   p[1]=-x2, p[3]=x3-x2, p[4]=x2-x3 (they still sum to 0 but aren't each individually
	   0) - x2("Q") and x3("Qt") must ALSO be pinned to 0, giving pure hm. Note this
	   directly conflicts with the O==0 pin above (which forces x0=1, opposite direction)
	   - if TiO2==0 AND O==0 simultaneously neither hm (needs O) nor the ilm/geikielite
	   family (needs Ti) survives, so that combined case is disabled as a whole phase
	   in the dispatch table instead (same class as mb/mp's mt dueling-pin fix). */
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.z_em[4]          = 0.0;
		SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}

    // /* this lists the index of the order variables */
    // SS_ref_db.orderVar      = 1;
    // SS_ref_db.idOrderVar[2] = -1.0;
    // SS_ref_db.idOrderVar[3] = -1.0;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_nph
*/
SS_ref G_SS_igad_nph_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"nph_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"neN","neS","neK","neO","neC","neF"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"s","k","Q","f","c"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA1","xKA1","xCaA1","xNaA2","xKA2","xvA2","xAlT2","xSiT2","xFe3T2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 21.9 - 0.92*SS_ref_db.P;
    SS_ref_db.W[1] = 112.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[2] = 11.4 - 0.03*SS_ref_db.P;
    SS_ref_db.W[3] = 22.00;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 79.70;
    SS_ref_db.W[6] = 25.20;
    SS_ref_db.W[7] = 5.000;
    SS_ref_db.W[8] = 23.00;
    SS_ref_db.W[9] = 0.17*SS_ref_db.P + 59.4;
    SS_ref_db.W[10] = 100.0;
    SS_ref_db.W[11] = 80.00;
    SS_ref_db.W[12] = 50.00;
    SS_ref_db.W[13] = 13.00;
    SS_ref_db.W[14] = 27.00;
    
    SS_ref_db.v[0] = 1.18700000000000;
    SS_ref_db.v[1] = 1.000;
    SS_ref_db.v[2] = 1.000;
    SS_ref_db.v[3] = 0.9950;
    SS_ref_db.v[4] = 1.000;
    SS_ref_db.v[5] = 1.000;
    
    
    em_data ne_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ne", 
    										"equilibrium"	);
    
    em_data trd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"trd", 
    										"equilibrium"	);
    
    em_data kls_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kls", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 0.004*SS_ref_db.T + 4.0*ne_eq.gb + 0.45;
    SS_ref_db.gbase[1] 		= -0.145*SS_ref_db.P + 0.002*SS_ref_db.T + 3.0*ne_eq.gb + 2.0*trd_eq.gb - 20.6;
    SS_ref_db.gbase[2] 		= 0.008*SS_ref_db.P - 0.0005*SS_ref_db.T + 4.0*kls_eq.gb + 1.2;
    SS_ref_db.gbase[3] 		= -0.07*SS_ref_db.P + 3.0*ne_eq.gb + kls_eq.gb - 1.1;
    SS_ref_db.gbase[4] 		= an_eq.gb + 2.0*ne_eq.gb;
    SS_ref_db.gbase[5] 		= 4.0*acm_eq.gb + 4.0*ne_eq.gb - 4.0*jd_eq.gb + 167.0;
    
    SS_ref_db.ElShearMod[0] 	= 4.0*ne_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= 3.0*ne_eq.ElShearMod + 2.0*trd_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 4.0*kls_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 3.0*ne_eq.ElShearMod + kls_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= an_eq.ElShearMod + 2.0*ne_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 4.0*acm_eq.ElShearMod + 4.0*ne_eq.ElShearMod - 4.0*jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.0*ne_eq.C[i];
        SS_ref_db.Comp[1][i] 	= 3.0*ne_eq.C[i] + 2.0*trd_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 4.0*kls_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 3.0*ne_eq.C[i] + kls_eq.C[i];
        SS_ref_db.Comp[4][i] 	= an_eq.C[i] + 2.0*ne_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 4.0*acm_eq.C[i] + 4.0*ne_eq.C[i] - 4.0*jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -1.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* CaO: neC (p[4]=3*x4, bare) - clean single pin x4("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
		SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* Na2O/K2O: neN/neS/neK/neO all entangled multi-variable combinations of x0,x1,x2,x4
	   (nepheline-kalsilite is inherently an alkali feldspathoid, no single bare pin
	   isolates either alkali alone) - penalty for the single-oxide-zero case. If BOTH
	   are zero simultaneously no endmember survives at all (every one requires Na or K
	   in some combination) - disabled as a whole phase in the dispatch table instead. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && !(z_b.bulk_rock[z_b.K2O_id] == 0.)){
		double na_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
		}
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0. && !(z_b.bulk_rock[z_b.Na2O_id] == 0.)){
		double k_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += k_penalty_coeff * SS_ref_db.Comp[i][z_b.K2O_id];
		}
	}
    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[2] = -1.0;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_lct
*/
SS_ref G_SS_igad_lct_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"lct_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"nlc","klc"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"n"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xKA"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 14.50;
    
    SS_ref_db.v[0] = 0.9500;
    SS_ref_db.v[1] = 1.000;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data lc_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"lc", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb + lc_eq.gb - san_eq.gb + 16.6;
    SS_ref_db.gbase[1] 		= lc_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod + lc_eq.ElShearMod - san_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= lc_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i] + lc_eq.C[i] - san_eq.C[i];
        SS_ref_db.Comp[1][i] 	= lc_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

	/* nlc=p[0]=x0 (Na, net K cancels in the ab+lc-san reaction), klc=p[1]=1-x0 (pure K)
	   - a true 2-endmember binary, same class as mb's abc/ig's fper: pin toward whichever
	   bound zeros the unwanted endmember. Both zero simultaneously has no valid corner
	   (2-endmember-only phase) - disabled as a whole phase in the dispatch table. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && !(z_b.bulk_rock[z_b.K2O_id] == 0.)){
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0. && !(z_b.bulk_rock[z_b.Na2O_id] == 0.)){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_kals
*/
SS_ref G_SS_igad_kals_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"kals_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"nks","kls"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xKA","xNaA"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 14.4 - 0.06*SS_ref_db.P;
    
    SS_ref_db.v[0] = 1.23500000000000;
    SS_ref_db.v[1] = 1.000;
    
    
    em_data ne_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ne", 
    										"equilibrium"	);
    
    em_data kls_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kls", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= -0.115*SS_ref_db.P + 0.0025*SS_ref_db.T + ne_eq.gb + 3.17;
    SS_ref_db.gbase[1] 		= kls_eq.gb;

    SS_ref_db.ElShearMod[0] 	= ne_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= kls_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ne_eq.C[i];
        SS_ref_db.Comp[1][i] 	= kls_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

	/* nks=p[0]=1-x0 (Na-kalsilite, built from ne), kls=p[1]=x0 (pure K-kalsilite) - true
	   2-endmember binary, mirrors lct exactly (opposite bound direction: kls is x0 itself
	   here, not 1-x0). Both zero simultaneously -> whole-phase disable in dispatch table. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && !(z_b.bulk_rock[z_b.K2O_id] == 0.)){
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	if (z_b.bulk_rock[z_b.K2O_id] == 0. && !(z_b.bulk_rock[z_b.Na2O_id] == 0.)){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for igad_mel
*/
SS_ref G_SS_igad_mel_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mel_W24");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"geh","ak","fak","nml","fge"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","n","y","f"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaM1","xCaM1","xMgT1","xFeT1","xAlT1","xFe3T1","xAlT2","xSiT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    SS_ref_db.W[0] = 15.00;
    SS_ref_db.W[1] = 13.50;
    SS_ref_db.W[2] = 1.000;
    SS_ref_db.W[3] = 0.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 15.00;
    SS_ref_db.W[7] = 13.50;
    SS_ref_db.W[8] = 13.50;
    SS_ref_db.W[9] = 1.000;
    
    
    em_data geh_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geh", 
    										"equilibrium"	);
    
    em_data ak_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ak", 
    										"equilibrium"	);
    
    em_data sp_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"ordered"	);
    
    em_data herc_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"ordered"	);
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= geh_eq.gb;
    SS_ref_db.gbase[1] 		= ak_eq.gb;
    SS_ref_db.gbase[2] 		= ak_eq.gb + herc_or.gb - sp_or.gb + 4.05;
    SS_ref_db.gbase[3] 		= ab_eq.gb - an_eq.gb + geh_eq.gb - 25.14;
    SS_ref_db.gbase[4] 		= acm_eq.gb + geh_eq.gb - jd_eq.gb + 7.81;
    
    SS_ref_db.ElShearMod[0] 	= geh_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ak_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= ak_eq.ElShearMod + herc_or.ElShearMod - sp_or.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= ab_eq.ElShearMod - an_eq.ElShearMod + geh_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= acm_eq.ElShearMod + geh_eq.ElShearMod - jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= geh_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ak_eq.C[i];
        SS_ref_db.Comp[2][i] 	= ak_eq.C[i] + herc_or.C[i] - sp_or.C[i];
        SS_ref_db.Comp[3][i] 	= ab_eq.C[i] - an_eq.C[i] + geh_eq.C[i];
        SS_ref_db.Comp[4][i] 	= acm_eq.C[i] + geh_eq.C[i] - jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* Na2O: nml (p[3]=2*x1, bare) - clean single pin x1("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
	/* CaO: geh/ak/fak/nml/fge are ALL Ca-bearing (ak/geh serve as the Ca-bearing base
	   component for every reaction-derived endmember here) - melilite group minerals
	   are unconditionally calcic, no Ca-free corner exists. Whole-phase disable added
	   in the dispatch table, same class as ep/epidote in ig/mb/mp. */

    return SS_ref_db;
}



/**************************************************************************************/
/**************************************************************************************/
/*********************Evan&Frost DATABASE (Evans&Frost , 2021)*************************/
/**************************************************************************************/
/**************************************************************************************/

/**
   retrieve reference thermodynamic data for ev_fluid
*/
SS_ref G_SS_um_fluid_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fl_EF21");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"H2","H2O"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xH2","xH2O"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    em_data H2_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"H2", 
    										"equilibrium"	);
    
    em_data H2O_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"H2O", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= H2_eq.gb;
    SS_ref_db.gbase[1] 		= H2O_eq.gb;

    SS_ref_db.ElShearMod[0] 	= H2_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= H2O_eq.ElShearMod;

    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= H2_eq.C[i];
        SS_ref_db.Comp[1][i] 	= H2O_eq.C[i];
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };

    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 0.01-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_ol
*/
SS_ref G_SS_um_ol_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ol_H11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"fo","fa"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMg","xFe"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 8.0;
    
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= fo_eq.gb;
    SS_ref_db.gbase[1] 		= fa_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= fo_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fa_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= fo_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fa_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_br
*/
SS_ref G_SS_um_br_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"br_E13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"br","fbr"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMg","xFe"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    em_data br_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"br", 
    										"equilibrium"	);
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= br_eq.gb;
    SS_ref_db.gbase[1] 		= br_eq.gb + fa_eq.gb/2.0 - fo_eq.gb/2.0 + 2.0;
    
    SS_ref_db.ElShearMod[0] 	= br_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= br_eq.ElShearMod + fa_eq.ElShearMod/2.0 - fo_eq.ElShearMod/2.0;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= br_eq.C[i];
        SS_ref_db.Comp[1][i] 	= br_eq.C[i] + fa_eq.C[i]/2.0 - fo_eq.C[i]/2.0;
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_ch
*/
SS_ref G_SS_um_ch_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ch_EF21");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"chum","chuf"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMg","xFe"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 36.000;
    
    
    em_data chum_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"chum", 
    										"equilibrium"	);
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= chum_eq.gb;
    SS_ref_db.gbase[1] 		= chum_eq.gb + 9.0*fa_eq.gb/2.0 - 9.0*fo_eq.gb/2.0 - 5.0;
    
    SS_ref_db.ElShearMod[0] 	= chum_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= chum_eq.ElShearMod + 9.0*fa_eq.ElShearMod/2.0 - 9.0*fo_eq.ElShearMod/2.0;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= chum_eq.C[i];
        SS_ref_db.Comp[1][i] 	= chum_eq.C[i] + 9.0*fa_eq.C[i]/2.0 - 9.0*fo_eq.C[i]/2.0;
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_atg
*/
SS_ref G_SS_um_atg_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"atg_EF21");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"atgf","fatg","atgo","aatg","oatg"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","t"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xFe3M1","xAlM1","xMgM2","xFeM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.000;
    SS_ref_db.W[1] = 4.0;
    SS_ref_db.W[2] = 10.000;
    SS_ref_db.W[3] = 8.0;
    SS_ref_db.W[4] = 8.0;
    SS_ref_db.W[5] = 15.000;
    SS_ref_db.W[6] = 13.600;
    SS_ref_db.W[7] = 7.0;
    SS_ref_db.W[8] = 5.6000;
    SS_ref_db.W[9] = 2.0;
    
    
    em_data atg_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"atg", 
    										"equilibrium"	);
    
    em_data fta_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fta", 
    										"equilibrium"	);
    
    em_data ta_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ta", 
    										"equilibrium"	);
    
    em_data tats_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tats", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= atg_eq.gb/16.0;
    SS_ref_db.gbase[1] 		= atg_eq.gb/16.0 + fta_eq.gb - ta_eq.gb - 28.0;
    SS_ref_db.gbase[2] 		= atg_eq.gb/16.0 + fta_eq.gb/3.0 - ta_eq.gb/3.0 - 11.33;
    SS_ref_db.gbase[3] 		= atg_eq.gb/16.0 - ta_eq.gb + tats_eq.gb - 36.0;
    SS_ref_db.gbase[4] 		= andr_eq.gb/2.0 + atg_eq.gb/16.0 - gr_eq.gb/2.0 - ta_eq.gb + tats_eq.gb - 5.0;
    
    SS_ref_db.ElShearMod[0] 	= atg_eq.ElShearMod/16.0;
    SS_ref_db.ElShearMod[1] 	= atg_eq.ElShearMod/16.0 + fta_eq.ElShearMod - ta_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= atg_eq.ElShearMod/16.0 + fta_eq.ElShearMod/3.0 - ta_eq.ElShearMod/3.0;
    SS_ref_db.ElShearMod[3] 	= atg_eq.ElShearMod/16.0 - ta_eq.ElShearMod + tats_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= andr_eq.ElShearMod/2.0 + atg_eq.ElShearMod/16.0 - gr_eq.ElShearMod/2.0 - ta_eq.ElShearMod + tats_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= atg_eq.C[i]/16.0;
        SS_ref_db.Comp[1][i] 	= atg_eq.C[i]/16.0 + fta_eq.C[i] - ta_eq.C[i];
        SS_ref_db.Comp[2][i] 	= atg_eq.C[i]/16.0 + fta_eq.C[i]/3.0 - ta_eq.C[i]/3.0;
        SS_ref_db.Comp[3][i] 	= atg_eq.C[i]/16.0 - ta_eq.C[i] + tats_eq.C[i];
        SS_ref_db.Comp[4][i] 	= andr_eq.C[i]/2.0 + atg_eq.C[i]/16.0 - gr_eq.C[i]/2.0 - ta_eq.C[i] + tats_eq.C[i];
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_g
*/
SS_ref G_SS_um_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_H18");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"py","alm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 0.1*SS_ref_db.P + 4.0;
    
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    //!!! RANGE MISSING, WAIT FOR UPDATE !!!
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_ta
*/
SS_ref G_SS_um_ta_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ta_EF21");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ta","fta","tao","tats","ota","tap"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","v","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xvM1","xMgM23","xFeM23","xFe3M23","xAlM23","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.000;
    SS_ref_db.W[1] = 8.0;
    SS_ref_db.W[2] = 10.000;
    SS_ref_db.W[3] = 9.5000;
    SS_ref_db.W[4] = 55.000;
    SS_ref_db.W[5] = 4.0;
    SS_ref_db.W[6] = 16.500;
    SS_ref_db.W[7] = 16.300;
    SS_ref_db.W[8] = 43.000;
    SS_ref_db.W[9] = 12.500;
    SS_ref_db.W[10] = 12.300;
    SS_ref_db.W[11] = 52.000;
    SS_ref_db.W[12] = 0.50;
    SS_ref_db.W[13] = 65.000;
    SS_ref_db.W[14] = 66.500;
    
    
    em_data ta_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ta", 
    										"equilibrium"	);
    
    em_data fta_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fta", 
    										"equilibrium"	);
    
    em_data tats_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tats", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data tap_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tap", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ta_eq.gb;
    SS_ref_db.gbase[1] 		= fta_eq.gb;
    SS_ref_db.gbase[2] 		= 2.0*fta_eq.gb/3.0 + ta_eq.gb/3.0 - 2.0;
    SS_ref_db.gbase[3] 		= tats_eq.gb;
    SS_ref_db.gbase[4] 		= andr_eq.gb/2.0 - gr_eq.gb/2.0 + tats_eq.gb + 4.0;
    SS_ref_db.gbase[5] 		= tap_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ta_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fta_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 2.0*fta_eq.ElShearMod/3.0 + ta_eq.ElShearMod/3.0;
    SS_ref_db.ElShearMod[3] 	= tats_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= andr_eq.ElShearMod/2.0 - gr_eq.ElShearMod/2.0 + tats_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= tap_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ta_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fta_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 2.0*fta_eq.C[i]/3.0 + ta_eq.C[i]/3.0;
        SS_ref_db.Comp[3][i] 	= tats_eq.C[i];
        SS_ref_db.Comp[4][i] 	= andr_eq.C[i]/2.0 - gr_eq.C[i]/2.0 + tats_eq.C[i];
        SS_ref_db.Comp[5][i] 	= tap_eq.C[i];
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps; SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_chl
*/
SS_ref G_SS_um_chl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"chl_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"clin","afchl","ames","daph","ochl1","ochl4","f3clin"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","m","t","QA1","Q1","Q4"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xMgM23","xFeM23","xMgM4","xFeM4","xFe3M4","xAlM4","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 17.00;
    SS_ref_db.W[1] = 17.00;
    SS_ref_db.W[2] = 20.00;
    SS_ref_db.W[3] = 30.00;
    SS_ref_db.W[4] = 21.00;
    SS_ref_db.W[5] = 2.000;
    SS_ref_db.W[6] = 16.00;
    SS_ref_db.W[7] = 37.00;
    SS_ref_db.W[8] = 20.00;
    SS_ref_db.W[9] = 4.000;
    SS_ref_db.W[10] = 15.00;
    SS_ref_db.W[11] = 30.00;
    SS_ref_db.W[12] = 29.00;
    SS_ref_db.W[13] = 13.00;
    SS_ref_db.W[14] = 19.00;
    SS_ref_db.W[15] = 18.00;
    SS_ref_db.W[16] = 33.00;
    SS_ref_db.W[17] = 22.00;
    SS_ref_db.W[18] = 24.00;
    SS_ref_db.W[19] = 28.60;
    SS_ref_db.W[20] = 19.00;
    
    
    em_data clin_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"clin", 
    										"equilibrium"	);
    
    em_data afchl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"afchl", 
    										"equilibrium"	);
    
    em_data ames_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ames", 
    										"equilibrium"	);
    
    em_data daph_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"daph", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= clin_eq.gb;
    SS_ref_db.gbase[1] 		= afchl_eq.gb;
    SS_ref_db.gbase[2] 		= ames_eq.gb;
    SS_ref_db.gbase[3] 		= daph_eq.gb;
    SS_ref_db.gbase[4] 		= afchl_eq.gb - clin_eq.gb + daph_eq.gb + 3.0;
    SS_ref_db.gbase[5] 		= afchl_eq.gb - clin_eq.gb/5.0 + daph_eq.gb/5 + 2.4;
    SS_ref_db.gbase[6] 		= andr_eq.gb/2.0 + clin_eq.gb - gr_eq.gb/2.0 + 40;
    
    SS_ref_db.ElShearMod[0] 	= clin_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= afchl_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= ames_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= afchl_eq.ElShearMod - clin_eq.ElShearMod + daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= afchl_eq.ElShearMod - clin_eq.ElShearMod/5.0 + daph_eq.ElShearMod/5.0;
    SS_ref_db.ElShearMod[6] 	= andr_eq.ElShearMod/2.0 + clin_eq.ElShearMod - gr_eq.ElShearMod/2.0;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= clin_eq.C[i];
        SS_ref_db.Comp[1][i] 	= afchl_eq.C[i];
        SS_ref_db.Comp[2][i] 	= ames_eq.C[i];
        SS_ref_db.Comp[3][i] 	= daph_eq.C[i];
        SS_ref_db.Comp[4][i] 	= afchl_eq.C[i] - clin_eq.C[i] + daph_eq.C[i];
        SS_ref_db.Comp[5][i] 	= afchl_eq.C[i] - clin_eq.C[i]/5.0 + daph_eq.C[i]/5.0;
        SS_ref_db.Comp[6][i] 	= andr_eq.C[i]/2.0 + clin_eq.C[i] - gr_eq.C[i]/2.0;
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
  
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
  
    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for ev_anth
*/
SS_ref G_SS_um_anth_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"anth_D07");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"anth","gedf","fant","a","b"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","c","Q1","Q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM4","xFeM4","xMgM13","xFeM13","xAlM2","xMgM2","xFeM2","xAlT1","xSiT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = 25.00;
    SS_ref_db.W[1] = 33.00;
    SS_ref_db.W[2] = 18.00;
    SS_ref_db.W[3] = 23.00;
    SS_ref_db.W[4] = 39.50;
    SS_ref_db.W[5] = 29.00;
    SS_ref_db.W[6] = 34.60;
    SS_ref_db.W[7] = 12.00;
    SS_ref_db.W[8] = 8.000;
    SS_ref_db.W[9] = 20.00;
    
    SS_ref_db.v[0] = 1.000;
    SS_ref_db.v[1] = 1.500;
    SS_ref_db.v[2] = 1.000;
    SS_ref_db.v[3] = 1.000;
    SS_ref_db.v[4] = 1.000;
    
    
    em_data anth_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"anth", 
    										"equilibrium"	);
    
    em_data ged_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ged", 
    										"equilibrium"	);
    
    em_data fanth_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fanth", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= anth_eq.gb;
    SS_ref_db.gbase[1] 		= ged_eq.gb + 22.0;
    SS_ref_db.gbase[2] 		= fanth_eq.gb + 7.0;
    SS_ref_db.gbase[3] 		= 3.0*anth_eq.gb/7.0 + 4.0*fanth_eq.gb/7.0 - 5.5;
    SS_ref_db.gbase[4] 		= 2.0*anth_eq.gb/7.0 + 5.0*fanth_eq.gb/7.0 - 6.7;
    
    SS_ref_db.ElShearMod[0] 	= anth_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ged_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fanth_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 3.0*anth_eq.ElShearMod/7.0 + 4.0*fanth_eq.ElShearMod/7.0;
    SS_ref_db.ElShearMod[4] 	= 2.0*anth_eq.ElShearMod/7.0 + 5.0*fanth_eq.ElShearMod/7.0;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= anth_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ged_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fanth_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 3.0*anth_eq.C[i]/7.0 + 4.0*fanth_eq.C[i]/7.0;
        SS_ref_db.Comp[4][i] 	= 2.0*anth_eq.C[i]/7.0 + 5.0*fanth_eq.C[i]/7.0;
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -1.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_spi
*/
SS_ref G_SS_um_spi_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"spi_W02");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"herc","sp","mt"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xAl","xFe3","xMg","xFe2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 0.0;
    SS_ref_db.W[1] = 18.500;
    SS_ref_db.W[2] = 40.000;
    
    
    em_data herc_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"equilibrium"	);
    
    em_data sp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"equilibrium"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= herc_eq.gb;
    SS_ref_db.gbase[1] 		= sp_eq.gb;
    SS_ref_db.gbase[2] 		= mt_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= herc_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mt_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= herc_eq.C[i];
        SS_ref_db.Comp[1][i] 	= sp_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mt_eq.C[i];
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0; 
		SS_ref_db.bounds_ref[1][1] = 1.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_opx
*/
SS_ref G_SS_um_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","mgts","fopx"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xFe3M1","xAlM1","xMgM2","xFeM2","xAlT","xSiT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 7.0;
    SS_ref_db.W[1] = 4.0;
    SS_ref_db.W[2] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[3] = 11.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[4] = 4.0;
    SS_ref_db.W[5] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[6] = 11.6 - 0.15*SS_ref_db.P;
    SS_ref_db.W[7] = 17.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[8] = 15.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[9] = 1.0;
    
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data mgts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= en_eq.gb/2.0 + fs_eq.gb/2.0 - 6.6;
    SS_ref_db.gbase[3] 		= mgts_eq.gb;
    SS_ref_db.gbase[4] 		= andr_eq.gb/2.0 - gr_eq.gb/2.0 + mgts_eq.gb + 2.0;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= en_eq.ElShearMod/2.0 + fs_eq.ElShearMod/2.0;
    SS_ref_db.ElShearMod[3] 	= mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= andr_eq.ElShearMod/2.0 - gr_eq.ElShearMod/2.0 + mgts_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= en_eq.C[i]/2.0 + fs_eq.C[i]/2.0;
        SS_ref_db.Comp[3][i] 	= mgts_eq.C[i];
        SS_ref_db.Comp[4][i] 	= andr_eq.C[i]/2.0 - gr_eq.C[i]/2.0 + mgts_eq.C[i];
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ev_po
*/
SS_ref G_SS_um_po_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"po_E10");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"trov","trot"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"y"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xfeM2","xVM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    

    SS_ref_db.W[0] = -3.190;
    
    
    em_data trov_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"trov", 
    										"equilibrium"	);
    
    em_data trot_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"trot", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= trov_eq.gb;
    SS_ref_db.gbase[1] 		= trot_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= trov_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= trot_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= trov_eq.C[i];
        SS_ref_db.Comp[1][i] 	= trot_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;


    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ume_pl4tr
*/
SS_ref G_SS_ume_pl4tr_function(SS_ref SS_ref_db,  char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fsp_H22");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ab","an"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xAlTB","xSiTB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = -0.04*SS_ref_db.P - 0.00935*SS_ref_db.T + 14.6;
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };

    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;

	/* pl4tr is a bare 2-endmember ab(Na)/an(Ca) join (p[ab]=1-x0, p[an]=x0) - no corner is
	   both Ca-free AND Na-free (mole fractions always sum to 1); the combined case is
	   handled as a whole-phase disable at dispatch, same class as mb's abc. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;      /* an */
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;      /* ab */
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ume_amp
*/
SS_ref G_SS_ume_amp_function(SS_ref SS_ref_db,  char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"amp_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"tr","tsm","prgm","glm","cumm","grnm","a","b","mrb"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","c","f","Q1","Q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xvA","xNaA","xMgM13","xFeM13","xMgM2","xFeM2","xAlM2","xFe3M2","xCaM4","xMgM4","xFeM4","xNaM4","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 20.;
    SS_ref_db.W[1] = 25.;
    SS_ref_db.W[2] = 65.;
    SS_ref_db.W[3] = 45.;
    SS_ref_db.W[4] = 75.;
    SS_ref_db.W[5] = 57.;
    SS_ref_db.W[6] = 63.;
    SS_ref_db.W[7] = 52.;
    SS_ref_db.W[8] = -40.;
    SS_ref_db.W[9] = 25.;
    SS_ref_db.W[10] = 70.;
    SS_ref_db.W[11] = 80.;
    SS_ref_db.W[12] = 70.;
    SS_ref_db.W[13] = 72.5;
    SS_ref_db.W[14] = 20.;
    SS_ref_db.W[15] = 50.;
    SS_ref_db.W[16] = 90.;
    SS_ref_db.W[17] = 106.700000000000;
    SS_ref_db.W[18] = 94.8;
    SS_ref_db.W[19] = 94.8;
    SS_ref_db.W[20] = 40.;
    SS_ref_db.W[21] = 100.;
    SS_ref_db.W[22] = 113.500000000000;
    SS_ref_db.W[23] = 100.;
    SS_ref_db.W[24] = 111.200000000000;
    SS_ref_db.W[25] = 0.0;
    SS_ref_db.W[26] = 33.;
    SS_ref_db.W[27] = 18.;
    SS_ref_db.W[28] = 23.;
    SS_ref_db.W[29] = 80.;
    SS_ref_db.W[30] = 12.;
    SS_ref_db.W[31] = 8.0;
    SS_ref_db.W[32] = 91.;
    SS_ref_db.W[33] = 20.;
    SS_ref_db.W[34] = 80.;
    SS_ref_db.W[35] = 90.;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.5;
    SS_ref_db.v[2] = 1.7;
    SS_ref_db.v[3] = 0.80;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.0;
    SS_ref_db.v[7] = 1.0;
    SS_ref_db.v[8] = 0.80;
    
    
    em_data tr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data ts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ts", 
    										"equilibrium"	);
    
    em_data parg_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"parg", 
    										"equilibrium"	);
    
    em_data gl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data cumm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cumm", 
    										"equilibrium"	);
    
    em_data grun_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"grun", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= tr_eq.gb;
    SS_ref_db.gbase[1] 		= ts_eq.gb + 10.0;
    SS_ref_db.gbase[2] 		= parg_eq.gb - 10.0;
    SS_ref_db.gbase[3] 		= gl_eq.gb - 3.0;
    SS_ref_db.gbase[4] 		= cumm_eq.gb;
    SS_ref_db.gbase[5] 		= grun_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= 0.428571428571429*cumm_eq.gb + 0.571428571428571*grun_eq.gb - 11.2;
    SS_ref_db.gbase[7] 		= 0.285714285714286*cumm_eq.gb + 0.714285714285714*grun_eq.gb - 13.8;
    SS_ref_db.gbase[8] 		= andr_eq.gb + gl_eq.gb -gr_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= tr_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ts_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gl_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= cumm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.428571428571429*cumm_eq.ElShearMod + 0.571428571428571*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.285714285714286*cumm_eq.ElShearMod + 0.714285714285714*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= andr_eq.ElShearMod + gl_eq.ElShearMod -gr_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= tr_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ts_eq.C[i];
        SS_ref_db.Comp[2][i] 	= parg_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gl_eq.C[i];
        SS_ref_db.Comp[4][i] 	= cumm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= grun_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.428571428571429*cumm_eq.C[i] + 0.571428571428571*grun_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.285714285714286*cumm_eq.C[i] + 0.714285714285714*grun_eq.C[i];
        SS_ref_db.Comp[8][i] 	= andr_eq.C[i] + gl_eq.C[i] -gr_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = -1.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = -1.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
	/* pin: prgm (Na2O) - p[prgm]=x3 ("a"), single var, bare, clean. Unlike mb/mpe's 11-em
	   amp, ume's amp has no kprg (K-pargasite) endmember at all - K2O never made it into
	   this model - so prgm is not product-coupled with anything and needs no combined pin. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* prgm */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
		/* pin: glm+mrb (Na2O). p[glm]=x2-x5, p[mrb]=x5 (px_ume_amp), so p[glm]+p[mrb]=x2 -
		   pinning x2("z") alone only zeroes that SUM; x5("f") must ALSO be pinned - same
		   variable the O check above already pins, reused here as an independent trigger. */
		SS_ref_db.z_em[3]          = 0.0;      /* glm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[8]          = 0.0;      /* mrb */
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
	/* penalty: any endmember carrying CaO - tr (em0) is amp's own baseline/reference
	   endmember, unconditionally calcic, so unpinnable; tsm/prgm also carry Ca. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ume_aug
*/
SS_ref G_SS_ume_aug_function(SS_ref SS_ref_db,  char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"aug_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"di","cenh","cfs","jdm","acmm","ocats","dcats","fmc"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","z","j","Qfm","Qa1"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xMgM2","xFeM2","xCaM2","xNaM2","xSiT1","xAlT1","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };

    SS_ref_db.W[0] = 29.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[1] = 25.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[2] = 26.0;
    SS_ref_db.W[3] = 21.0;
    SS_ref_db.W[4] = 12.3 - 0.01*SS_ref_db.P;
    SS_ref_db.W[5] = 12.3 - 0.01*SS_ref_db.P;
    SS_ref_db.W[6] = 20.6 - 0.03*SS_ref_db.P;
    SS_ref_db.W[7] = 2.30;
    SS_ref_db.W[8] = 50.0;
    SS_ref_db.W[9] = 62.0;
    SS_ref_db.W[10] = 45.7 - 0.29*SS_ref_db.P;
    SS_ref_db.W[11] = 45.7 - 0.29*SS_ref_db.P;
    SS_ref_db.W[12] = 4.00;
    SS_ref_db.W[13] = 60.0;
    SS_ref_db.W[14] = 58.0;
    SS_ref_db.W[15] = 48.0;
    SS_ref_db.W[16] = 48.0;
    SS_ref_db.W[17] = 3.50;
    SS_ref_db.W[18] = 5.00;
    SS_ref_db.W[19] = 40.0;
    SS_ref_db.W[20] = 40.0;
    SS_ref_db.W[21] = 40.0;
    SS_ref_db.W[22] = 35.0;
    SS_ref_db.W[23] = 35.0;
    SS_ref_db.W[24] = 60.0;
    SS_ref_db.W[25] = 0.01*SS_ref_db.P + 3.8;
    SS_ref_db.W[26] = 50.0;
    SS_ref_db.W[27] = 50.0;
    
    SS_ref_db.v[0] = 1.20;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 1.00;
    SS_ref_db.v[3] = 1.20;
    SS_ref_db.v[4] = 1.20;
    SS_ref_db.v[5] = 1.90;
    SS_ref_db.v[6] = 1.90;
    SS_ref_db.v[7] = 1.00;
    
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data cats_or 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"ordered"	);
    
    SS_ref_db.gbase[0] 		= di_eq.gb;
    SS_ref_db.gbase[1] 		= 0.048*SS_ref_db.P - 0.002*SS_ref_db.T + en_eq.gb + 3.5;
    SS_ref_db.gbase[2] 		= 0.045*SS_ref_db.P - 0.002*SS_ref_db.T + fs_eq.gb + 2.1;
    SS_ref_db.gbase[3] 		= jd_eq.gb + 2.0;
    SS_ref_db.gbase[4] 		= acm_eq.gb - 5.0;
    SS_ref_db.gbase[5] 		= cats_or.gb;
    SS_ref_db.gbase[6] 		= 0.01*SS_ref_db.P - 0.002882*SS_ref_db.T + cats_or.gb + 3.8;
    SS_ref_db.gbase[7] 		= 0.0465*SS_ref_db.P - 0.002*SS_ref_db.T + 0.5*en_eq.gb + 0.5*fs_eq.gb - 1.6;
    
    SS_ref_db.ElShearMod[0] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= acm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= cats_or.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= cats_or.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= di_eq.C[i];
        SS_ref_db.Comp[1][i] 	= en_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[4][i] 	= acm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= cats_or.C[i];
        SS_ref_db.Comp[6][i] 	= cats_or.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* pin: acmm+jdm (Na2O). p[acmm]=x2, p[jdm]=x4-x2 (px_ume_aug), so acmm needs Na AND O
	   (sodic-ferric pyroxene) - already zeroed by the O check above via x2=0, reused here
	   as an independent trigger. jdm additionally needs x4=0 to vanish once x2=0. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;      /* acmm */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;      /* jdm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* pin: di+ocats+dcats (CaO). p[di]=x3-x1, p[dcats]=x1-x6, p[ocats]=x6 (px_ume_aug), so
	   di+dcats+ocats=x3 - a 3-way entangled group. Pinning x1=0, x3=0, x6=0 together zeroes
	   each individually (verified algebraically): di=x3-x1=0, dcats=x1-x6=0, ocats=x6=0.
	   Safe for cfs/cenh/jdm/fmc (the only other endmembers referencing x1/x3/x6): those
	   references are all additive/product cross-terms, not bare factors, so they just lose
	   a term rather than being incorrectly zeroed. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;      /* di */
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;      /* x1 = "y" */
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;      /* x3 = "z" */
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[5]          = 0.0;      /* ocats */
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.z_em[6]          = 0.0;      /* dcats */
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;      /* x6 = "Qa1" */
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for ume_spl
*/
SS_ref G_SS_ume_spl_function(SS_ref SS_ref_db,  char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"spl_T21");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"nsp","isp","nhc","ihc","nmt","imt","pcr"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","q1","q2","q3"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgT","xFeT","xAlT","xFe3T","xMgM","xFeM","xAlM","xFe3M","xCrM"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = -6.70000000000000;
    SS_ref_db.W[1] = 3.60000000000000;
    SS_ref_db.W[2] = -9.80000000000000;
    SS_ref_db.W[3] = 43.2000000000000;
    SS_ref_db.W[4] = 49.5000000000000;
    SS_ref_db.W[5] = -0.08*SS_ref_db.P - 38.4;
    SS_ref_db.W[6] = 2.70000000000000;
    SS_ref_db.W[7] = -3.50000000000000;
    SS_ref_db.W[8] = 36.8000000000000;
    SS_ref_db.W[9] = 20.7000000000000;
    SS_ref_db.W[10] = -0.08*SS_ref_db.P - 21.6;
    SS_ref_db.W[11] = -6.00000000000000;
    SS_ref_db.W[12] = 17.5000000000000;
    SS_ref_db.W[13] = 51.6000000000000;
    SS_ref_db.W[14] = -53.8000000000000;
    SS_ref_db.W[15] = -4.10000000000000;
    SS_ref_db.W[16] = 10.0000000000000;
    SS_ref_db.W[17] = -38.8000000000000;
    SS_ref_db.W[18] = 18.1000000000000;
    SS_ref_db.W[19] = 12.1000000000000;
    SS_ref_db.W[20] = -8.70000000000000;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 1.0;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.0;
    
    
    em_data sp_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"ordered"	);
    
    em_data herc_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"ordered"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    em_data pcr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"picr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= sp_or.gb;
    SS_ref_db.gbase[1] 		= -0.005763*SS_ref_db.T + sp_or.gb + 23.5;
    SS_ref_db.gbase[2] 		= herc_or.gb;
    SS_ref_db.gbase[3] 		= -0.005763*SS_ref_db.T + herc_or.gb + 23.6;
    SS_ref_db.gbase[4] 		= 0.005763*SS_ref_db.T + mt_eq.gb;
    SS_ref_db.gbase[5] 		= mt_eq.gb + 0.3;
    SS_ref_db.gbase[6] 		= pcr_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_or.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= herc_or.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= pcr_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= sp_or.C[i];
        SS_ref_db.Comp[1][i] 	= sp_or.C[i];
        SS_ref_db.Comp[2][i] 	= herc_or.C[i];
        SS_ref_db.Comp[3][i] 	= herc_or.C[i];
        SS_ref_db.Comp[4][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[5][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[6][i] 	= pcr_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    
    if (z_b.bulk_rock[z_b.Cr2O3_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* pin: nmt+imt (O). p[nmt]=1/3*x1*(1-x2)-2/3*x5, p[imt]=2/3*x1*(1-x2)+2/3*x5
	   (px_ume_spl); pinning x1("y")=0 kills the shared x1*(1-x2) product in both, and x5
	   ("q3") must ALSO be pinned to kill the remaining standalone +/-2/3*x5 term in each
	   (verified exact-zero for all x0,x2,x3,x4). x1=0 does not wrongly zero nhc/ihc (p[2],
	   p[3] remain free functions of x0/x4/x5 once the x1*x2 cross-term drops out). */
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;      /* nmt */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.z_em[5]          = 0.0;      /* imt */
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;      /* x1 = "y" */
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;      /* x5 = "q3" */
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mtl_g
*/
SS_ref G_SS_mtl_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"py","alm","gr","maj","gfm","nagt"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xCaM1","xNaM1","xAlM2","xMgM2","xFeM2","xSiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","c","y","Q","n"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 3.0;
    SS_ref_db.W[1] = 33.;
    SS_ref_db.W[2] = 15.;
    SS_ref_db.W[3] = 13.50;
    SS_ref_db.W[4] = 14.;
    SS_ref_db.W[5] = 5.0;
    SS_ref_db.W[6] = 18.;
    SS_ref_db.W[7] = 16.50;
    SS_ref_db.W[8] = 11.20;
    SS_ref_db.W[9] = 48.;
    SS_ref_db.W[10] = 46.50;
    SS_ref_db.W[11] = 30.;
    SS_ref_db.W[12] = 0.50;
    SS_ref_db.W[13] = 8.5;
    SS_ref_db.W[14] = 7.0;
    
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data maj_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"maj", 
    										"equilibrium"	);
    
    em_data nagt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"nagt", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    SS_ref_db.gbase[2] 		= gr_eq.gb;
    SS_ref_db.gbase[3] 		= maj_eq.gb;
    SS_ref_db.gbase[4] 		= 1.0/3.0*alm_eq.gb + maj_eq.gb - 1.0/3.0*py_eq.gb - 10.0;
    SS_ref_db.gbase[5] 		= nagt_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= maj_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 1.0/3.0*alm_eq.ElShearMod + maj_eq.ElShearMod - 1.0/3.0*py_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= nagt_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
        SS_ref_db.Comp[2][i] 	= gr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= maj_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 1.0/3.0*alm_eq.C[i] + maj_eq.C[i] - 1.0/3.0*py_eq.C[i];
        SS_ref_db.Comp[5][i] 	= nagt_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	/* CaO: gr (p[2]=x1, bare) - clean single pin x1("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
	/* Na2O: nagt (p[5]=x4, bare) - clean single pin x4("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
		SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_fp
*/
SS_ref G_SS_mtl_fp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fp_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"per","fper"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 18.;
    
    
    em_data per_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"per", 
    										"equilibrium"	);
    
    em_data fper_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fper", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= per_eq.gb;
    SS_ref_db.gbase[1] 		= fper_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= per_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fper_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= per_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fper_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_mpv
*/
SS_ref G_SS_mtl_mpv_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mpv_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mpv","fpvm","cpvm","apv","npvm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xCaM1","xMgM1","xFeM1","xNaM1","xAlM1","xAlM2","xSiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","n"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 12.;
    SS_ref_db.W[1] = 15.;
    SS_ref_db.W[2] = 20.;
    SS_ref_db.W[3] = 22.;
    SS_ref_db.W[4] = 10.50;
    SS_ref_db.W[5] = 14.;
    SS_ref_db.W[6] = 15.40;
    SS_ref_db.W[7] = 5.0;
    SS_ref_db.W[8] = 7.5;
    SS_ref_db.W[9] = 2.5;
    
    
    em_data mpv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mpv", 
    										"equilibrium"	);
    
    em_data fpv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fpv", 
    										"equilibrium"	);
    
    em_data cpv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cpv", 
    										"equilibrium"	);
    
    em_data apv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"apv", 
    										"equilibrium"	);
    
    em_data npv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"npv", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mpv_eq.gb;
    SS_ref_db.gbase[1] 		= fpv_eq.gb - 9.5;
    SS_ref_db.gbase[2] 		= cpv_eq.gb + 60.0;
    SS_ref_db.gbase[3] 		= apv_eq.gb;
    SS_ref_db.gbase[4] 		= npv_eq.gb + 16.0;
    
    SS_ref_db.ElShearMod[0] 	= mpv_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fpv_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= cpv_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= apv_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= npv_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mpv_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fpv_eq.C[i];
        SS_ref_db.Comp[2][i] 	= cpv_eq.C[i];
        SS_ref_db.Comp[3][i] 	= apv_eq.C[i];
        SS_ref_db.Comp[4][i] 	= npv_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	/* CaO: cpvm (p[2]=x2, bare) - a minor Ca-perovskite admixture in bridgmanite here
	   (unlike the standalone "cpv" phase below where this same endmember is the
	   phase-defining component) - clean single pin x2("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* Na2O: npvm (p[4]=x3, bare) - clean single pin x3("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
		SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_cpv
*/
SS_ref G_SS_mtl_cpv_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cpv_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mpv","fpvm","cpvm","apv","npvm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xCaM1","xMgM1","xFeM1","xNaM1","xAlM1","xAlM2","xSiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","n"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 12.;
    SS_ref_db.W[1] = 15.;
    SS_ref_db.W[2] = 20.;
    SS_ref_db.W[3] = 22.;
    SS_ref_db.W[4] = 10.50;
    SS_ref_db.W[5] = 14.;
    SS_ref_db.W[6] = 15.40;
    SS_ref_db.W[7] = 5.0;
    SS_ref_db.W[8] = 7.5;
    SS_ref_db.W[9] = 2.5;
    
    
    em_data mpv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mpv", 
    										"equilibrium"	);
    
    em_data fpv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fpv", 
    										"equilibrium"	);
    
    em_data cpv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cpv", 
    										"equilibrium"	);
    
    em_data apv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"apv", 
    										"equilibrium"	);
    
    em_data npv_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"npv", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mpv_eq.gb + 27.0;
    SS_ref_db.gbase[1] 		= fpv_eq.gb /*- 9.5*/ + 14.0;
    SS_ref_db.gbase[2] 		= cpv_eq.gb /*+ 60.0*/;
    SS_ref_db.gbase[3] 		= apv_eq.gb + 20.0;
    SS_ref_db.gbase[4] 		= npv_eq.gb + /*16.0*/ + 25.0;
    
    SS_ref_db.ElShearMod[0] 	= mpv_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fpv_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= cpv_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= apv_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= npv_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mpv_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fpv_eq.C[i];
        SS_ref_db.Comp[2][i] 	= cpv_eq.C[i];
        SS_ref_db.Comp[3][i] 	= apv_eq.C[i];
        SS_ref_db.Comp[4][i] 	= npv_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	/* Na2O: npvm (p[4]=x3, bare) - clean single pin x3("n"). CaO is NOT handled here:
	   cpvm (Ca-perovskite) is THIS phase's defining component (gbase[2]=cpv_eq.gb with
	   zero offset, everything else penalized relative to it) - CaO=0 means cpv has no
	   reason to exist at all, handled as a whole-phase disable in the dispatch table
	   instead of a phase-internal pin (unlike mtl_mpv above, where the identical
	   endmember is only a minor admixture). */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
		SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}

    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mtl_crn
*/
SS_ref G_SS_mtl_crn_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"crn_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"cor","mcor","fcor"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xAlM2","xSiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 12.;
    SS_ref_db.W[1] = 10.;
    SS_ref_db.W[2] = 4.0;
    
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data mcor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mcor", 
    										"equilibrium"	);
    
    em_data mak_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mak", 
    										"equilibrium"	);
    
    em_data fak_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fak", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= cor_eq.gb;
    SS_ref_db.gbase[1] 		= mcor_eq.gb;
    SS_ref_db.gbase[2] 		= fak_eq.gb - mak_eq.gb + mcor_eq.gb - 15.0;
    
    SS_ref_db.ElShearMod[0] 	= cor_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= mcor_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fak_eq.ElShearMod - mak_eq.ElShearMod + mcor_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= cor_eq.C[i];
        SS_ref_db.Comp[1][i] 	= mcor_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fak_eq.C[i] - mak_eq.C[i] + mcor_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_cf
*/
SS_ref G_SS_mtl_cf_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cf_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"macf","cacf","mscf","fscf","oscf","nacfm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xCaM1","xMgM1","xFeM1","xNaM1","xMgM2","xFeM2","xAlM2","xSiM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"y","x","Q","c","n"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 11.;
    SS_ref_db.W[1] = 7.5;
    SS_ref_db.W[2] = 10.75;
    SS_ref_db.W[3] = 11.50;
    SS_ref_db.W[4] = 24.50;
    SS_ref_db.W[5] = 18.50;
    SS_ref_db.W[6] = 14.45;
    SS_ref_db.W[7] = 15.20;
    SS_ref_db.W[8] = 18.50;
    SS_ref_db.W[9] = 5.0;
    SS_ref_db.W[10] = 4.0;
    SS_ref_db.W[11] = 15.50;
    SS_ref_db.W[12] = 1.0;
    SS_ref_db.W[13] = 9.950;
    SS_ref_db.W[14] = 10.70;
    
    
    em_data macf_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"macf", 
    										"equilibrium"	);
    
    em_data cacf_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cacf", 
    										"equilibrium"	);
    
    em_data mscf_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mscf", 
    										"equilibrium"	);
    
    em_data fscf_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fscf", 
    										"equilibrium"	);
    
    em_data nacf_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"nacf", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= macf_eq.gb;
    SS_ref_db.gbase[1] 		= cacf_eq.gb;
    SS_ref_db.gbase[2] 		= mscf_eq.gb;
    SS_ref_db.gbase[3] 		= fscf_eq.gb;
    SS_ref_db.gbase[4] 		= 0.5*fscf_eq.gb + 0.5*mscf_eq.gb - 3.5;
    SS_ref_db.gbase[5] 		= nacf_eq.gb - 9.0;
    
    SS_ref_db.ElShearMod[0] 	= macf_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= cacf_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mscf_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= fscf_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*fscf_eq.ElShearMod + 0.5*mscf_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= nacf_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= macf_eq.C[i];
        SS_ref_db.Comp[1][i] 	= cacf_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mscf_eq.C[i];
        SS_ref_db.Comp[3][i] 	= fscf_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*fscf_eq.C[i] + 0.5*mscf_eq.C[i];
        SS_ref_db.Comp[5][i] 	= nacf_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -1.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	/* CaO: cacf (p[1]=x3, bare) - clean single pin x3("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* Na2O: nacfm (p[5]=x4, bare) - clean single pin x4("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
		SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_nal
*/
SS_ref G_SS_mtl_nal_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"nal_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"nanal","canal","manal","msnal","fsnal","o1nal","o2nal"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xCaM3","xMgM3","xFeM3","xNaM3","xMgM2","xFeM2","xMgM1","xFeM1","xAlM1","xSiM1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"y","x","Q1","Q2","c","n"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 14.20;
    SS_ref_db.W[1] = 20.20;
    SS_ref_db.W[2] = 20.20;
    SS_ref_db.W[3] = 21.20;
    SS_ref_db.W[4] = 15.40;
    SS_ref_db.W[5] = 23.40;
    SS_ref_db.W[6] = 11.;
    SS_ref_db.W[7] = 33.50;
    SS_ref_db.W[8] = 36.;
    SS_ref_db.W[9] = 30.20;
    SS_ref_db.W[10] = 38.20;
    SS_ref_db.W[11] = 22.50;
    SS_ref_db.W[12] = 32.20;
    SS_ref_db.W[13] = 26.50;
    SS_ref_db.W[14] = 34.50;
    SS_ref_db.W[15] = 15.;
    SS_ref_db.W[16] = 4.0;
    SS_ref_db.W[17] = 12.;
    SS_ref_db.W[18] = 11.;
    SS_ref_db.W[19] = 3.0;
    SS_ref_db.W[20] = 8.0;
    
    
    em_data nanal_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"nanal", 
    										"equilibrium"	);
    
    em_data canal_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"canal", 
    										"equilibrium"	);
    
    em_data manal_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"manal", 
    										"equilibrium"	);
    
    em_data msnal_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"msnal", 
    										"equilibrium"	);
    
    em_data fsnal_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fsnal", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= nanal_eq.gb;
    SS_ref_db.gbase[1] 		= canal_eq.gb;
    SS_ref_db.gbase[2] 		= manal_eq.gb;
    SS_ref_db.gbase[3] 		= msnal_eq.gb;
    SS_ref_db.gbase[4] 		= fsnal_eq.gb;
    SS_ref_db.gbase[5] 		= 1.0/6.0*fsnal_eq.gb + 0.833333333333333*msnal_eq.gb + 2.0;
    SS_ref_db.gbase[6] 		= 0.5*fsnal_eq.gb + 0.5*msnal_eq.gb + 6.5;
    
    SS_ref_db.ElShearMod[0] 	= nanal_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= canal_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= manal_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= msnal_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= fsnal_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 1.0/6.0*fsnal_eq.ElShearMod + 0.833333333333333*msnal_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*fsnal_eq.ElShearMod + 0.5*msnal_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= nanal_eq.C[i];
        SS_ref_db.Comp[1][i] 	= canal_eq.C[i];
        SS_ref_db.Comp[2][i] 	= manal_eq.C[i];
        SS_ref_db.Comp[3][i] 	= msnal_eq.C[i];
        SS_ref_db.Comp[4][i] 	= fsnal_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 1.0/6.0*fsnal_eq.C[i] + 0.833333333333333*msnal_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*fsnal_eq.C[i] + 0.5*msnal_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = -1.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;

	/* CaO: canal (p[1]=x4, bare) - clean single pin x4("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* Na2O: nanal (p[0]=x5, bare) - clean single pin x5("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;
		SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_aki
*/
SS_ref G_SS_mtl_aki_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"aki_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"aak","mak","fak"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xAlA","xMgA","xFeA","xAlB","xSiB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 8.0;
    SS_ref_db.W[1] = 6.0;
    SS_ref_db.W[2] = 4.0;
    
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data mak_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mak", 
    										"equilibrium"	);
    
    em_data fak_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fak", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= cor_eq.gb;
    SS_ref_db.gbase[1] 		= mak_eq.gb;
    SS_ref_db.gbase[2] 		= fak_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= cor_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= mak_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fak_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= cor_eq.C[i];
        SS_ref_db.Comp[1][i] 	= mak_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fak_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_ol
*/
SS_ref G_SS_mtl_ol_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ol_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"fo","fa"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"pfo","pfa"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 9.0;
    
    
    em_data fo_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fo", 
    										"equilibrium"	);
    
    em_data fa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fa", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= fo_eq.gb;
    SS_ref_db.gbase[1] 		= fa_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= fo_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fa_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= fo_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fa_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_wad
*/
SS_ref G_SS_mtl_wad_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"wad_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mwd","fwd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"pmwd","pfwd"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 13.;
    
    
    em_data mwd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mwd", 
    										"equilibrium"	);
    
    em_data fwd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fwd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mwd_eq.gb;
    SS_ref_db.gbase[1] 		= fwd_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mwd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fwd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mwd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fwd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_ring
*/
SS_ref G_SS_mtl_ring_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ring_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mrw","frw"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"pmrw","pfrw"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 4.0;
    
    
    em_data mrw_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mrw", 
    										"equilibrium"	);
    
    em_data frw_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"frw", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mrw_eq.gb;
    SS_ref_db.gbase[1] 		= frw_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mrw_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= frw_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mrw_eq.C[i];
        SS_ref_db.Comp[1][i] 	= frw_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_cpx
*/
SS_ref G_SS_mtl_cpx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cpx_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"di","cfs","cats","jd","cen","cfm"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xMgM2","xFeM2","xCaM2","xNaM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","o","n","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 20.;
    SS_ref_db.W[1] = 12.3 - 0.1*SS_ref_db.P;
    SS_ref_db.W[2] = 26.;
    SS_ref_db.W[3] = 29.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[4] = 18.;
    SS_ref_db.W[5] = 25.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[6] = 36.;
    SS_ref_db.W[7] = 7.0;
    SS_ref_db.W[8] = 4.0;
    SS_ref_db.W[9] = 6.0;
    SS_ref_db.W[10] = 45.7 - 0.29*SS_ref_db.P;
    SS_ref_db.W[11] = 27.0 - 0.1*SS_ref_db.P;
    SS_ref_db.W[12] = 40.;
    SS_ref_db.W[13] = 40.;
    SS_ref_db.W[14] = 4.0;
    
    SS_ref_db.v[0] = 1.2;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.9;
    SS_ref_db.v[3] = 1.2;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data cats_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= di_eq.gb;
    SS_ref_db.gbase[1] 		= 0.03*SS_ref_db.P - 0.003*SS_ref_db.T + fs_eq.gb + 3.8;
    SS_ref_db.gbase[2] 		= cats_eq.gb;
    SS_ref_db.gbase[3] 		= jd_eq.gb;
    SS_ref_db.gbase[4] 		= 0.048*SS_ref_db.P - 0.002*SS_ref_db.T + en_eq.gb + 3.5;
    SS_ref_db.gbase[5] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 3.0;
    
    SS_ref_db.ElShearMod[0] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= cats_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= di_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= cats_eq.C[i];
        SS_ref_db.Comp[3][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[4][i] 	= en_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	/* Na2O: jd (p[3]=x3, bare) - clean single pin x3("n") */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* CaO: di is the unpinnable baseline (p[0]=1-x1-x2-x3); cats (p[2]=x1, bare) is also
	   independently Ca-bearing but pinning x1 alone doesn't zero di - same entangled
	   baseline shape as every other cpx in this project series, penalty is correct. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_opx
*/
SS_ref G_SS_mtl_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","odi","mgts"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xCaM2","xMgM2","xFeM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 5.2;
    SS_ref_db.W[1] = 4.0;
    SS_ref_db.W[2] = 0.12*SS_ref_db.P + 32.2;
    SS_ref_db.W[3] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[4] = 4.0;
    SS_ref_db.W[5] = 24.;
    SS_ref_db.W[6] = 7.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[7] = 18.;
    SS_ref_db.W[8] = 2.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[9] = 75.4 - 0.94*SS_ref_db.P;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 1.2;
    SS_ref_db.v[4] = 1.0;
    
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data mgts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 6.0;
    SS_ref_db.gbase[3] 		= 0.005*SS_ref_db.P + 0.000211*SS_ref_db.T + di_eq.gb - 0.1;
    SS_ref_db.gbase[4] 		= mgts_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= mgts_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= di_eq.C[i];
        SS_ref_db.Comp[4][i] 	= mgts_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 2.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	/* CaO: odi (p[3]=x2, bare) - clean single pin x2("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mtl_hpx
*/
SS_ref G_SS_mtl_hpx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"hpx_H13");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","odi","hmts"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xCaM2","xMgM2","xFeM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    SS_ref_db.W[0] = 5.2;
    SS_ref_db.W[1] = 4.0;
    SS_ref_db.W[2] = 0.12*SS_ref_db.P + 32.2;
    SS_ref_db.W[3] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[4] = 4.0;
    SS_ref_db.W[5] = 24.;
    SS_ref_db.W[6] = 7.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[7] = 18.;
    SS_ref_db.W[8] = 2.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[9] = 75.4 - 0.94*SS_ref_db.P;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 1.2;
    SS_ref_db.v[4] = 1.0;
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
       
    em_data hen_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hen", 
    										"equilibrium"	);
    
    em_data hfs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hfs", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data mgts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= hen_eq.gb;
    SS_ref_db.gbase[1] 		= hfs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*hen_eq.gb + 0.5*hfs_eq.gb - 6.0;
    SS_ref_db.gbase[3] 		= di_eq.gb - 0.1 + 0.000211*SS_ref_db.T +  0.005*SS_ref_db.P;
    SS_ref_db.gbase[4] 		= 3.0*mgts_eq.gb + hen_eq.gb - en_eq.gb -1.0;
    
    SS_ref_db.ElShearMod[0] 	= hen_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= hfs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*hen_eq.ElShearMod + 0.5*hfs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 3.0*mgts_eq.ElShearMod + hen_eq.ElShearMod - en_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= hen_eq.C[i];
        SS_ref_db.Comp[1][i] 	= hfs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*hen_eq.C[i] + 0.5*hfs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= di_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 3.0*mgts_eq.C[i] + hen_eq.C[i] - en_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	/* CaO: odi (p[3]=x2, bare) - clean single pin x2("c") */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
		SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}

    return SS_ref_db;
}





/**************************************************************************************/
/**************************************************************************************/
/*   Metapelite ext DB (White et al., 2014; Green et al., 2016; Evans & Forst, 2021)  */
/**************************************************************************************/
/**************************************************************************************/
/**
   retrieve reference thermodynamic data for mp_liq
*/
SS_ref G_SS_mpe_liq_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"liq_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"q4L","abL","kspL","anL","slL","fo2L","fa2L","h2oL"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"q","fsp","na","an","ol","x","h2o"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"fac","pq","xab","xksp","pan","psil","pol","xFe","xMg","ph2o"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.0 - 0.4*SS_ref_db.P;
    SS_ref_db.W[1] = -0.5*SS_ref_db.P - 2.0;
    SS_ref_db.W[2] = 5.0;
    SS_ref_db.W[3] = 12.0;
    SS_ref_db.W[4] = 12.0 - 0.4*SS_ref_db.P;
    SS_ref_db.W[5] = 14.0;
    SS_ref_db.W[6] = 17.0 - 0.5*SS_ref_db.P;
    SS_ref_db.W[7] = 3.0*SS_ref_db.P - 6.0;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 12.0;
    SS_ref_db.W[10] = 10.0;
    SS_ref_db.W[11] = 2.0;
    SS_ref_db.W[12] = -0.3*SS_ref_db.P - 1.5;
    SS_ref_db.W[13] = -SS_ref_db.P;
    SS_ref_db.W[14] = 12.0;
    SS_ref_db.W[15] = 12.0;
    SS_ref_db.W[16] = 12.0;
    SS_ref_db.W[17] = 9.5 - 0.3*SS_ref_db.P;
    SS_ref_db.W[18] = 0.0;
    SS_ref_db.W[19] = 0.0;
    SS_ref_db.W[20] = 0.0;
    SS_ref_db.W[21] = 7.5 - 0.5*SS_ref_db.P;
    SS_ref_db.W[22] = 12.0;
    SS_ref_db.W[23] = 12.0;
    SS_ref_db.W[24] = 11.0;
    SS_ref_db.W[25] = 18.0;
    SS_ref_db.W[26] = 11.0- 0.5*SS_ref_db.P;
    SS_ref_db.W[27] = 12.0;
    
    
    em_data qL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"qL", 
    										"equilibrium"	);
    
    em_data abL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"abL", 
    										"equilibrium"	);
    
    em_data kspL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"kspL", 
    										"equilibrium"	);
    
    em_data anL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"anL", 
    										"equilibrium"	);
    
    em_data silL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"silL", 
    										"equilibrium"	);
    
    em_data foL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"foL", 
    										"equilibrium"	);
    
    em_data faL_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"faL", 
    										"equilibrium"	);
    
    em_data h2oL_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"h2oL", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 4.0*qL_eq.gb;
    SS_ref_db.gbase[1] 		= abL_eq.gb;
    SS_ref_db.gbase[2] 		= kspL_eq.gb;
    SS_ref_db.gbase[3] 		= anL_eq.gb;
    SS_ref_db.gbase[4] 		= 1.6*silL_eq.gb - 23.0;
    SS_ref_db.gbase[5] 		= 2.0*foL_eq.gb - 10.0;
    SS_ref_db.gbase[6] 		= -1.3*SS_ref_db.P + 2.0*faL_eq.gb - 9.0;
    SS_ref_db.gbase[7] 		= h2oL_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= 4.0*qL_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= abL_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= kspL_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= anL_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 1.6*silL_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 2.0*foL_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 2.0*faL_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= h2oL_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= 4.0*qL_eq.C[i];
        SS_ref_db.Comp[1][i] 	= abL_eq.C[i];
        SS_ref_db.Comp[2][i] 	= kspL_eq.C[i];
        SS_ref_db.Comp[3][i] 	= anL_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 1.6*silL_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 2.0*foL_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 2.0*faL_eq.C[i];
        SS_ref_db.Comp[7][i] 	= h2oL_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){
		SS_ref_db.z_em[7]          = 0.0;
		SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}

	/* pin: abL+kspL (Na2O/K2O). p[abL]=x1*x2, p[kspL]=x1*(1-x2) - x2 ("na") is the Na/(Na+K)
	   split within the total alkali-feldspar-liquid fraction x1 ("fsp"). x1 appears nowhere
	   else as a bare factor (only a safe additive term in slL's baseline), so when BOTH
	   Na2O=0 and K2O=0 it must be x1 that gets pinned (kills both regardless of x2) -
	   pinning only x2 in that combined case is the dueling-pin bug already caught once in
	   mb's liq (x2=0 from Na2O silently overwritten by x2=1 from K2O). When only ONE of the
	   two oxides is zero, x2 alone is still the clean, correct pin. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;      /* abL */
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;      /* kspL */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		/* pin: abL (Na2O) - forcing x2=0 leaves kspL=x1, abL=0 */
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		/* pin: kspL (K2O) - forcing x2=1 leaves abL=x1, kspL=0 */
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 1.0;
		SS_ref_db.bounds_ref[2][1] = 1.0;
	}
	/* pin: anL (CaO) - p[anL]=x3, single var, bare, clean (no entangled Ca-bearing partner
	   here, unlike mb's liq where wo1L/anoL needed a dual-pin). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_bi
*/
SS_ref G_SS_mpe_bi_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"bi_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"phl","annm","obi","east","tbi","fbi","mmbi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","y","f","t","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xMnM3","xFeM3","xFe3M3","xTiM3","xAlM3","xMgM12","xMnM12","xFeM12","xSiT","xAlT","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 12.0;
    SS_ref_db.W[1] = 4.0;
    SS_ref_db.W[2] = 10.0;
    SS_ref_db.W[3] = 30.0;
    SS_ref_db.W[4] = 8.0;
    SS_ref_db.W[5] = 9.0;
    SS_ref_db.W[6] = 8.0;
    SS_ref_db.W[7] = 15.0;
    SS_ref_db.W[8] = 32.0;
    SS_ref_db.W[9] = 13.6;
    SS_ref_db.W[10] = 6.3;
    SS_ref_db.W[11] = 7.0;
    SS_ref_db.W[12] = 24.0;
    SS_ref_db.W[13] = 5.6;
    SS_ref_db.W[14] = 8.1;
    SS_ref_db.W[15] = 40.0;
    SS_ref_db.W[16] = 1.0;
    SS_ref_db.W[17] = 13.0;
    SS_ref_db.W[18] = 40.0;
    SS_ref_db.W[19] = 30.0;
    SS_ref_db.W[20] = 11.6;
    
    
    em_data phl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"phl", 
    										"equilibrium"	);
    
    em_data ann_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ann", 
    										"equilibrium"	);
    
    em_data east_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"east", 
    										"equilibrium"	);
    
    em_data br_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"br", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data mnbi_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnbi", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= phl_eq.gb;
    SS_ref_db.gbase[1] 		= ann_eq.gb - 3.0;
    SS_ref_db.gbase[2] 		= 1.0/3.0*ann_eq.gb + 2.0/3.0*phl_eq.gb - 3.0;
    SS_ref_db.gbase[3] 		= east_eq.gb;
    SS_ref_db.gbase[4] 		= -br_eq.gb + phl_eq.gb + ru_eq.gb + 55.0;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb + east_eq.gb - 0.5*gr_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= mnbi_eq.gb - 7.89;
    
    SS_ref_db.ElShearMod[0] 	= phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ann_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 1.0/3.0*ann_eq.ElShearMod + 2.0/3.0*phl_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= east_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -br_eq.ElShearMod + phl_eq.ElShearMod + ru_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod + east_eq.ElShearMod - 0.5*gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= mnbi_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= phl_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ann_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 1.0/3.0*ann_eq.C[i] + 2.0/3.0*phl_eq.C[i];
        SS_ref_db.Comp[3][i] 	= east_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -br_eq.C[i] + phl_eq.C[i] + ru_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] + east_eq.C[i] - 0.5*gr_eq.C[i];
        SS_ref_db.Comp[6][i] 	= mnbi_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;

 	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}   

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}

 	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}   
	if (z_b.bulk_rock[z_b.FeO_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
		SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.z_em[5]          = 0.0;
		SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.bounds_ref[5][0] = 0.0;
		SS_ref_db.bounds_ref[5][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_cd
*/
SS_ref G_SS_mpe_cd_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"cd_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"crd","fcrd","hcrd","mncd"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","h"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeX","xMgX","xMnX","xH2OH","xvH"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 8.0;
    SS_ref_db.W[1] = 0.0;
    SS_ref_db.W[2] = 6.0;
    SS_ref_db.W[3] = 9.0;
    SS_ref_db.W[4] = 4.0;
    SS_ref_db.W[5] = 6.0;
    
    
    em_data crd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"crd", 
    										"equilibrium"	);
    
    em_data fcrd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcrd", 
    										"equilibrium"	);
    
    em_data hcrd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hcrd", 
    										"equilibrium"	);
    
    em_data mncrd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mncrd", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= crd_eq.gb;
    SS_ref_db.gbase[1] 		= fcrd_eq.gb;
    SS_ref_db.gbase[2] 		= hcrd_eq.gb;
    SS_ref_db.gbase[3] 		= mncrd_eq.gb - 4.21;
    
    SS_ref_db.ElShearMod[0] 	= crd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fcrd_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hcrd_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= mncrd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= crd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fcrd_eq.C[i];
        SS_ref_db.Comp[2][i] 	= hcrd_eq.C[i];
        SS_ref_db.Comp[3][i] 	= mncrd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.H2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
		SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_chl
*/
SS_ref G_SS_mpe_chl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"chl_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"clin","afchl","ames","daph","ochl1","ochl4","f3clin","mmchl"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","m","QAl","Q1","Q4"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xMnM1","xFeM1","xAlM1","xMgM23","xFeM23","xMgM4","xFeM4","xFe3M4","xAlM4","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 17.0;
    SS_ref_db.W[1] = 17.0;
    SS_ref_db.W[2] = 20.0;
    SS_ref_db.W[3] = 30.0;
    SS_ref_db.W[4] = 21.0;
    SS_ref_db.W[5] = 2.0;
    SS_ref_db.W[6] = 6.0;
    SS_ref_db.W[7] = 16.0;
    SS_ref_db.W[8] = 37.0;
    SS_ref_db.W[9] = 20.0;
    SS_ref_db.W[10] = 4.0;
    SS_ref_db.W[11] = 15.0;
    SS_ref_db.W[12] = 23.0;
    SS_ref_db.W[13] = 30.0;
    SS_ref_db.W[14] = 29.0;
    SS_ref_db.W[15] = 13.0;
    SS_ref_db.W[16] = 19.0;
    SS_ref_db.W[17] = 17.0;
    SS_ref_db.W[18] = 18.0;
    SS_ref_db.W[19] = 33.0;
    SS_ref_db.W[20] = 22.0;
    SS_ref_db.W[21] = 4.0;
    SS_ref_db.W[22] = 24.0;
    SS_ref_db.W[23] = 28.6;
    SS_ref_db.W[24] = 19.0;
    SS_ref_db.W[25] = 19.0;
    SS_ref_db.W[26] = 22.0;
    SS_ref_db.W[27] = 8.0;
    
    
    em_data clin_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"clin", 
    										"equilibrium"	);
    
    em_data afchl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"afchl", 
    										"equilibrium"	);
    
    em_data ames_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ames", 
    										"equilibrium"	);
    
    em_data daph_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"daph", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data mnchl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnchl", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= clin_eq.gb;
    SS_ref_db.gbase[1] 		= afchl_eq.gb;
    SS_ref_db.gbase[2] 		= ames_eq.gb;
    SS_ref_db.gbase[3] 		= daph_eq.gb;
    SS_ref_db.gbase[4] 		= afchl_eq.gb - clin_eq.gb + daph_eq.gb + 3.0;
    SS_ref_db.gbase[5] 		= afchl_eq.gb - 0.2*clin_eq.gb + 0.2*daph_eq.gb + 2.4;
    SS_ref_db.gbase[6] 		= 0.5*andr_eq.gb + clin_eq.gb - 0.5*gr_eq.gb + 2.0;
    SS_ref_db.gbase[7] 		= mnchl_eq.gb - 5.67;
    
    SS_ref_db.ElShearMod[0] 	= clin_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= afchl_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= ames_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= afchl_eq.ElShearMod - clin_eq.ElShearMod + daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= afchl_eq.ElShearMod - 0.2*clin_eq.ElShearMod + 0.2*daph_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*andr_eq.ElShearMod + clin_eq.ElShearMod - 0.5*gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= mnchl_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= clin_eq.C[i];
        SS_ref_db.Comp[1][i] 	= afchl_eq.C[i];
        SS_ref_db.Comp[2][i] 	= ames_eq.C[i];
        SS_ref_db.Comp[3][i] 	= daph_eq.C[i];
        SS_ref_db.Comp[4][i] 	= afchl_eq.C[i] - clin_eq.C[i] + daph_eq.C[i];
        SS_ref_db.Comp[5][i] 	= afchl_eq.C[i] - 0.2*clin_eq.C[i] + 0.2*daph_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*andr_eq.C[i] + clin_eq.C[i] - 0.5*gr_eq.C[i];
        SS_ref_db.Comp[7][i] 	= mnchl_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = -1.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = -1.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = -1.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[7]          = 0.0;
        SS_ref_db.d_em[7]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
    /* this lists the index of the order variables */
    // SS_ref_db.orderVar      = 1;
    // SS_ref_db.idOrderVar[3] = -1.0;
    // SS_ref_db.idOrderVar[4] = -1.0;   
    // SS_ref_db.idOrderVar[5] = -1.0;
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_ctd
*/
SS_ref G_SS_mpe_ctd_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ctd_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mctd","fctd","mnct","ctdo"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","f"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xAlM1A","xFe3M1A","xFeM1B","xMgM1B","xMnM1B"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 4.0;
    SS_ref_db.W[1] = 3.0;
    SS_ref_db.W[2] = 1.0;
    SS_ref_db.W[3] = 3.0;
    SS_ref_db.W[4] = 5.0;
    SS_ref_db.W[5] = 4.0;
    
    
    em_data mctd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mctd", 
    										"equilibrium"	);
    
    em_data fctd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fctd", 
    										"equilibrium"	);
    
    em_data mnctd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnctd", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mctd_eq.gb;
    SS_ref_db.gbase[1] 		= fctd_eq.gb;
    SS_ref_db.gbase[2] 		= mnctd_eq.gb + 0.66;
    SS_ref_db.gbase[3] 		= 0.25*andr_eq.gb - 0.25*gr_eq.gb + mctd_eq.gb + 13.5;
    
    SS_ref_db.ElShearMod[0] 	= mctd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fctd_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mnctd_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.25*andr_eq.ElShearMod - 0.25*gr_eq.ElShearMod + mctd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mctd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fctd_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mnctd_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.25*andr_eq.C[i] - 0.25*gr_eq.C[i] + mctd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_ep
*/
SS_ref G_SS_mpe_ep_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ep_H11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"cz","ep","fep"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"f","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeM1","xAlM1","xFeM3","xAlM3"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 1.0;
    SS_ref_db.W[1] = 3.0;
    SS_ref_db.W[2] = 1.0;
    
    
    em_data cz_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cz", 
    										"equilibrium"	);
    
    em_data ep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ep", 
    										"equilibrium"	);
    
    em_data fep_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fep", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= cz_eq.gb;
    SS_ref_db.gbase[1] 		= ep_eq.gb;
    SS_ref_db.gbase[2] 		= fep_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= cz_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ep_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fep_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= cz_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ep_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fep_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = -0.5+eps;  SS_ref_db.bounds_ref[1][1] = 0.5-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
	}
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_g
*/
SS_ref G_SS_mpe_g_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"g_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"py","alm","spss","gr","kho"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","z","m","f"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgX","xFeX","xMnX","xCaX","xAlY","xFe3Y"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 2.5;
    SS_ref_db.W[1] = 2.0;
    SS_ref_db.W[2] = 31.0;
    SS_ref_db.W[3] = 5.4;
    SS_ref_db.W[4] = 2.0;
    SS_ref_db.W[5] = 5.0;
    SS_ref_db.W[6] = 22.6;
    SS_ref_db.W[7] = 0.0;
    SS_ref_db.W[8] = 29.4;
    SS_ref_db.W[9] = -15.3;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 2.7;
    SS_ref_db.v[4] = 1.0;
    
    
    em_data py_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"py", 
    										"equilibrium"	);
    
    em_data alm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"alm", 
    										"equilibrium"	);
    
    em_data spss_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"spss", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(	research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= py_eq.gb;
    SS_ref_db.gbase[1] 		= alm_eq.gb;
    SS_ref_db.gbase[2] 		= spss_eq.gb;
    SS_ref_db.gbase[3] 		= gr_eq.gb;
    SS_ref_db.gbase[4] 		= andr_eq.gb - gr_eq.gb + py_eq.gb + 27.0;
    
    SS_ref_db.ElShearMod[0] 	= py_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= alm_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= spss_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= andr_eq.ElShearMod - gr_eq.ElShearMod + py_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= py_eq.C[i];
        SS_ref_db.Comp[1][i] 	= alm_eq.C[i];
        SS_ref_db.Comp[2][i] 	= spss_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gr_eq.C[i];
        SS_ref_db.Comp[4][i] 	= andr_eq.C[i] - gr_eq.C[i] + py_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}

	if (z_b.bulk_rock[z_b.MnO_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}

	/* pin: gr (CaO) - p[gr]=x1, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mb_ilm
*/
SS_ref G_SS_mpe_ilm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilm_W00");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","dhem"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFe2A","xTiA","xFe3A","xFe2B","xTiB","xFe3B"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 15.6;
    SS_ref_db.W[1] = 26.6;
    SS_ref_db.W[2] = 11.0;
    
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"disordered"	);
    
    SS_ref_db.gbase[0] 		= 0.009426*SS_ref_db.T + ilm_di.gb - 13.6075;
    SS_ref_db.gbase[1] 		= -0.0021*SS_ref_db.T + ilm_di.gb + 1.9928;
    SS_ref_db.gbase[2] 		= hem_di.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_di.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_di.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = -1.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 		//TiO2
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;

		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[1] = -1.0;


    return SS_ref_db;
}


/**
   retrieve reference thermodynamic data for mp_ilmm
*/
SS_ref G_SS_mpe_ilmm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ilmmn_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"oilm","dilm","dhem","geik","pnt"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"i","g","m","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xFeA","xTiA","xMgA","xMnA","xFe3A","xFeB","xTiB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 15.6;
    SS_ref_db.W[1] = 26.6;
    SS_ref_db.W[2] = 4.0;
    SS_ref_db.W[3] = 2.0;
    SS_ref_db.W[4] = 11.0;
    SS_ref_db.W[5] = 4.0;
    SS_ref_db.W[6] = 2.0;
    SS_ref_db.W[7] = 36.0;
    SS_ref_db.W[8] = 25.0;
    SS_ref_db.W[9] = 4.0;
    
    
    em_data ilm_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ilm", 
    										"disordered"	);
    
    em_data hem_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hem", 
    										"disordered"	);
    
    em_data geik_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"geik", 
    										"equilibrium"	);
    
    em_data pnt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pnt", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 0.009426*SS_ref_db.T + ilm_di.gb - 13.6075;
    SS_ref_db.gbase[1] 		= -0.0021*SS_ref_db.T + ilm_di.gb + 1.9928;
    SS_ref_db.gbase[2] 		= hem_di.gb;
    SS_ref_db.gbase[3] 		= geik_eq.gb;
    SS_ref_db.gbase[4] 		= pnt_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ilm_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hem_di.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= geik_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= pnt_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[1][i] 	= ilm_di.C[i];
        SS_ref_db.Comp[2][i] 	= hem_di.C[i];
        SS_ref_db.Comp[3][i] 	= geik_eq.C[i];
        SS_ref_db.Comp[4][i] 	= pnt_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;


	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0; 
		SS_ref_db.bounds_ref[0][1] = 1.0;	
	}

	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[3] = -1.0;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_ma
*/
SS_ref G_SS_mpe_ma_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"ma_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mut","celt","fcelt","pat","ma","fmu"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","n","c"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xKA","xNaA","xCaA","xMgM2A","xFeM2A","xAlM2A","xAlM2B","xFe3M2B","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 0.2*SS_ref_db.P;
    SS_ref_db.W[1] = 0.2*SS_ref_db.P;
    SS_ref_db.W[2] = 0.353*SS_ref_db.P + 0.0034*SS_ref_db.T + 10.12;
    SS_ref_db.W[3] = 34.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[7] = 50.0;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[10] = 50.0;
    SS_ref_db.W[11] = 0.0;
    SS_ref_db.W[12] = 18.0;
    SS_ref_db.W[13] = 30.0;
    SS_ref_db.W[14] = 35.0;
    
    SS_ref_db.v[0] = 0.63;
    SS_ref_db.v[1] = 0.63;
    SS_ref_db.v[2] = 0.63;
    SS_ref_db.v[3] = 0.37;
    SS_ref_db.v[4] = 0.63;
    SS_ref_db.v[5] = 0.63;
    
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data cel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cel", 
    										"equilibrium"	);
    
    em_data fcel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcel", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data ma_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ma", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mu_eq.gb + 1.0;
    SS_ref_db.gbase[1] 		= cel_eq.gb + 5.0;
    SS_ref_db.gbase[2] 		= fcel_eq.gb + 5.0;
    SS_ref_db.gbase[3] 		= pa_eq.gb + 4.0;
    SS_ref_db.gbase[4] 		= ma_eq.gb;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mu_eq.gb + 25.0;
    
    SS_ref_db.ElShearMod[0] 	= mu_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= cel_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fcel_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= pa_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= ma_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mu_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mu_eq.C[i];
        SS_ref_db.Comp[1][i] 	= cel_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fcel_eq.C[i];
        SS_ref_db.Comp[3][i] 	= pa_eq.C[i];
        SS_ref_db.Comp[4][i] 	= ma_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mu_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* pin: pat (Na2O) - p[pat]=x3, single var, bare, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* pin: ma (CaO, margarite endmember) - p[ma]=x4, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* penalty: mut/cel/fcel (K2O) - all carry K on the interlayer site; mut (baseline) is
	   unpinnable, cel/fcel entangled via product x0*x1 - loop over every endmember rather
	   than hand-picking indices (pat/ma naturally carry Comp[][K2O_id]=0). */
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		double k_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += k_penalty_coeff * SS_ref_db.Comp[i][z_b.K2O_id];
		}
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_mt
*/
SS_ref G_SS_mpe_mt_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mt_W00");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"imt","dmt","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xTiM","xFe3M","xFeM","xFe3T","xFeT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 2.4;
    SS_ref_db.W[1] = 1.0;
    SS_ref_db.W[2] = -5.0;
    
    
    em_data mt_di 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"disordered"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= 0.003166*SS_ref_db.T + mt_di.gb - 1.8595;
    SS_ref_db.gbase[1] 		= -0.001184*SS_ref_db.T + mt_di.gb + 1.3305;
    SS_ref_db.gbase[2] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mt_di.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= mt_di.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mt_di.C[i];
        SS_ref_db.Comp[1][i] 	= mt_di.C[i];
        SS_ref_db.Comp[2][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0; 
		SS_ref_db.bounds_ref[0][1] = 1.0;	
	}

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_mu
*/
SS_ref G_SS_mpe_mu_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"mu_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mut","cel","fcel","pat","ma","fmu"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","n","c"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xKA","xNaA","xCaA","xMgM2A","xFeM2A","xAlM2A","xAlM2B","xFe3M2B","xSiT1","xAlT1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 0.2*SS_ref_db.P;
    SS_ref_db.W[1] = 0.2*SS_ref_db.P;
    SS_ref_db.W[2] = 0.353*SS_ref_db.P + 0.0034*SS_ref_db.T + 10.12;
    SS_ref_db.W[3] = 35.0;
    SS_ref_db.W[4] = 0.0;
    SS_ref_db.W[5] = 0.0;
    SS_ref_db.W[6] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[7] = 50.0;
    SS_ref_db.W[8] = 0.0;
    SS_ref_db.W[9] = 0.25*SS_ref_db.P + 45.0;
    SS_ref_db.W[10] = 50.0;
    SS_ref_db.W[11] = 0.0;
    SS_ref_db.W[12] = 15.0;
    SS_ref_db.W[13] = 30.0;
    SS_ref_db.W[14] = 35.0;
    
    SS_ref_db.v[0] = 0.63;
    SS_ref_db.v[1] = 0.63;
    SS_ref_db.v[2] = 0.63;
    SS_ref_db.v[3] = 0.37;
    SS_ref_db.v[4] = 0.63;
    SS_ref_db.v[5] = 0.63;
    
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data cel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cel", 
    										"equilibrium"	);
    
    em_data fcel_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcel", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data ma_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ma", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mu_eq.gb;
    SS_ref_db.gbase[1] 		= cel_eq.gb;
    SS_ref_db.gbase[2] 		= fcel_eq.gb;
    SS_ref_db.gbase[3] 		= pa_eq.gb;
    SS_ref_db.gbase[4] 		= ma_eq.gb + 5.0;
    SS_ref_db.gbase[5] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mu_eq.gb + 25.0;
    
    SS_ref_db.ElShearMod[0] 	= mu_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= cel_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fcel_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= pa_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= ma_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mu_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mu_eq.C[i];
        SS_ref_db.Comp[1][i] 	= cel_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fcel_eq.C[i];
        SS_ref_db.Comp[3][i] 	= pa_eq.C[i];
        SS_ref_db.Comp[4][i] 	= ma_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mu_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* pin: pat (Na2O) - p[pat]=x3, single var, bare, clean */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	/* pin: ma (CaO, margarite endmember) - p[ma]=x4, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* penalty: mut/cel/fcel (K2O) - all carry K on the interlayer site; mut (baseline) is
	   unpinnable, cel/fcel entangled via product x0*x1 - loop over every endmember rather
	   than hand-picking indices (pat/ma naturally carry Comp[][K2O_id]=0). */
	if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		double k_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += k_penalty_coeff * SS_ref_db.Comp[i][z_b.K2O_id];
		}
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_opx
*/
SS_ref G_SS_mpe_opx_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"opx_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"en","fs","fm","mgts","fopx","mnopx","odi"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","y","f","c","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xMnM1","xFe3M1","xAlM1","xMgM2","xFeM2","xMnM2","xCaM2","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 7.0;
    SS_ref_db.W[1] = 4.0;
    SS_ref_db.W[2] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[3] = 11.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[4] = 5.0;
    SS_ref_db.W[5] = 0.12*SS_ref_db.P + 32.2;
    SS_ref_db.W[6] = 4.0;
    SS_ref_db.W[7] = 13.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[8] = 11.6 - 0.15*SS_ref_db.P;
    SS_ref_db.W[9] = 4.2;
    SS_ref_db.W[10] = 0.084*SS_ref_db.P + 25.54;
    SS_ref_db.W[11] = 17.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[12] = 15.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[13] = 5.1;
    SS_ref_db.W[14] = 0.084*SS_ref_db.P + 22.54;
    SS_ref_db.W[15] = 1.0;
    SS_ref_db.W[16] = 12.0 - 0.15*SS_ref_db.P;
    SS_ref_db.W[17] = 75.4 - 0.94*SS_ref_db.P;
    SS_ref_db.W[18] = 10.6 - 0.15*SS_ref_db.P;
    SS_ref_db.W[19] = 73.4 - 0.94*SS_ref_db.P;
    SS_ref_db.W[20] = 0.084*SS_ref_db.P + 24.54;
    
    SS_ref_db.v[0] = 1.0;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;
    SS_ref_db.v[3] = 1.0;
    SS_ref_db.v[4] = 1.0;
    SS_ref_db.v[5] = 1.0;
    SS_ref_db.v[6] = 1.2;
    
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data mgts_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mgts", 
    										"equilibrium"	);
    
    em_data andr_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data pxmn_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pxmn", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= en_eq.gb;
    SS_ref_db.gbase[1] 		= fs_eq.gb;
    SS_ref_db.gbase[2] 		= 0.5*en_eq.gb + 0.5*fs_eq.gb - 6.6;
    SS_ref_db.gbase[3] 		= mgts_eq.gb;
    SS_ref_db.gbase[4] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + mgts_eq.gb + 2.0;
    SS_ref_db.gbase[5] 		= 2.0*pxmn_eq.gb + 6.68;
    SS_ref_db.gbase[6] 		= 0.005*SS_ref_db.P + 0.000211*SS_ref_db.T + di_eq.gb - 0.1;
    
    SS_ref_db.ElShearMod[0] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + mgts_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 2.0*pxmn_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= di_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= en_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= mgts_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + mgts_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 2.0*pxmn_eq.C[i];
        SS_ref_db.Comp[6][i] 	= di_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 2.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    
	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}
 	if (z_b.bulk_rock[z_b.MnO_id] == 0.){
		SS_ref_db.z_em[5]          = 0.0;
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}
	/* pin: odi (CaO) - p[odi]=x4, single var, bare, clean */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_fsp
*/
SS_ref G_SS_mpe_fsp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fsp_H22");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"ab","an","san"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xKA","xAlTB","xSiTB"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = -0.04*SS_ref_db.P - 0.00935*SS_ref_db.T + 14.6;
    SS_ref_db.W[1] = 0.338*SS_ref_db.P - 0.00957*SS_ref_db.T + 24.1;
    SS_ref_db.W[2] = 48.5 - 0.13*SS_ref_db.P;
    
    SS_ref_db.v[0] = 0.674;
    SS_ref_db.v[1] = 0.55;
    SS_ref_db.v[2] = 1.0;
    
    
    em_data ab_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab", 
    										"equilibrium"	);
    
    em_data an_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an", 
    										"equilibrium"	);
    
    em_data san_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb;
    SS_ref_db.gbase[2] 		= san_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	/* an=p[1]=x0 (CaO), san=p[2]=x1 (K2O), ab=p[0]=1-x0-x1 (Na2O, baseline - no bare pin).
	   A soft penalty alone cannot force the ab baseline exactly to 0 (NLopt just
	   settles at a small nonzero residual) - it only works combined with a bound
	   that clamps the OTHER variable to the opposite extreme (1), making x0+x1=1
	   exact. CaO=Na2O=0 forces x0=0 (an) AND x1=1 (san pure); K2O=Na2O=0 forces
	   x1=0 (san) AND x0=1 (an pure). All-three-zero has no valid corner at all
	   (p[0]+p[1]+p[2]=1 always) - handled as a whole-phase disable in the dispatch
	   table. Only CaO!=0 && K2O!=0 && Na2O==0 has no exact pin available (x0+x1=1
	   is a linear constraint, not a box constraint) - kept on the soft penalty
	   (documented residual-leak limitation). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;
		SS_ref_db.bounds_ref[1][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	else {
		/* pin: an (CaO) - p[an]=x0, single var, clean */
		if (z_b.bulk_rock[z_b.CaO_id] == 0.){
			SS_ref_db.z_em[1]          = 0.0;
			SS_ref_db.d_em[1]          = 1.0;
			SS_ref_db.bounds_ref[0][0] = 0.0;
			SS_ref_db.bounds_ref[0][1] = 0.0;
		}
		/* pin: san (K2O) - p[san]=x1, single var, clean */
		if (z_b.bulk_rock[z_b.K2O_id] == 0.){
			SS_ref_db.z_em[2]          = 0.0;
			SS_ref_db.d_em[2]          = 1.0;
			SS_ref_db.bounds_ref[1][0] = 0.0;
			SS_ref_db.bounds_ref[1][1] = 0.0;
		}
		/* penalty: ab (Na2O, baseline, unpinnable in this branch) - p[ab]=1-x0-x1 */
		if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
			double na_penalty_coeff = 1.0e6;
			for (i = 0; i < n_em; i++){
				SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
			}
		}
	}

    return SS_ref_db;
}

/**
    retrieve reference thermodynamic data for mpe_plc (ternary plagioclase,
    Baldwin et al. 2005) - same ab/an/san endmembers as fsp_H22, different
    (single A-site) mixing model, margules, and size parameters, plus a DQF
    correction on "an" (+7.03 - 0.00466*T kJ, from the source a-x file's
    "DQF 7.03 -0.00466 0" line on the "an" ideal-activity entry).
*/
SS_ref G_SS_mpe_plc_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"plc_B05");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"ab","an","san"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"ca","k"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaA","xCaA","xKA"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };

    /* w(aban), w(sanab), w(sanan) in the source a-x file, same W[] pair ordering
       convention as fsp_H22 (W[0]=ab-an, W[1]=ab-san, W[2]=an-san) */
    SS_ref_db.W[0] = 3.1;
    SS_ref_db.W[1] = 25.1 + 0.338*SS_ref_db.P - 0.0108*SS_ref_db.T;
    SS_ref_db.W[2] = 40.0;

    SS_ref_db.v[0] = 0.643;
    SS_ref_db.v[1] = 1.0;
    SS_ref_db.v[2] = 1.0;


    em_data ab_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab",
    										"equilibrium"	);

    em_data an_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"an",
    										"equilibrium"	);

    em_data san_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"san",
    										"equilibrium"	);

    SS_ref_db.gbase[0] 		= ab_eq.gb;
    SS_ref_db.gbase[1] 		= an_eq.gb + (7.03 - 0.00466*SS_ref_db.T);
    SS_ref_db.gbase[2] 		= san_eq.gb;

    SS_ref_db.ElShearMod[0] 	= ab_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= an_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= san_eq.ElShearMod;

    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= ab_eq.C[i];
        SS_ref_db.Comp[1][i] 	= an_eq.C[i];
        SS_ref_db.Comp[2][i] 	= san_eq.C[i];
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };

    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	/* an=p[1]=x0 (CaO), san=p[2]=x1 (K2O), ab=p[0]=1-x0-x1 (Na2O, baseline - no bare pin).
	   Same combined-pin derivation as fsp_H22 (identical ab/an/san endmember shape) - see
	   G_SS_mpe_fsp_function for the full reasoning. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;
		SS_ref_db.bounds_ref[1][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0. && z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0;
		SS_ref_db.bounds_ref[0][1] = 1.0;
	}
	else {
		/* pin: an (CaO) - p[an]=x0, single var, clean */
		if (z_b.bulk_rock[z_b.CaO_id] == 0.){
			SS_ref_db.z_em[1]          = 0.0;
			SS_ref_db.d_em[1]          = 1.0;
			SS_ref_db.bounds_ref[0][0] = 0.0;
			SS_ref_db.bounds_ref[0][1] = 0.0;
		}
		/* pin: san (K2O) - p[san]=x1, single var, clean */
		if (z_b.bulk_rock[z_b.K2O_id] == 0.){
			SS_ref_db.z_em[2]          = 0.0;
			SS_ref_db.d_em[2]          = 1.0;
			SS_ref_db.bounds_ref[1][0] = 0.0;
			SS_ref_db.bounds_ref[1][1] = 0.0;
		}
		/* penalty: ab (Na2O, baseline, unpinnable in this branch) - p[ab]=1-x0-x1 */
		if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
			double na_penalty_coeff = 1.0e6;
			for (i = 0; i < n_em; i++){
				SS_ref_db.ox_penalty[i] += na_penalty_coeff * SS_ref_db.Comp[i][z_b.Na2O_id];
			}
		}
	}

    return SS_ref_db;
}

SS_ref G_SS_mpe_scp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"scp_K04");
    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"me","coma","mizz"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xNaM","xCaM","xAlT2a","xSiT2a","xAlT2b","xSiT2b"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };

    SS_ref_db.W[0] = 20.0;
    SS_ref_db.W[1] = 20.0;
    SS_ref_db.W[2] = 30.0;

    em_data me_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"me",
    										"equilibrium"	);

    em_data ab_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ab",
    										"equilibrium"	);

    em_data cc_eq 		= get_em_data(		research_group, EM_dataset,
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cc",
    										"equilibrium"	);

    SS_ref_db.gbase[0] 		= me_eq.gb;
    SS_ref_db.gbase[1] 		= 3.0*ab_eq.gb + cc_eq.gb + 25.0;
    SS_ref_db.gbase[2] 		= 2.0/3.0*SS_ref_db.gbase[0] + 1.0/3.0*SS_ref_db.gbase[1] - 29.0;

    SS_ref_db.ElShearMod[0] 	= me_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= 3.0*ab_eq.ElShearMod + cc_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= 2.0/3.0*SS_ref_db.ElShearMod[0] + 1.0/3.0*SS_ref_db.ElShearMod[1];

    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= me_eq.C[i];
        SS_ref_db.Comp[1][i] 	= 3.0*ab_eq.C[i] + cc_eq.C[i];
        SS_ref_db.Comp[2][i] 	= 2.0/3.0*SS_ref_db.Comp[0][i] + 1.0/3.0*SS_ref_db.Comp[1][i];
    }

    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };

    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0;
		SS_ref_db.bounds_ref[0][1] = 0.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;
		SS_ref_db.bounds_ref[1][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_sa
*/
SS_ref G_SS_mpe_sa_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"sa_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"spr4","spr5","fspm","spro","ospr"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","f","Q"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgM3","xFeM3","xFe3M3","xAlM3","xMgM456","xFeM456","xSiT","xAlT"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 10. - 0.02*SS_ref_db.P;
    SS_ref_db.W[1] = 16.;
    SS_ref_db.W[2] = 12.;
    SS_ref_db.W[3] = 8. - 0.02*SS_ref_db.P;
    SS_ref_db.W[4] = 19. - 0.02*SS_ref_db.P;
    SS_ref_db.W[5] = 22. - 0.02*SS_ref_db.P;
    SS_ref_db.W[6] = 1.;
    SS_ref_db.W[7] = 4.;
    SS_ref_db.W[8] = 17.6 - 0.02*SS_ref_db.P;
    SS_ref_db.W[9] = 20. - 0.02*SS_ref_db.P;
    
    
    em_data spr4_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"spr4", 
    										"equilibrium"	);
    
    em_data spr5_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"spr5", 
    										"equilibrium"	);
    
    em_data fspr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fspr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= spr4_eq.gb;
    SS_ref_db.gbase[1] 		= spr5_eq.gb;
    SS_ref_db.gbase[2] 		= fspr_eq.gb - 2.0;
    SS_ref_db.gbase[3] 		= 0.75*fspr_eq.gb + 0.25*spr4_eq.gb - 3.5;
    SS_ref_db.gbase[4] 		= 0.5*andr_eq.gb - 0.5*gr_eq.gb + spr5_eq.gb - 16.0;
    
    SS_ref_db.ElShearMod[0] 	= spr4_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= spr5_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fspr_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= 0.75*fspr_eq.ElShearMod + 0.25*spr4_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*andr_eq.ElShearMod - 0.5*gr_eq.ElShearMod + spr5_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= spr4_eq.C[i];
        SS_ref_db.Comp[1][i] 	= spr5_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fspr_eq.C[i];
        SS_ref_db.Comp[3][i] 	= 0.75*fspr_eq.C[i] + 0.25*spr4_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*andr_eq.C[i] - 0.5*gr_eq.C[i] + spr5_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -1.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_sp
*/
SS_ref G_SS_mpe_sp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"sp_W02");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"herc","sp","mt","usp"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xAl","xFe3","xTi","xMg","xFe2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 0.0;
    SS_ref_db.W[1] = 18.5;
    SS_ref_db.W[2] = 27.0;
    SS_ref_db.W[3] = 40.0;
    SS_ref_db.W[4] = 30.0;
    SS_ref_db.W[5] = 0.0;
    
    
    em_data herc_eq 	= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"herc", 
    										"equilibrium"	);
    
    em_data sp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sp", 
    										"equilibrium"	);
    
    em_data mt_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mt", 
    										"equilibrium"	);
    
    em_data usp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"usp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= herc_eq.gb;
    SS_ref_db.gbase[1] 		= sp_eq.gb;
    SS_ref_db.gbase[2] 		= mt_eq.gb;
    SS_ref_db.gbase[3] 		= usp_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= herc_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= sp_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mt_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= usp_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= herc_eq.C[i];
        SS_ref_db.Comp[1][i] 	= sp_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mt_eq.C[i];
        SS_ref_db.Comp[3][i] 	= usp_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}

	// if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
	// 	SS_ref_db.z_em[2]          = 0.0;
    //     SS_ref_db.d_em[2]          = 1.0;
	// 	SS_ref_db.bounds_ref[1][0] = 0.0; 
	// 	SS_ref_db.bounds_ref[1][1] = 0.0;	
	// }
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mp_st
*/
SS_ref G_SS_mpe_st_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"st_W14");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"mstm","fst","mnstm","msto","mstt"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","m","f","t"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    char   *SF_tmp[] 		= {"xMgX","xFeX","xMnX","xAlY","xFe3Y","xTiY","xvY"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    
    SS_ref_db.W[0] = 16.;
    SS_ref_db.W[1] = 12.;
    SS_ref_db.W[2] = 2.;
    SS_ref_db.W[3] = 20.;
    SS_ref_db.W[4] = 8.;
    SS_ref_db.W[5] = 18.;
    SS_ref_db.W[6] = 36.;
    SS_ref_db.W[7] = 14.;
    SS_ref_db.W[8] = 32.;
    SS_ref_db.W[9] = 30.;
    
    
    em_data mst_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mst", 
    										"equilibrium"	);
    
    em_data fst_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fst", 
    										"equilibrium"	);
    
    em_data mnst_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mnst", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data cor_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cor", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mst_eq.gb - 8.0;
    SS_ref_db.gbase[1] 		= fst_eq.gb;
    SS_ref_db.gbase[2] 		= mnst_eq.gb - 0.19;
    SS_ref_db.gbase[3] 		= andr_eq.gb - gr_eq.gb + mst_eq.gb + 9.0;
    SS_ref_db.gbase[4] 		= -cor_eq.gb + mst_eq.gb + 1.5*ru_eq.gb + 13.0;
    
    SS_ref_db.ElShearMod[0] 	= mst_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fst_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mnst_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= andr_eq.ElShearMod - gr_eq.ElShearMod + mst_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= -cor_eq.ElShearMod + mst_eq.ElShearMod + 1.5*ru_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mst_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fst_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mnst_eq.C[i];
        SS_ref_db.Comp[3][i] 	= andr_eq.C[i] - gr_eq.C[i] + mst_eq.C[i];
        SS_ref_db.Comp[4][i] 	= -cor_eq.C[i] + mst_eq.C[i] + 1.5*ru_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

  	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 					
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0; 
		SS_ref_db.bounds_ref[3][1] = 0.0;	
	}  
  	if (z_b.bulk_rock[z_b.O_id] == 0.){ 					
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	
	}  
	if (z_b.bulk_rock[z_b.MnO_id] == 0.){ 					
		SS_ref_db.z_em[2]          = 0.0;
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0; 
		SS_ref_db.bounds_ref[1][1] = 0.0;	
	}
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mpe_fl
*/
SS_ref G_SS_mpe_fl_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"fl_H03");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"H2O","CO2"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xH2O","xCO2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    em_data H2O_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"H2O", 
    										"equilibrium"	);
    
    em_data CO2_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"CO2", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= H2O_eq.gb;
    SS_ref_db.gbase[1] 		= CO2_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= H2O_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= CO2_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= H2O_eq.C[i];
        SS_ref_db.Comp[1][i] 	= CO2_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    

  	if (z_b.bulk_rock[z_b.H2O_id] == 0.){ 	// no H2O				
		SS_ref_db.z_em[0]          = 0.0;
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 1.0; 
		SS_ref_db.bounds_ref[0][1] = 1.0;	
	}  
  	if (z_b.bulk_rock[z_b.CO2_id] == 0.){ 	// no CO2				
		SS_ref_db.z_em[1]          = 0.0;
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[0][0] = 0.0; 
		SS_ref_db.bounds_ref[0][1] = 0.0;	
	}  

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mpe_occm
*/
SS_ref G_SS_mpe_occm_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"occm_F11");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"cc","odo","mag","sid","oank"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","j","q","v"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xCaM1","xMgM1","xFeM1","xCaM2a","xMgM2a","xFeM2a","xCaM2b","xMgM2b","xFeM2b"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 11.2;
    SS_ref_db.W[1] = 28.0;
    SS_ref_db.W[2] = 20.5030000000000;
    SS_ref_db.W[3] = 12.73 - 0.01*SS_ref_db.T;
    SS_ref_db.W[4] = 14.0;
    SS_ref_db.W[5] = 51.19 - 0.03*SS_ref_db.T;
    SS_ref_db.W[6] = -5.00;
    SS_ref_db.W[7] = 10.0;
    SS_ref_db.W[8] = 30.0;
    SS_ref_db.W[9] = 73.65 - 0.05*SS_ref_db.T;
    
    SS_ref_db.v[0] = 0.000929*SS_ref_db.T + 0.25;
    SS_ref_db.v[1] = 0.950;
    SS_ref_db.v[2] = 1.00;
    SS_ref_db.v[3] = 0.000666*SS_ref_db.T + 0.01;
    SS_ref_db.v[4] = 0.929;
    
    
    em_data cc_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cc", 
    										"equilibrium"	);
    
    em_data mag_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mag", 
    										"equilibrium"	);
    
    em_data sid_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"sid", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= cc_eq.gb;
    SS_ref_db.gbase[1] 		= 0.5*cc_eq.gb + 0.5*mag_eq.gb - 1.0;
    SS_ref_db.gbase[2] 		= mag_eq.gb;
    SS_ref_db.gbase[3] 		= sid_eq.gb;
    SS_ref_db.gbase[4] 		= 0.5*cc_eq.gb + 0.25*mag_eq.gb + 0.25*sid_eq.gb - 0.75;
    
    SS_ref_db.ElShearMod[0] 	= cc_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= 0.5*cc_eq.ElShearMod + 0.5*mag_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= mag_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= sid_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*cc_eq.ElShearMod + 0.25*mag_eq.ElShearMod + 0.25*sid_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= cc_eq.C[i];
        SS_ref_db.Comp[1][i] 	= 0.5*cc_eq.C[i] + 0.5*mag_eq.C[i];
        SS_ref_db.Comp[2][i] 	= mag_eq.C[i];
        SS_ref_db.Comp[3][i] 	= sid_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*cc_eq.C[i] + 0.25*mag_eq.C[i] + 0.25*sid_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;

	/* penalty: cc/odo/oank (CaO) - all three carry Ca (cc=CaCO3, odo=0.5cc+0.5mag,
	   oank=0.5cc+0.25mag+0.25sid); none of them is a bare single-xeos pin (x2/x3 each
	   appear in several p[] formulas at once), so a hard bounds_ref pin risks leaving an
	   unenforced linear residual (same class as fsp's "ab" baseline) - use the generic
	   soft penalty instead, leaving mag/sid (the valid Ca-free magnesite-siderite join)
	   unpenalized. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mpe_po
*/
SS_ref G_SS_mpe_po_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"po_E10");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"trov","trot"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"y"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xfeM2","xVM2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = -3.19;
    
    
    em_data trov_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"trov", 
    										"equilibrium"	);
    
    em_data trot_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"trot", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= trov_eq.gb;
    SS_ref_db.gbase[1] 		= trot_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= trov_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= trot_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= trov_eq.C[i];
        SS_ref_db.Comp[1][i] 	= trot_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    
    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mpe_amp
*/
SS_ref G_SS_mpe_amp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"amp_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"tr","tsm","prgm","glm","cumm","grnm","a","b","mrb","kprg","tts"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","z","a","k","c","f","t","q1","q2"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xvA","xNaA","xKA","xMgM13","xFeM13","xMgM2","xFeM2","xAlM2","xFe3M2","xTiM2","xCaM4","xMgM4","xFeM4","xNaM4","xSiT1","xAlT1","xOHV","xOV"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 20.0;
    SS_ref_db.W[1] = 25.0;
    SS_ref_db.W[2] = 65.0;
    SS_ref_db.W[3] = 45.0;
    SS_ref_db.W[4] = 75.0;
    SS_ref_db.W[5] = 57.0;
    SS_ref_db.W[6] = 63.0;
    SS_ref_db.W[7] = 52.0;
    SS_ref_db.W[8] = 30.0;
    SS_ref_db.W[9] = 85.0;
    SS_ref_db.W[10] = -40.0;
    SS_ref_db.W[11] = 25.0;
    SS_ref_db.W[12] = 70.0;
    SS_ref_db.W[13] = 80.0;
    SS_ref_db.W[14] = 70.0;
    SS_ref_db.W[15] = 72.5;
    SS_ref_db.W[16] = 20.0;
    SS_ref_db.W[17] = -40.0;
    SS_ref_db.W[18] = 35.0;
    SS_ref_db.W[19] = 50.0;
    SS_ref_db.W[20] = 90.0;
    SS_ref_db.W[21] = 106.700000000000;
    SS_ref_db.W[22] = 94.8;
    SS_ref_db.W[23] = 94.8;
    SS_ref_db.W[24] = 40.0;
    SS_ref_db.W[25] = 8.00;
    SS_ref_db.W[26] = 15.0;
    SS_ref_db.W[27] = 100.;
    SS_ref_db.W[28] = 113.500000000000;
    SS_ref_db.W[29] = 100.;
    SS_ref_db.W[30] = 111.200000000000;
    SS_ref_db.W[31] = 0.0;
    SS_ref_db.W[32] = 54.0;
    SS_ref_db.W[33] = 75.0;
    SS_ref_db.W[34] = 33.0;
    SS_ref_db.W[35] = 18.0;
    SS_ref_db.W[36] = 23.0;
    SS_ref_db.W[37] = 80.0;
    SS_ref_db.W[38] = 87.0;
    SS_ref_db.W[39] = 100.;
    SS_ref_db.W[40] = 12.0;
    SS_ref_db.W[41] = 8.00;
    SS_ref_db.W[42] = 91.0;
    SS_ref_db.W[43] = 96.0;
    SS_ref_db.W[44] = 65.0;
    SS_ref_db.W[45] = 20.0;
    SS_ref_db.W[46] = 80.0;
    SS_ref_db.W[47] = 94.0;
    SS_ref_db.W[48] = 95.0;
    SS_ref_db.W[49] = 90.0;
    SS_ref_db.W[50] = 94.0;
    SS_ref_db.W[51] = 95.0;
    SS_ref_db.W[52] = 50.0;
    SS_ref_db.W[53] = 50.0;
    SS_ref_db.W[54] = 35.0;
    
    SS_ref_db.v[0] = 1.00;
    SS_ref_db.v[1] = 1.50;
    SS_ref_db.v[2] = 1.70;
    SS_ref_db.v[3] = 0.800;
    SS_ref_db.v[4] = 1.00;
    SS_ref_db.v[5] = 1.00;
    SS_ref_db.v[6] = 1.00;
    SS_ref_db.v[7] = 1.00;
    SS_ref_db.v[8] = 0.800;
    SS_ref_db.v[9] = 1.70;
    SS_ref_db.v[10] = 1.50;
    
    
    em_data tr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"tr", 
    										"equilibrium"	);
    
    em_data ts_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ts", 
    										"equilibrium"	);
    
    em_data parg_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"parg", 
    										"equilibrium"	);
    
    em_data gl_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gl", 
    										"equilibrium"	);
    
    em_data cumm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cumm", 
    										"equilibrium"	);
    
    em_data grun_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"grun", 
    										"equilibrium"	);
    
    em_data andr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"andr", 
    										"equilibrium"	);
    
    em_data gr_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"gr", 
    										"equilibrium"	);
    
    em_data pa_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"pa", 
    										"equilibrium"	);
    
    em_data mu_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mu", 
    										"equilibrium"	);
    
    em_data ru_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"ru", 
    										"equilibrium"	);
    
    em_data dsp_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"dsp", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= tr_eq.gb;
    SS_ref_db.gbase[1] 		= ts_eq.gb + 10.0;
    SS_ref_db.gbase[2] 		= parg_eq.gb - 10.0;
    SS_ref_db.gbase[3] 		= gl_eq.gb - 3.0;
    SS_ref_db.gbase[4] 		= cumm_eq.gb;
    SS_ref_db.gbase[5] 		= grun_eq.gb - 3.0;
    SS_ref_db.gbase[6] 		= 0.428571428571429*cumm_eq.gb + 0.571428571428571*grun_eq.gb - 11.2;
    SS_ref_db.gbase[7] 		= 0.285714285714286*cumm_eq.gb + 0.714285714285714*grun_eq.gb - 13.8;
    SS_ref_db.gbase[8] 		= andr_eq.gb + gl_eq.gb - gr_eq.gb;
    SS_ref_db.gbase[9] 		= 0.02*SS_ref_db.T + mu_eq.gb - pa_eq.gb + parg_eq.gb - 7.06;
    SS_ref_db.gbase[10] 		= -2.0*dsp_eq.gb + 2.0*ru_eq.gb + ts_eq.gb + 95.0;
    
    SS_ref_db.ElShearMod[0] 	= tr_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= ts_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= gl_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= cumm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.428571428571429*cumm_eq.ElShearMod + 0.571428571428571*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.285714285714286*cumm_eq.ElShearMod + 0.714285714285714*grun_eq.ElShearMod;
    SS_ref_db.ElShearMod[8] 	= andr_eq.ElShearMod + gl_eq.ElShearMod - gr_eq.ElShearMod;
    SS_ref_db.ElShearMod[9] 	= mu_eq.ElShearMod - pa_eq.ElShearMod + parg_eq.ElShearMod;
    SS_ref_db.ElShearMod[10] 	= -2.0*dsp_eq.ElShearMod + 2.0*ru_eq.ElShearMod + ts_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= tr_eq.C[i];
        SS_ref_db.Comp[1][i] 	= ts_eq.C[i];
        SS_ref_db.Comp[2][i] 	= parg_eq.C[i];
        SS_ref_db.Comp[3][i] 	= gl_eq.C[i];
        SS_ref_db.Comp[4][i] 	= cumm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= grun_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.428571428571429*cumm_eq.C[i] + 0.571428571428571*grun_eq.C[i];
        SS_ref_db.Comp[7][i] 	= 0.285714285714286*cumm_eq.C[i] + 0.714285714285714*grun_eq.C[i];
        SS_ref_db.Comp[8][i] 	= andr_eq.C[i] + gl_eq.C[i] - gr_eq.C[i];
        SS_ref_db.Comp[9][i] 	= mu_eq.C[i] - pa_eq.C[i] + parg_eq.C[i];
        SS_ref_db.Comp[10][i] 	= -2.0*dsp_eq.C[i] + 2.0*ru_eq.C[i] + ts_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;
    SS_ref_db.bounds_ref[7][0] = 0.0+eps;  SS_ref_db.bounds_ref[7][1] = 1.0-eps;
    SS_ref_db.bounds_ref[8][0] = -1.0+eps;  SS_ref_db.bounds_ref[8][1] = 1.0-eps;
    SS_ref_db.bounds_ref[9][0] = -1.0+eps;  SS_ref_db.bounds_ref[9][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
		SS_ref_db.z_em[8]          = 0.0;
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}
	if (z_b.bulk_rock[z_b.TiO2_id] == 0.){ 		//TiO2
		SS_ref_db.z_em[10]          = 0.0;
        SS_ref_db.d_em[10]          = 1.0;
		SS_ref_db.bounds_ref[7][0]  = 0.0;
		SS_ref_db.bounds_ref[7][1]  = 0.0;
	}
	/* pin: glm+mrb (Na2O). p[glm]=x2-x6, p[mrb]=x6 (px_mpe_amp), so p[glm]+p[mrb]=x2 -
	   pinning x2("z") alone only zeroes that SUM (near-cancellation, not each individually
	   0). x6("f") must ALSO be pinned - same variable the O check above already pins,
	   reused here as an independent trigger. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[3]          = 0.0;      /* glm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[8]          = 0.0;      /* mrb */
        SS_ref_db.d_em[8]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}
	/* prgm/kprg (Na2O+K2O, product-coupled): p[prgm]=x3*(1-x4), p[kprg]=x3*x4 (px_mpe_amp).
	   x3("a") is total pargasite-site occupancy, x4("k") is the K/(Na+K) split within it -
	   x4 appears nowhere else, so unlike glm/mrb this pair IS cleanly pinnable, just needs
	   the right variable/direction depending on which of Na2O/K2O (or both) are zero:
	   - both zero: pin x3=0, killing both prgm and kprg regardless of x4.
	   - only Na2O=0: pin x4=1 (all pargasite-site K, none Na) -> prgm=x3*(1-1)=0, kprg free.
	   - only K2O=0: pin x4=0 (all pargasite-site Na, none K) -> kprg=x3*0=0, prgm free. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0. && z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* prgm */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.z_em[9]          = 0.0;      /* kprg */
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;
		SS_ref_db.bounds_ref[3][1] = 0.0;
	}
	else if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[2]          = 0.0;      /* prgm */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 1.0;
		SS_ref_db.bounds_ref[4][1] = 1.0;
	}
	else if (z_b.bulk_rock[z_b.K2O_id] == 0.){
		SS_ref_db.z_em[9]          = 0.0;      /* kprg */
        SS_ref_db.d_em[9]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* penalty: any endmember carrying CaO - tr (em0) is amp's own baseline/reference
	   endmember, unconditionally calcic, so unpinnable; tsm/prgm/kprg/tts also carry Ca. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		double ca_penalty_coeff = 1.0e6;
		for (i = 0; i < n_em; i++){
			SS_ref_db.ox_penalty[i] += ca_penalty_coeff * SS_ref_db.Comp[i][z_b.CaO_id];
		}
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mpe_aug
*/
SS_ref G_SS_mpe_aug_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"aug_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"di","cenh","cfs","jdm","acmm","ocats","dcats","fmc"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","y","c","z","j","qfm","qal"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1","xAlM1","xFe3M1","xMgM2","xFeM2","xCaM2","xNaM2","xSiT1","xAlT1","xSiT2","xAlT2"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 29.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[1] = 25.8 - 0.03*SS_ref_db.P;
    SS_ref_db.W[2] = 26.0;
    SS_ref_db.W[3] = 21.0;
    SS_ref_db.W[4] = 12.3 - 0.01*SS_ref_db.P;
    SS_ref_db.W[5] = 12.3 - 0.01*SS_ref_db.P;
    SS_ref_db.W[6] = 20.6 - 0.03*SS_ref_db.P;
    SS_ref_db.W[7] = 2.30;
    SS_ref_db.W[8] = 50.0;
    SS_ref_db.W[9] = 62.0;
    SS_ref_db.W[10] = 45.7 - 0.29*SS_ref_db.P;
    SS_ref_db.W[11] = 45.7 - 0.29*SS_ref_db.P;
    SS_ref_db.W[12] = 4.00;
    SS_ref_db.W[13] = 60.0;
    SS_ref_db.W[14] = 58.0;
    SS_ref_db.W[15] = 48.0;
    SS_ref_db.W[16] = 48.0;
    SS_ref_db.W[17] = 3.50;
    SS_ref_db.W[18] = 5.00;
    SS_ref_db.W[19] = 40.0;
    SS_ref_db.W[20] = 40.0;
    SS_ref_db.W[21] = 40.0;
    SS_ref_db.W[22] = 35.0;
    SS_ref_db.W[23] = 35.0;
    SS_ref_db.W[24] = 60.0;
    SS_ref_db.W[25] = 0.01*SS_ref_db.P + 3.8;
    SS_ref_db.W[26] = 50.0;
    SS_ref_db.W[27] = 50.0;
    
    SS_ref_db.v[0] = 1.20;
    SS_ref_db.v[1] = 1.00;
    SS_ref_db.v[2] = 1.00;
    SS_ref_db.v[3] = 1.20;
    SS_ref_db.v[4] = 1.20;
    SS_ref_db.v[5] = 1.90;
    SS_ref_db.v[6] = 1.90;
    SS_ref_db.v[7] = 1.00;
    
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data en_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"en", 
    										"equilibrium"	);
    
    em_data fs_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fs", 
    										"equilibrium"	);
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    em_data cats_or 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"cats", 
    										"ordered"	);
    
    SS_ref_db.gbase[0] 		= di_eq.gb;
    SS_ref_db.gbase[1] 		= 0.048*SS_ref_db.P - 0.002*SS_ref_db.T + en_eq.gb + 3.5;
    SS_ref_db.gbase[2] 		= 0.045*SS_ref_db.P - 0.002*SS_ref_db.T + fs_eq.gb + 2.1;
    SS_ref_db.gbase[3] 		= jd_eq.gb + 2.0;
    SS_ref_db.gbase[4] 		= acm_eq.gb - 5.0;
    SS_ref_db.gbase[5] 		= cats_or.gb;
    SS_ref_db.gbase[6] 		= 0.01*SS_ref_db.P - 0.002882*SS_ref_db.T + cats_or.gb + 3.8;
    SS_ref_db.gbase[7] 		= 0.0465*SS_ref_db.P - 0.002*SS_ref_db.T + 0.5*en_eq.gb + 0.5*fs_eq.gb - 1.6;
    
    SS_ref_db.ElShearMod[0] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= en_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= fs_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= acm_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= cats_or.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= cats_or.ElShearMod;
    SS_ref_db.ElShearMod[7] 	= 0.5*en_eq.ElShearMod + 0.5*fs_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= di_eq.C[i];
        SS_ref_db.Comp[1][i] 	= en_eq.C[i];
        SS_ref_db.Comp[2][i] 	= fs_eq.C[i];
        SS_ref_db.Comp[3][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[4][i] 	= acm_eq.C[i];
        SS_ref_db.Comp[5][i] 	= cats_or.C[i];
        SS_ref_db.Comp[6][i] 	= cats_or.C[i];
        SS_ref_db.Comp[7][i] 	= 0.5*en_eq.C[i] + 0.5*fs_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = 0.0+eps;  SS_ref_db.bounds_ref[3][1] = 1.0-eps;
    SS_ref_db.bounds_ref[4][0] = 0.0+eps;  SS_ref_db.bounds_ref[4][1] = 1.0-eps;
    SS_ref_db.bounds_ref[5][0] = 0.0+eps;  SS_ref_db.bounds_ref[5][1] = 1.0-eps;
    SS_ref_db.bounds_ref[6][0] = 0.0+eps;  SS_ref_db.bounds_ref[6][1] = 1.0-eps;

	if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O
		SS_ref_db.z_em[4]          = 0.0;
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
	}
	/* pin: acmm+jdm (Na2O). p[acmm]=x2, p[jdm]=x4-x2 (px_mpe_aug), so acmm needs Na AND O
	   (sodic-ferric pyroxene) - already zeroed by the O check above via x2=0, reused here
	   as an independent trigger. jdm additionally needs x4=0 to vanish once x2=0. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[4]          = 0.0;      /* acmm */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0;
		SS_ref_db.bounds_ref[2][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;      /* jdm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* pin: di+ocats+dcats (CaO). p[di]=x3-x1, p[dcats]=x1-x6, p[ocats]=x6 (px_mpe_aug), so
	   di+dcats+ocats=x3 - a 3-way entangled group. Pinning x1=0, x3=0, x6=0 together zeroes
	   each individually (verified algebraically): di=x3-x1=0, dcats=x1-x6=0, ocats=x6=0.
	   Safe for cfs/cenh/jdm/fmc (the only other endmembers referencing x1/x3/x6): those
	   references are all additive/product cross-terms, not bare factors, so they just lose
	   a term rather than being incorrectly zeroed. */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;      /* di */
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;      /* x1 = "y" */
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;      /* x3 = "z" */
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[5]          = 0.0;      /* ocats */
        SS_ref_db.d_em[5]          = 1.0;
		SS_ref_db.z_em[6]          = 0.0;      /* dcats */
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[6][0] = 0.0;      /* x6 = "qal" */
		SS_ref_db.bounds_ref[6][1] = 0.0;
	}

    return SS_ref_db;
}

/**
   retrieve reference thermodynamic data for mpe_dio
*/
SS_ref G_SS_mpe_dio_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){
    strcpy(SS_ref_db.fName,"dio_G16");
    int i, j;
    int n_em = SS_ref_db.n_em;
    
    char   *EM_tmp[] 		= {"jd","di","hed","acmm","om","cfm","jac"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x","j","t","c","qaf","qfm"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1m","xFeM1m","xFe3M1m","xAlM1m","xMgM1a","xFeM1a","xFe3M1a","xAlM1a","xNaM2c","xCaM2c","xNaM2n","xCaM2n"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    SS_ref_db.W[0] = 26.0;
    SS_ref_db.W[1] = 24.0;
    SS_ref_db.W[2] = 5.00;
    SS_ref_db.W[3] = 15.5;
    SS_ref_db.W[4] = 25.2;
    SS_ref_db.W[5] = 3.00;
    SS_ref_db.W[6] = 4.00;
    SS_ref_db.W[7] = 21.0;
    SS_ref_db.W[8] = 15.7500000000000;
    SS_ref_db.W[9] = 2.00;
    SS_ref_db.W[10] = 24.6500000000000;
    SS_ref_db.W[11] = 20.8;
    SS_ref_db.W[12] = 17.2;
    SS_ref_db.W[13] = 2.00;
    SS_ref_db.W[14] = 24.6;
    SS_ref_db.W[15] = 16.4;
    SS_ref_db.W[16] = 22.2;
    SS_ref_db.W[17] = 3.00;
    SS_ref_db.W[18] = 18.4500000000000;
    SS_ref_db.W[19] = 19.5;
    SS_ref_db.W[20] = 24.5500000000000;
    
    
    em_data jd_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"jd", 
    										"equilibrium"	);
    
    em_data di_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"di", 
    										"equilibrium"	);
    
    em_data hed_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"hed", 
    										"equilibrium"	);
    
    em_data acm_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"acm", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= jd_eq.gb;
    SS_ref_db.gbase[1] 		= di_eq.gb;
    SS_ref_db.gbase[2] 		= hed_eq.gb;
    SS_ref_db.gbase[3] 		= acm_eq.gb - 7.0;
    SS_ref_db.gbase[4] 		= 0.5*di_eq.gb + 0.5*jd_eq.gb - 2.9;
    SS_ref_db.gbase[5] 		= 0.5*di_eq.gb + 0.5*hed_eq.gb - 1.5;
    SS_ref_db.gbase[6] 		= 0.5*acm_eq.gb + 0.5*jd_eq.gb - 4.5;
    
    SS_ref_db.ElShearMod[0] 	= jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= di_eq.ElShearMod;
    SS_ref_db.ElShearMod[2] 	= hed_eq.ElShearMod;
    SS_ref_db.ElShearMod[3] 	= acm_eq.ElShearMod;
    SS_ref_db.ElShearMod[4] 	= 0.5*di_eq.ElShearMod + 0.5*jd_eq.ElShearMod;
    SS_ref_db.ElShearMod[5] 	= 0.5*di_eq.ElShearMod + 0.5*hed_eq.ElShearMod;
    SS_ref_db.ElShearMod[6] 	= 0.5*acm_eq.ElShearMod + 0.5*jd_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= jd_eq.C[i];
        SS_ref_db.Comp[1][i] 	= di_eq.C[i];
        SS_ref_db.Comp[2][i] 	= hed_eq.C[i];
        SS_ref_db.Comp[3][i] 	= acm_eq.C[i];
        SS_ref_db.Comp[4][i] 	= 0.5*di_eq.C[i] + 0.5*jd_eq.C[i];
        SS_ref_db.Comp[5][i] 	= 0.5*di_eq.C[i] + 0.5*hed_eq.C[i];
        SS_ref_db.Comp[6][i] 	= 0.5*acm_eq.C[i] + 0.5*jd_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    SS_ref_db.bounds_ref[1][0] = 0.0+eps;  SS_ref_db.bounds_ref[1][1] = 1.0-eps;
    SS_ref_db.bounds_ref[2][0] = 0.0+eps;  SS_ref_db.bounds_ref[2][1] = 1.0-eps;
    SS_ref_db.bounds_ref[3][0] = -0.5+eps;  SS_ref_db.bounds_ref[3][1] = 0.5-eps;
    SS_ref_db.bounds_ref[4][0] = -0.5+eps;  SS_ref_db.bounds_ref[4][1] = 0.5-eps;
    SS_ref_db.bounds_ref[5][0] = -0.5+eps;  SS_ref_db.bounds_ref[5][1] = 0.5-eps;

    if (z_b.bulk_rock[z_b.O_id] == 0.){ 	    //O				
		SS_ref_db.z_em[3]          = 0.0;
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.bounds_ref[2][0] = 0.0; 
		SS_ref_db.bounds_ref[2][1] = 0.0;	

		SS_ref_db.z_em[6]          = 0.0;
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0; 
		SS_ref_db.bounds_ref[4][1] = 0.0;	
	}
    /* this lists the index of the order variables */
    SS_ref_db.orderVar      = 1;
    SS_ref_db.idOrderVar[3] = -1.0;
    SS_ref_db.idOrderVar[4] = -1.0;
    SS_ref_db.idOrderVar[5] = -1.0;

	/* pin: jd+acmm+om+jac (Na2O). Algebraically jd+acmm+jac=x1-x3 and om=2*x3 (px_mpe_dio);
	   pinning x1=0, x3=0, x4=0 together zeroes each individually: jd=-x1*x2+x1-x3-x4=0,
	   acmm=x1*x2-x4=0, om=2*x3=0, jac=2*x4=0 (verified for all x0,x2,x5). x4 is the same
	   variable the O check above already pins, reused as an independent trigger. */
	if (z_b.bulk_rock[z_b.Na2O_id] == 0.){
		SS_ref_db.z_em[0]          = 0.0;      /* jd */
        SS_ref_db.d_em[0]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 0.0;      /* x1 = "j" */
		SS_ref_db.bounds_ref[1][1] = 0.0;
		SS_ref_db.z_em[3]          = 0.0;      /* acmm */
        SS_ref_db.d_em[3]          = 1.0;
		SS_ref_db.z_em[4]          = 0.0;      /* om */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;      /* x3 = "c" */
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[6]          = 0.0;      /* jac */
        SS_ref_db.d_em[6]          = 1.0;
		SS_ref_db.bounds_ref[4][0] = 0.0;      /* x4 = "qaf", shared trigger with O */
		SS_ref_db.bounds_ref[4][1] = 0.0;
	}
	/* pin: di+hed+om+cfm (CaO). Pinning x1 to its UPPER bound (1) and x3=0 together zeroes
	   each individually regardless of x0,x2,x4,x5 (verified algebraically: di=x0*x1-x0*x3-x0
	   -x1*x5-x1-x3*x5-x3+x5+1 -> 0 at x1=1,x3=0; same for hed/om/cfm). */
	if (z_b.bulk_rock[z_b.CaO_id] == 0.){
		SS_ref_db.z_em[1]          = 0.0;      /* di */
        SS_ref_db.d_em[1]          = 1.0;
		SS_ref_db.bounds_ref[1][0] = 1.0;      /* x1 = "j" */
		SS_ref_db.bounds_ref[1][1] = 1.0;
		SS_ref_db.z_em[2]          = 0.0;      /* hed */
        SS_ref_db.d_em[2]          = 1.0;
		SS_ref_db.z_em[4]          = 0.0;      /* om */
        SS_ref_db.d_em[4]          = 1.0;
		SS_ref_db.bounds_ref[3][0] = 0.0;      /* x3 = "c" */
		SS_ref_db.bounds_ref[3][1] = 0.0;
		SS_ref_db.z_em[5]          = 0.0;      /* cfm */
        SS_ref_db.d_em[5]          = 1.0;
	}

    return SS_ref_db;
}




/**
   retrieve reference thermodynamic data for mpe_carp
*/
SS_ref G_SS_mpe_carp_function(SS_ref SS_ref_db, char* research_group, int EM_dataset, int len_ox, bulk_info z_b, double eps){

    /* fName left unset here (every sibling phase function sets it) - SS_ref_db.fName is a
       20-byte malloc'd buffer (initialize.c) that starts as uninitialized garbage, not a
       null-terminated empty string. A heap-buffer-overflow READ (strcpy scanning past the
       20-byte allocation looking for a null it may never find) was confirmed via
       AddressSanitizer in fill_output_struct (dump_function.c) whenever carp is in the
       final stable assemblage - only reachable in practice once enough oxides are active
       to stabilize it (e.g. mpe with both CO2 and S nonzero). */
    strcpy(SS_ref_db.fName,"carp_W14");

    int i, j;
    int n_em = SS_ref_db.n_em;

    char   *EM_tmp[] 		= {"mcar","fcar"};
    for (int i = 0; i < SS_ref_db.n_em; i++){
        strcpy(SS_ref_db.EM_list[i],EM_tmp[i]);
    };
    
    int n_xeos = SS_ref_db.n_xeos;
    char   *CV_tmp[] 		= {"x"};
    for (int i = 0; i < SS_ref_db.n_xeos; i++){
        strcpy(SS_ref_db.CV_list[i],CV_tmp[i]);
    };
    int n_sf = SS_ref_db.n_sf;
    
    char   *SF_tmp[] 		= {"xMgM1","xFeM1"};
    for (int i = 0; i < SS_ref_db.n_sf; i++){
        strcpy(SS_ref_db.SF_list[i],SF_tmp[i]);
    };
    
    em_data mcar_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"mcar", 
    										"equilibrium"	);
    
    em_data fcar_eq 		= get_em_data(		research_group, EM_dataset, 
    										len_ox,
    										z_b,
    										SS_ref_db.P,
    										SS_ref_db.T,
    										"fcar", 
    										"equilibrium"	);
    
    SS_ref_db.gbase[0] 		= mcar_eq.gb;
    SS_ref_db.gbase[1] 		= fcar_eq.gb;
    
    SS_ref_db.ElShearMod[0] 	= mcar_eq.ElShearMod;
    SS_ref_db.ElShearMod[1] 	= fcar_eq.ElShearMod;
    
    for (i = 0; i < len_ox; i++){
        SS_ref_db.Comp[0][i] 	= mcar_eq.C[i];
        SS_ref_db.Comp[1][i] 	= fcar_eq.C[i];
    }
    
    for (i = 0; i < n_em; i++){
        SS_ref_db.z_em[i] = 1.0;
    };
    
    SS_ref_db.bounds_ref[0][0] = 0.0+eps;  SS_ref_db.bounds_ref[0][1] = 1.0-eps;
    
    return SS_ref_db;
}

SS_ref G_SS_mb_EM_function(		global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		
		// if (FD == 8 || FD == 9){				// dG/dP0 to get Volume at P = 1bar
		// 	SS_ref_db.P = 1.+ gv.gb_P_eps*gv.pdev[0][FD];
		// 	SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];
		// }
		// else{
			SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
			SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];
		// }

        if (strcmp( name, "liq") == 0 ){
			/* turn of liquid when T < 600°C) */
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "amp") == 0 ){
			/* amphibole is unconditionally hydrous (structural OH on every endmember) - no H2O-free corner exists, whole-phase disable is the right tool here, not a per-endmember pin/penalty. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "aug") == 0 ){
            if (gv.mbCpx == 0){
                SS_ref_db.ss_flags[0]  = 0;
            }
            SS_ref_db  = G_SS_mb_aug_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "dio") == 0 ){
            if (gv.mbCpx == 1){
                SS_ref_db.ss_flags[0]  = 0;
            }
			/* dio (the jd-di/omphacite join) has NO endmember that is both Ca-free AND
			   Na-free - jd/acmm/jac need Na, di/hed/cfm need Ca, om needs both. If neither
			   oxide is present, no valid corner of this solid solution exists at all. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_dio_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "opx") == 0 ){
            SS_ref_db  = G_SS_mb_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "g") == 0 ){
            SS_ref_db  = G_SS_mb_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ol") == 0 ){
            SS_ref_db  = G_SS_mb_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "fsp") == 0 ){
			/* an/san are bare pins but ab is fsp's unpinnable baseline (p[ab]=1-x0-x1) - if
			   CaO, K2O, AND Na2O are all 0 simultaneously there is no valid corner at all
			   (mole fractions always sum to 1), so disable the whole phase. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "abc") == 0 ){
			/* abc has only 2 endmembers (abm=Na-bearing, anm=Ca-bearing) - no corner is
			   both Ca-free and Na-free, so if neither oxide is present no valid
			   composition exists at all (same class as dio's CaO+Na2O disable). */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_abc_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "k4tr") == 0 ){
            SS_ref_db  = G_SS_mb_k4tr_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "sp") == 0 ){
			if (z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_sp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "spl") == 0 ){
			if (z_b.bulk_rock[gv.O_id] != 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ilm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.) || gv.mbIlm == 1){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ilmm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.) || gv.mbIlm == 0){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_ilmm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[1][0] = 0.0;
				SS_ref_db.bounds_ref[1][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
			}	}
        else if (strcmp( name, "ep") == 0 ){
			/* epidote group (cz/ep/fep) is unconditionally Ca-bearing (no Ca-free corner) AND unconditionally hydrous (structural OH) - whole-phase disable for either. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. || z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_ep_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "bi") == 0 ){
			/* biotite has K on the interlayer site (not a compositional variable) and structural OH on every endmember - whole-phase disable for either K2O=0 or H2O=0. */
			if (z_b.bulk_rock[gv.K2O_id] == 0. || z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "mu") == 0 ){
			/* white mica is unconditionally hydrous (structural OH on every endmember) - whole-phase disable for H2O=0. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_mu_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "chl") == 0 ){
			/* chlorite is unconditionally hydrous (heavily hydrous sheet silicate) - whole-phase disable for H2O=0. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else{
            printf("\nsolid solution '%s' is not in the database\n",name);	}

        for (int j = 0; j < SS_ref_db.n_em; j++){
            SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
        }
        store_FD_interactions(&SS_ref_db, FD);
    }

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}

	SS_ref_db.fbc = z_b.fbc;

	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
        /* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
        /* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    H\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};


SS_ref G_SS_mb_ext_EM_function(		global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		
        SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
        SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

        if (strcmp( name, "liq") == 0 ){
			/* turn of liquid when T < 600°C) */
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "amp") == 0 ){
			/* amphibole is unconditionally hydrous (structural OH on every endmember) - no H2O-free corner exists, whole-phase disable is the right tool here, not a per-endmember pin/penalty. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "aug") == 0 ){
            if (gv.mbCpx == 0){
                SS_ref_db.ss_flags[0]  = 0;
            }
            SS_ref_db  = G_SS_mb_aug_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "dio") == 0 ){
            if (gv.mbCpx == 1){
                SS_ref_db.ss_flags[0]  = 0;
            }
			/* dio (the jd-di/omphacite join) has NO endmember that is both Ca-free AND
			   Na-free - jd/acmm/jac need Na, di/hed/cfm need Ca, om needs both. If neither
			   oxide is present, no valid corner of this solid solution exists at all. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_dio_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "opx") == 0 ){
            SS_ref_db  = G_SS_mb_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "g") == 0 ){
            SS_ref_db  = G_SS_mb_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ol") == 0 ){
            SS_ref_db  = G_SS_mb_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "fsp") == 0 ){
			/* an/san are bare pins but ab is fsp's unpinnable baseline (p[ab]=1-x0-x1) - if
			   CaO, K2O, AND Na2O are all 0 simultaneously there is no valid corner at all
			   (mole fractions always sum to 1), so disable the whole phase. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "abc") == 0 ){
			/* abc has only 2 endmembers (abm=Na-bearing, anm=Ca-bearing) - no corner is
			   both Ca-free and Na-free, so if neither oxide is present no valid
			   composition exists at all (same class as dio's CaO+Na2O disable). */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_abc_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "k4tr") == 0 ){
            SS_ref_db  = G_SS_mb_k4tr_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "sp") == 0 ){
			if (z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_sp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "spl") == 0 ){
			if (z_b.bulk_rock[gv.O_id] != 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ilm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.) || gv.mbIlm == 1){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ilmm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.) || gv.mbIlm == 0){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_ilmm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[1][0] = 0.0;
				SS_ref_db.bounds_ref[1][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
			}	}
        else if (strcmp( name, "ep") == 0 ){
			/* epidote group (cz/ep/fep) is unconditionally Ca-bearing (no Ca-free corner) AND unconditionally hydrous (structural OH) - whole-phase disable for either. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. || z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_ep_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "bi") == 0 ){
			/* biotite has K on the interlayer site (not a compositional variable) and structural OH on every endmember - whole-phase disable for either K2O=0 or H2O=0. */
			if (z_b.bulk_rock[gv.K2O_id] == 0. || z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "mu") == 0 ){
			/* white mica is unconditionally hydrous (structural OH on every endmember) - whole-phase disable for H2O=0. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_mu_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "chl") == 0 ){
			/* chlorite is unconditionally hydrous (heavily hydrous sheet silicate) - whole-phase disable for H2O=0. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "oamp") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_oamp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ta") == 0 ){
			/* talc is unconditionally hydrous (structural OH on every endmember: ta/fta/ota/
			   tap/tats all carry H2O=1 in TC_endmembers.c, no Ca/Na/K/Ti/Mn/O at all) -
			   whole-phase disable for H2O=0, same class as amp/mu/chl. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            SS_ref_db  = G_SS_mb_ta_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "DEW") == 0){
			// aqueous fluid needs water - mbe has no other fluid model, DEW is unconditionally the free-fluid phase here
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_DEW_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else{
            printf("\nsolid solution '%s' is not in the database\n",name);	}

        for (int j = 0; j < SS_ref_db.n_em; j++){
            SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
        }
        store_FD_interactions(&SS_ref_db, FD);
    }

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}
	
	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
        /* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
        /* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    H\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");
	
	}

	return SS_ref_db;
};

/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_ig_EM_function(		global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		
		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		if (strcmp( name, "bi") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.K2O_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            if (gv.ig_ed == 0){
			    SS_ref_db  = G_SS_ig_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
            }
            else {
                SS_ref_db  = G_SS_ig_bi_ed_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}}
		else if (strcmp( name, "cd") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.  || z_b.bulk_rock[gv.Al2O3_id] == 0. ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_cd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "cpx") == 0){
			SS_ref_db  = G_SS_ig_cpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ep") == 0){
			/* cz (baseline), ep, and fep are all unconditionally Ca-bearing - epidote has
			   no Ca-free corner at all, unlike fsp (which keeps an/san), so whole-phase
			   deactivation is the right tool here, not a penalty. */
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0. || z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_ep_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "fl") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_fl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "DEW") == 0){
			/* dead branch: "DEW" is not in ig's SS_list, never reached via dispatch. */
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_DEW_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "g") == 0){
			if (z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);		}
		else if (strcmp( name, "amp") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.  || z_b.bulk_rock[gv.Al2O3_id] == 0. ){
				SS_ref_db.ss_flags[0]  = 0;
			}
            if (gv.ig_ed == 0){
			    SS_ref_db  = G_SS_ig_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
            }
            else {
                SS_ref_db  = G_SS_ig_amp_ed_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}}
		else if (strcmp( name, "ilm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.z_em[4] = 0.0;
				SS_ref_db.d_em[4] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
				SS_ref_db.bounds_ref[3][0] = 0.0;
				SS_ref_db.bounds_ref[3][1] = 0.0;
			}	}
		else if (strcmp( name, "liq") == 0){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db = G_SS_ig_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "mu") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_mu_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ol") == 0){
			SS_ref_db  = G_SS_ig_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "opx") == 0){
			SS_ref_db  = G_SS_ig_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	
        if (gv.limitCaOpx == 1){ SS_ref_db.bounds_ref[2][1] =  gv.CaOpxLim - eps;          }}
        else if (strcmp( name, "fper") == 0 ){
            SS_ref_db  = G_SS_ig_fper_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "fsp") == 0){
			if (z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			/* an/san are bare pins but ab is fsp's unpinnable baseline (p[ab]=1-x0-x1) - if
			   CaO, K2O, AND Na2O are all 0 simultaneously there is no valid corner at all
			   (mole fractions always sum to 1), so disable the whole phase. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "spl") == 0){
			SS_ref_db  = G_SS_ig_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "chl") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0. ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else{
			printf("\nsolid solution '%s' is not in the database\n",name);	}	
		
		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
		}
		store_FD_interactions(&SS_ref_db, FD);
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}
	
	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    Cr   H\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");
		
	}

	return SS_ref_db;
};

SS_ref G_SS_igaw_EM_function(		global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		
		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		if (strcmp( name, "bi") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.K2O_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igaw_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "cd") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.  || z_b.bulk_rock[gv.Al2O3_id] == 0. ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_cd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "cpx") == 0){
			SS_ref_db  = G_SS_ig_cpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ep") == 0){
			/* cz (baseline), ep, and fep are all unconditionally Ca-bearing - epidote has
			   no Ca-free corner at all, unlike fsp (which keeps an/san), so whole-phase
			   deactivation is the right tool here, not a penalty. */
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0. || z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_ep_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "fl") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igaw_fl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "g") == 0){
			if (z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);		}
		else if (strcmp( name, "amp") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.  || z_b.bulk_rock[gv.Al2O3_id] == 0. ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igaw_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ilm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.z_em[4] = 0.0;
				SS_ref_db.d_em[4] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
				SS_ref_db.bounds_ref[3][0] = 0.0;
				SS_ref_db.bounds_ref[3][1] = 0.0;
			}	}
		else if (strcmp( name, "liq") == 0){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db = G_SS_igaw_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "mu") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_mu_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ol") == 0){
			SS_ref_db  = G_SS_ig_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "opx") == 0){
			SS_ref_db  = G_SS_ig_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	
        if (gv.limitCaOpx == 1){ SS_ref_db.bounds_ref[2][1] =  gv.CaOpxLim - eps;          }}
        else if (strcmp( name, "fper") == 0 ){
            SS_ref_db  = G_SS_ig_fper_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "fsp") == 0){
			if (z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			/* an/san are bare pins but ab is fsp's unpinnable baseline (p[ab]=1-x0-x1) - if
			   CaO, K2O, AND Na2O are all 0 simultaneously there is no valid corner at all
			   (mole fractions always sum to 1), so disable the whole phase. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "spl") == 0){
			SS_ref_db  = G_SS_ig_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "chl") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0. ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "nph") == 0){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_nph_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "lct") == 0){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_lct_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "kals") == 0){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_kals_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "mel") == 0){
			if (z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_mel_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else{
			printf("\nsolid solution '%s' is not in the database\n",name);	}	
		
		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
		}
		store_FD_interactions(&SS_ref_db, FD);
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}
	
	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    Cr   H\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");
		
	}

	return SS_ref_db;
}


/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_igd_EM_function(	global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

   /* Associate the right solid-solution data */
   for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
      SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
      SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];
      if (strcmp( name, "liq") == 0 ){
         SS_ref_db  = G_SS_igd_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "fsp") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
         SS_ref_db  = G_SS_igd_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "spl") == 0 ){
         SS_ref_db  = G_SS_igd_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "g") == 0 ){
         SS_ref_db  = G_SS_igd_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "ol") == 0 ){
         SS_ref_db  = G_SS_igd_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "opx") == 0 ){
         SS_ref_db  = G_SS_igd_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);   }
      else if (strcmp( name, "cpx") == 0 ){
         SS_ref_db  = G_SS_igd_cpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "ilm") == 0 ){
			if (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
         SS_ref_db  = G_SS_igd_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else{
         printf("\nsolid solution '%s' is not in the database [Numerical diff]\n",name);	}

      for (int j = 0; j < SS_ref_db.n_em; j++){
         SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
         // printf(" %+10.10f",SS_ref_db.gbase[j]);
      }
      store_FD_interactions(&SS_ref_db, FD);
   }

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}
	
	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    Cr  \n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};

/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_igad_EM_function(	global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

   /* Associate the right solid-solution data */
   for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
      SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
      SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];
      if (strcmp( name, "liq") == 0 ){
         SS_ref_db  = G_SS_igad_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "fsp") == 0 ){
				if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
					SS_ref_db.ss_flags[0]  = 0;
				}
         SS_ref_db  = G_SS_igad_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "spl") == 0 ){
         SS_ref_db  = G_SS_igad_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "g") == 0 ){
         SS_ref_db  = G_SS_igad_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "ol") == 0 ){
         SS_ref_db  = G_SS_igad_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "opx") == 0 ){
         SS_ref_db  = G_SS_igad_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);   }
      else if (strcmp( name, "cpx") == 0 ){
         SS_ref_db  = G_SS_igad_cpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "ilm") == 0 ){
			if (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
         SS_ref_db  = G_SS_igad_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "nph") == 0 ){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
         SS_ref_db  = G_SS_igad_nph_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "lct") == 0 ){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
         SS_ref_db  = G_SS_igad_lct_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "kals") == 0 ){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
         SS_ref_db  = G_SS_igad_kals_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else if (strcmp( name, "mel") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
         SS_ref_db  = G_SS_igad_mel_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
      else{
         printf("\nsolid solution '%s' is not in the database [Numerical diff]\n",name);	}

      for (int j = 0; j < SS_ref_db.n_em; j++){
         SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
         // printf(" %+10.10f",SS_ref_db.gbase[j]);
      }
      store_FD_interactions(&SS_ref_db, FD);
   }

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}
	
	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    Cr  \n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};



/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_mp_EM_function(		global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		
		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		if (strcmp( name, "liq") == 0){
			/* turn of liquid when T < 600°C) */
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db = G_SS_mp_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "bi") == 0 ){
			/* biotite has K on the interlayer site for every endmember (phl/annm/obi/east/tbi/fbi/mmbi) - not a compositional variable, so there is no K-free corner at all. Whole-phase disable, same class as amp/mu/chl's H2O disable. */
			if (z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "fsp") == 0){
			/* an/san are bare pins but ab is fsp's unpinnable baseline (p[ab]=1-x0-x1) - if
			   CaO, K2O, AND Na2O are all 0 simultaneously there is no valid corner at all
			   (mole fractions always sum to 1), so disable the whole phase. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "g") == 0){
			SS_ref_db  = G_SS_mp_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ep") == 0 ){
			/* epidote group (cz/ep/fep) is unconditionally Ca-bearing (no Ca-free corner) - whole-phase disable, same as ig/mb. */
			if (z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_ep_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "ma") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_ma_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "mu") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_mu_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "opx") == 0){
			SS_ref_db  = G_SS_mp_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "sa") == 0){
			SS_ref_db  = G_SS_mp_sa_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "cd") == 0){
			SS_ref_db  = G_SS_mp_cd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "st") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_st_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "chl") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "ctd") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_ctd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "sp") == 0){
			if (z_b.bulk_rock[gv.O_id] == 0.  || gv.mpSp == 1){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_sp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "ilm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.) || gv.mpIlm == 1){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);    }
		else if (strcmp( name, "ilmm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)  || gv.mpIlm == 0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_ilmm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.z_em[4] = 0.0;
				SS_ref_db.d_em[4] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[1][0] = 0.0;
				SS_ref_db.bounds_ref[1][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
				SS_ref_db.bounds_ref[3][0] = 0.0;
				SS_ref_db.bounds_ref[3][1] = 0.0;
			}    }
		else if (strcmp( name, "mt") == 0){
			if (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            if ( (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.MnO_id] == 0.) || gv.mpSp == 0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_mt_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else{
			printf("\nsolid solution '%s' is not in the database\n",name);	                    }
		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
			// printf(" %+10.10f",SS_ref_db.gbase[j]);
		}
		store_FD_interactions(&SS_ref_db, FD);
		// printf("\n");
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}
	
	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
        /* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    Mn   H\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};


/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_um_EM_function(		global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		//printf("%d %d %s...........\n",FD,EM_dataset,name);	
		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		if (strcmp( name, "fl") == 0 ){
			// if no H2O, deactivate; also deactivated when DEW is active - it replaces this phase as the free-fluid model
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_fluid_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "br") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_br_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ol") == 0){
			SS_ref_db  = G_SS_um_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ch") == 0){
			// if no h2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_ch_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "atg") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_atg_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}		
		else if (strcmp( name, "g") == 0){
			SS_ref_db  = G_SS_um_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);		}
		else if (strcmp( name, "ta") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_ta_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "po") == 0){
			// if no S, deactivate
			if (z_b.bulk_rock[gv.S_id] != 0. && z_b.bulk_rock[gv.O_id] != 0.){
				SS_ref_db.ss_flags[0]  = 1;
			}
            else{
                SS_ref_db.ss_flags[0]  = 0;
            }
			SS_ref_db  = G_SS_um_po_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "chl") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "anth") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_anth_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "opx") == 0){
			SS_ref_db  = G_SS_um_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "spi") == 0){
			SS_ref_db  = G_SS_um_spi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else{
			printf("\nsolid solution '%s' is not in the database\n",name);	}

		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
			// printf(" %+10.10f",SS_ref_db.gbase[j]);
		}
		store_FD_interactions(&SS_ref_db, FD);
		// printf("\n");
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}

	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    M    F    O    H    S\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");
	}

	return SS_ref_db;
};


/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_um_ext_EM_function(	global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		//printf("%d %d %s...........\n",FD,EM_dataset,name);	
		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		if (strcmp( name, "fl") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_fluid_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "br") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_br_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ol") == 0){
			SS_ref_db  = G_SS_um_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ch") == 0){
			// if no h2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_ch_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "atg") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_atg_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}		
		else if (strcmp( name, "g") == 0){
			SS_ref_db  = G_SS_um_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);		}
		else if (strcmp( name, "ta") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_ta_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "po") == 0){
			// if no S, deactivate
			if (z_b.bulk_rock[gv.S_id] != 0. && z_b.bulk_rock[gv.O_id] != 0.){
				SS_ref_db.ss_flags[0]  = 1;
			}
            else{
                SS_ref_db.ss_flags[0]  = 0;
            }
			SS_ref_db  = G_SS_um_po_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "chl") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "anth") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_anth_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "opx") == 0){
			SS_ref_db  = G_SS_um_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "spi") == 0){
			SS_ref_db  = G_SS_um_spi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "pl4tr") == 0){
			/* bare 2-endmember ab(Na)/an(Ca) join - no corner is both Ca-free AND Na-free. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ume_pl4tr_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "amp") == 0){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ume_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "aug") == 0){
			SS_ref_db  = G_SS_ume_aug_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "spl") == 0){
			SS_ref_db  = G_SS_ume_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "occm") == 0){
            if (z_b.bulk_rock[gv.CO2_id] == 0.0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_occm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "flc") == 0){
            if (z_b.bulk_rock[gv.H2O_id] == 0. && z_b.bulk_rock[gv.CO2_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_fl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "DEW") == 0){
			// aqueous fluid needs water - unconditionally active otherwise, like any other phase ("flc" above is a separate, independent H2O-CO2 fluid model, not tied to DEW)
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_DEW_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else{
			printf("\nsolid solution '%s' is not in the database\n",name);	}

		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
			// printf(" %+10.10f",SS_ref_db.gbase[j]);
		}
		store_FD_interactions(&SS_ref_db, FD);
		// printf("\n");
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}

	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    M    F    O    H    S    C    N   Cr\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};





/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_mtl_EM_function(	global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		//printf("%d %d %s...........\n",FD,EM_dataset,name);	
		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		if (strcmp( name, "g") == 0 ){
			SS_ref_db  = G_SS_mtl_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "fp") == 0){
			SS_ref_db  = G_SS_mtl_fp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "mpv") == 0){
			SS_ref_db  = G_SS_mtl_mpv_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "cpv") == 0){
			/* cpvm (Ca-perovskite) is this phase's defining endmember (gbase[2] carries
			   zero offset while every other endmember is penalized relative to it) -
			   CaO==0 means cpv has no reason to exist at all, unlike mtl_mpv where the
			   same endmember is only a minor admixture and gets a phase-internal pin. */
			if (z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mtl_cpv_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "crn") == 0){
			SS_ref_db  = G_SS_mtl_crn_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "cf") == 0){
			SS_ref_db  = G_SS_mtl_cf_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}		
		else if (strcmp( name, "nal") == 0){
			SS_ref_db  = G_SS_mtl_nal_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);		}
		else if (strcmp( name, "aki") == 0){
			SS_ref_db  = G_SS_mtl_aki_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ol") == 0){
			SS_ref_db  = G_SS_mtl_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "wad") == 0){
			SS_ref_db  = G_SS_mtl_wad_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}	
		else if (strcmp( name, "ring") == 0){
			SS_ref_db  = G_SS_mtl_ring_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
		else if (strcmp( name, "cpx") == 0){
			SS_ref_db  = G_SS_mtl_cpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "opx") == 0){
			if (z_b.P > 100.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mtl_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "hpx") == 0){
			SS_ref_db  = G_SS_mtl_hpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);}
	    else{
			printf("\nsolid solution '%s' is not in the database\n",name);	}	
		
		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
			// printf(" %+10.10f",SS_ref_db.gbase[j]);
		}
		store_FD_interactions(&SS_ref_db, FD);
		// printf("\n");
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}

	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S   A   C   M   F   N\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};



/**
  checks if it can satisfy the mass constraint
*/
SS_ref G_SS_mpe_EM_function(	global_variable 	 gv,
								SS_ref 				 SS_ref_db, 
								int 				 EM_dataset, 
								bulk_info 	 		 z_b, 
								char   				*name				){
									  
	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;	
					   
	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */
		
		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		if (strcmp( name, "liq") == 0){
			/* turn of liquid when T < 600°C) */
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db = G_SS_mpe_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "bi") == 0 ){
			/* biotite has K on the interlayer site for every endmember (phl/annm/obi/east/tbi/fbi/mmbi) - not a compositional variable, so there is no K-free corner at all. Whole-phase disable, same class as amp/mu/chl's H2O disable. */
			if (z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "fsp") == 0){
			/* an/san are bare pins but ab is fsp's unpinnable baseline (p[ab]=1-x0-x1) - if
			   CaO, K2O, AND Na2O are all 0 simultaneously there is no valid corner at all
			   (mole fractions always sum to 1), so disable the whole phase. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "plc") == 0){
			/* same ab/an/san shape as fsp - see fsp's guard above. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_plc_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "scp") == 0){
			if (z_b.bulk_rock[gv.CaO_id] == 0. || z_b.bulk_rock[gv.CO2_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0. || z_b.bulk_rock[gv.SiO2_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_scp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "g") == 0){
			SS_ref_db  = G_SS_mpe_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
        else if (strcmp( name, "ep") == 0 ){
			/* epidote group (cz/ep/fep) is unconditionally Ca-bearing (no Ca-free corner) - whole-phase disable, same as ig/mb/mp. */
			if (z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ep_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "ma") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ma_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "mu") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_mu_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "opx") == 0){
			SS_ref_db  = G_SS_mpe_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "sa") == 0){
			SS_ref_db  = G_SS_mpe_sa_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "cd") == 0){
			SS_ref_db  = G_SS_mpe_cd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "st") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_st_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "chl") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "ctd") == 0 ){
			// if no H2O, deactivate
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ctd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "sp") == 0){
			if (z_b.bulk_rock[gv.O_id] == 0.  || gv.mpSp == 1){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_sp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "ilm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.) || gv.mpIlm == 1){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);    }
		else if (strcmp( name, "ilmm") == 0){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)  || gv.mpIlm == 0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ilmm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.z_em[4] = 0.0;
				SS_ref_db.d_em[4] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[1][0] = 0.0;
				SS_ref_db.bounds_ref[1][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
				SS_ref_db.bounds_ref[3][0] = 0.0;
				SS_ref_db.bounds_ref[3][1] = 0.0;
			}    }
		else if (strcmp( name, "mt") == 0){
			/* mt (imt/dmt/usp): usp needs TiO2, imt/dmt need O (ferric Fe) - if NEITHER is
			   present no valid corner exists at all, same as mp. */
			if (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
            if ( (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.MnO_id] == 0.) || gv.mpSp == 0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_mt_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "occm") == 0){
            if (z_b.bulk_rock[gv.CO2_id] == 0.0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_occm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "fl") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_fl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "po") == 0){
            if ( z_b.bulk_rock[gv.S_id] == 0.0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_po_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "dio") == 0){
			/* dio (the jd-di/omphacite join) has NO endmember that is both Ca-free AND
			   Na-free - jd/acmm/jac need Na, di/hed/cfm need Ca, om needs both. If neither
			   oxide is present, no valid corner of this solid solution exists at all. */
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_dio_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "aug") == 0){
			SS_ref_db  = G_SS_mpe_aug_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "amp") == 0){
            if ( z_b.bulk_rock[gv.H2O_id] == 0.0 ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "oamp") == 0){
            if ( z_b.bulk_rock[gv.H2O_id] == 0.0 ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_oamp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
        else if (strcmp( name, "carp") == 0){
            if ( z_b.bulk_rock[gv.H2O_id] == 0.0 ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_carp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else if (strcmp( name, "DEW") == 0){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_DEW_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	    }
		else{
			printf("\nsolid solution '%s' is not in the database\n",name);	                    }	
		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
			// printf(" %+10.10f",SS_ref_db.gbase[j]);
		}
		store_FD_interactions(&SS_ref_db, FD);
		// printf("\n");
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}
	
	SS_ref_db.fbc = z_b.fbc;	
	
	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
		/* display Gibbs free energy of reference? */
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
		/* display Gibbs free energy of reference? */
		for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        /* display molar composition */
        printf(" S    A    C    M    F    K    N    T    O    Mn   H   CO   S\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};


/**
  "all" database (--rg=tc --db=all, EM_database==8): unifies solution-phase models from
  mp/mb/mbe/ig/igd/igad/um/ume/mpe. Each branch below reuses an EXISTING database's
  G_SS_<db>_<phase>_function and copies that same source database's whole-phase disable
  guard verbatim (see notes/all_database_dispatch_source_map.md for the per-phase source
  table this was derived from).
*/
SS_ref G_SS_all_EM_function(	global_variable 	 gv,
								SS_ref 				 SS_ref_db,
								int 				 EM_dataset,
								bulk_info 	 		 z_b,
								char   				*name				){

	double eps 		   	= gv.bnd_val;
	double P 			= SS_ref_db.P;
	double T 			= SS_ref_db.T;

	SS_ref_db.ss_flags[0]  = 1;

	/* Associate the right solid-solution data */
	for (int FD = 0; FD < gv.n_Diff; FD++){				/* cycle twice in order to get gb_P_eps to calculate densities later on */

		SS_ref_db.P = P + gv.gb_P_eps*gv.pdev[0][FD];
		SS_ref_db.T = T + gv.gb_T_eps*gv.pdev[1][FD];

		/* liq (4 citation variants: igd/mb/mpe/ig) */
		if (strcmp( name, "liq_S26") == 0 ){
			SS_ref_db  = G_SS_igd_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "liq_G16") == 0 ){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "liq_W14") == 0 ){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "liq_G25w") == 0 ){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "liqmn_R27") == 0 ){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igmn_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* fsp (2 citation variants: mpe/igd) */
		else if (strcmp( name, "fsp_H22") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "fsp_H22op") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igd_fsp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* g (4 citation variants: ig/mpe/um/igd) */
		else if (strcmp( name, "g_W24") == 0 ){
			if (z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "g_W14") == 0 ){
			SS_ref_db  = G_SS_mpe_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "g_H18") == 0 ){
			SS_ref_db  = G_SS_um_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "g_T21") == 0 ){
			if (z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igd_g_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* opx (3 citation variants: ig/mpe/igd) */
		else if (strcmp( name, "opx_W24") == 0 ){
			SS_ref_db  = G_SS_ig_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (gv.limitCaOpx == 1){ SS_ref_db.bounds_ref[2][1] =  gv.CaOpxLim - eps;          }}
		else if (strcmp( name, "opx_W14") == 0 ){
			SS_ref_db  = G_SS_mpe_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "opx_T21") == 0 ){
			SS_ref_db  = G_SS_igd_opx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (gv.limitCaOpx == 1){ SS_ref_db.bounds_ref[2][1] =  gv.CaOpxLim - eps;          }}

		/* ol (2 citation variants: igad/mb) */
		else if (strcmp( name, "ol_H18") == 0 ){
			SS_ref_db  = G_SS_igad_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ol_H11") == 0 ){
			SS_ref_db  = G_SS_mb_ol_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* ilm (3 citation variants: ig/mb/igd) */
		else if (strcmp( name, "ilm_W24") == 0 ){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.z_em[4] = 0.0;
				SS_ref_db.d_em[4] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
				SS_ref_db.bounds_ref[3][0] = 0.0;
				SS_ref_db.bounds_ref[3][1] = 0.0;
			}	}
		else if (strcmp( name, "ilm_W00") == 0 ){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ilm_T21") == 0 ){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igd_ilm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* spl (2 citation variants: ume/mb) */
		else if (strcmp( name, "spl_T21") == 0 ){
			SS_ref_db  = G_SS_ume_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "spl_W02") == 0 ){
			if (z_b.bulk_rock[gv.O_id] != 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_spl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* bi (2 citation variants: ig/mpe) */
		else if (strcmp( name, "bi_G25") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.K2O_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			if (gv.ig_ed == 0){
				SS_ref_db  = G_SS_ig_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			}
			else {
				SS_ref_db  = G_SS_ig_bi_ed_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}}
		else if (strcmp( name, "bi_W14") == 0 ){
			if (z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* cd (2 citation variants: ig/mpe) */
		else if (strcmp( name, "cd_G25") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.  || z_b.bulk_rock[gv.Al2O3_id] == 0. ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_cd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "cd_W14") == 0 ){
			SS_ref_db  = G_SS_mpe_cd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* fl (3 citation variants: ig/um/mpe) */
		else if (strcmp( name, "fl_G25") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_ig_fl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "fl_EF21") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_fluid_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "fl_H03") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_fl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}

		/* non-collision tokens (bare phase name, single source db each) */
		else if (strcmp( name, "ep_H11") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ep_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ma_W14") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ma_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "mu_W14") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_mu_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "sa_W14") == 0 ){
			SS_ref_db  = G_SS_mpe_sa_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "st_W14") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_st_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "chl_W14") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_chl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ctd_W14") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ctd_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "sp_W02") == 0 ){
			if (z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_sp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "mt_W00") == 0 ){
			if (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			if (z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.MnO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mp_mt_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ilmm_W14") == 0 ){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_ilmm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[1][0] = 0.0;
				SS_ref_db.bounds_ref[1][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
			}	}
		else if (strcmp( name, "ilmmn_W14") == 0 ){
			if ((z_b.bulk_rock[gv.TiO2_id] == 0. && z_b.bulk_rock[gv.O_id] == 0.)){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_ilmm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);
			if (z_b.bulk_rock[gv.TiO2_id] == 0.){
				SS_ref_db.z_em[0] = 0.0;
				SS_ref_db.d_em[0] = 1.0;
				SS_ref_db.z_em[1] = 0.0;
				SS_ref_db.d_em[1] = 1.0;
				SS_ref_db.z_em[3] = 0.0;
				SS_ref_db.d_em[3] = 1.0;
				SS_ref_db.z_em[4] = 0.0;
				SS_ref_db.d_em[4] = 1.0;
				SS_ref_db.bounds_ref[0][0] = 0.0;
				SS_ref_db.bounds_ref[0][1] = 0.0;
				SS_ref_db.bounds_ref[1][0] = 0.0;
				SS_ref_db.bounds_ref[1][1] = 0.0;
				SS_ref_db.bounds_ref[2][0] = 0.0;
				SS_ref_db.bounds_ref[2][1] = 0.0;
				SS_ref_db.bounds_ref[3][0] = 0.0;
				SS_ref_db.bounds_ref[3][1] = 0.0;
			}	}
		else if (strcmp( name, "amp_G16") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "dio_G16") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_dio_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "aug_G16") == 0 ){
			SS_ref_db  = G_SS_mb_aug_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "abc_H11") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_abc_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ta_EF21") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_ta_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "oamp_D12") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mb_oamp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "DEW_S24") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_DEW_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "cpx_W24") == 0 ){
			SS_ref_db  = G_SS_ig_cpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "cpx_T21") == 0 ){
			SS_ref_db  = G_SS_igd_cpx_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "fper") == 0 ){
			SS_ref_db  = G_SS_ig_fper_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "lct_W24") == 0 ){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_lct_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "mel_W24") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_mel_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "nph_W24") == 0 ){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_nph_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "kals_W24") == 0 ){
			if (z_b.bulk_rock[gv.Na2O_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_kals_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "br_E13") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_br_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "ch_EF21") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_ch_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "atg_EF21") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_atg_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "spi_W02") == 0 ){
			SS_ref_db  = G_SS_um_spi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "po_E10") == 0 ){
			if (z_b.bulk_rock[gv.S_id] != 0. && z_b.bulk_rock[gv.O_id] != 0.){
				SS_ref_db.ss_flags[0]  = 1;
			}
			else{
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_po_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "anth_D07") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_um_anth_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "occm_F11") == 0 ){
			if (z_b.bulk_rock[gv.CO2_id] == 0.0){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_occm_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "carp_W14") == 0 ){
			if ( z_b.bulk_rock[gv.H2O_id] == 0.0 ){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_carp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "plc_B05") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0. && z_b.bulk_rock[gv.K2O_id] == 0. && z_b.bulk_rock[gv.Na2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_plc_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "scp_K04") == 0 ){
			if (z_b.bulk_rock[gv.CaO_id] == 0. || z_b.bulk_rock[gv.CO2_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0. || z_b.bulk_rock[gv.SiO2_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_mpe_scp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "liq_H26") == 0 ){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igaw_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "liq_W24d") == 0 ){
			if ( T < gv.min_melt_T){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igad_liq_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "bi_H26") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.K2O_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igaw_bi_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "amp_H26") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0. || z_b.bulk_rock[gv.Al2O3_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igaw_amp_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else if (strcmp( name, "fl_H26") == 0 ){
			if (z_b.bulk_rock[gv.H2O_id] == 0.){
				SS_ref_db.ss_flags[0]  = 0;
			}
			SS_ref_db  = G_SS_igaw_fl_function(SS_ref_db, gv.research_group, EM_dataset, gv.len_ox, z_b, eps);	}
		else{
			printf("\nsolid solution '%s' is not in the database\n",name);	}

		for (int j = 0; j < SS_ref_db.n_em; j++){
			SS_ref_db.mu_array[FD][j] = SS_ref_db.gbase[j];
		}
		store_FD_interactions(&SS_ref_db, FD);
	}

	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
	}

	/* Calculate the number of atoms in the bulk-rock composition */
	double fbc     = 0.0;
	for (int i = 0; i < gv.len_ox; i++){
		fbc += z_b.bulk_rock[i]*z_b.apo[i];
	}

	/* get the numer of atoms per endmember, needed to update normalization factor for liquid */
	for (int i = 0; i < SS_ref_db.n_em; i++){
		SS_ref_db.ape[i] = 0.0;
		for (int j = 0; j < gv.len_ox; j++){
			SS_ref_db.ape[i] += SS_ref_db.Comp[i][j]*z_b.apo[j];
		}
	}

	SS_ref_db.fbc = z_b.fbc;

	if (gv.verbose == 1){
		printf(" %4s:\n",name);
        printf("----\n");
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %12s",SS_ref_db.EM_list[j]);
		}
		printf("\n");
        for (int j = 0; j < SS_ref_db.n_em; j++){
			printf(" %+12.5f",SS_ref_db.gbase[j]);
		}
		printf("\n");

        printf(" S    A    C    M    F    K    N    T    O    Mn   Cr   H   CO   S\n");
        for (int i = 0; i < SS_ref_db.n_em; i++){
            for (int j = 0; j < gv.len_ox; j++){
                printf(" %+.1f",SS_ref_db.Comp[i][j]);
            }
            printf("\n");
        }
        printf("\n");

	}

	return SS_ref_db;
};
