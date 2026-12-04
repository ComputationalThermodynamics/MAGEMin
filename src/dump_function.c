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
 The goal is to retrieve logged data and dump them into      
 files to track the behaviour of the solver                  
 This should be used in production runs as dumping files to  
 disk will drastically slow down the performances            
                                                             
 TRACKED DOWN DATA:                                          
  - Execution time per function                      
  - Residual                                                                                                     
*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <complex.h> 
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>

#ifdef USE_MPI
	#include "mpi.h"
#endif
#include "MAGEMin.h"
#include "gem_function.h"
#include "all_solution_phases.h"
#include "TC_database/DEW_aq_solver.h"
#include "toolkit.h"
#include "ss_min_function.h"
#include "TC_database/objective_functions.h"
#include "TC_database/NLopt_opt_function.h"
#include "TC_database/NS_opt_function.h"
#include "SB_database/sb_objective_functions.h"
#include "SB_database/SB_NLopt_opt_function.h"
#include "GH_database/gh_objective_functions.h"
#include "GH_database/GH_NLopt_opt_function.h"
#include "BR_database/br_objective_functions.h"
#include "BR_database/BR_NLopt_opt_function.h"

/**
  Initialize dumping function by creating needed files
*/
void dump_init(global_variable gv){
	FILE *loc_min;
	char 	out_lm[255];
	struct 	stat st = {0};
	int 	rank, numprocs;
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	if (stat(gv.outpath, &st) == -1) {
    	mkdir(gv.outpath, 0700);
	}

	/** THERMOCALC-LIKE OUTPUT **/
	if (gv.verbose == 1 && gv.output_matlab == 0){
		sprintf(out_lm,	"%s_thermocalc_style_output.txt"		,gv.outpath); 
		loc_min 	= fopen(out_lm, 	"w"); 
		fprintf(loc_min, "\n");
		fclose(loc_min);	
	}
	/** OUTPUT FOR MATLAB, print out wt and mol fractions instead of TC atom basis **/
	if (gv.output_matlab >= 1){
		#ifdef USE_MPI
			if (numprocs==1){	sprintf(out_lm,	"%s_matlab_output.txt"		,gv.outpath); 		}
			else 			{	sprintf(out_lm,	"%s_matlab_output.%i.txt"	,gv.outpath, rank); }
		#else
			sprintf(out_lm,	"%s_matlab_output.txt"		,gv.outpath);
		#endif

		loc_min 	= fopen(out_lm, 	"w"); 
		fprintf(loc_min, "\n");
		fclose(loc_min);
	}

	if (gv.verbose == 0){
		/**GUI OUTPUT **/
		#ifdef USE_MPI
			if (numprocs==1){	sprintf(out_lm,	"%s_gui_output.txt"		,gv.outpath); 		}
			else 			{	sprintf(out_lm,	"%s_gui_output.%i.txt"	,gv.outpath, rank); }
		#else
			sprintf(out_lm,	"%s_gui_output.txt"		,gv.outpath);
		#endif

		loc_min 	= fopen(out_lm, 	"w"); 
		fprintf(loc_min, "// {number status[] P[kbar] T[C] G_sys[kJ/mol] BR_norm[wt] Gamma[kJ/mol] Vp[km/s] Vs[km/s] entropy[kJ/K/mol]} nextline {Phase[name] mode[wt] density[kg.m-3] x-eos}\n");
		fclose(loc_min);	
	}
}


void reset_output_struct(		global_variable 	 gv,
								bulk_info 	 		 z_b,
								stb_system  		*sp		){

	int nox  = gv.len_ox;
	int i, j, k, m, n, em_id, ph_id, pc_id;
	double sum_Molar_mass_bulk;

	strcpy(sp[0].MAGEMin_ver,gv.version);	
	strcpy(sp[0].database,gv.db);
	if (gv.EM_dataset == 62){	
		strcpy(sp[0].dataset,"tc_ds62");	
	}
	else if (gv.EM_dataset == 633){	
		strcpy(sp[0].dataset,"tc_ds633");	
	}
	else if (gv.EM_dataset == 634){		
		strcpy(sp[0].dataset,"tc_ds634");	
	}
	else if (gv.EM_dataset == 635){		
		strcpy(sp[0].dataset,"tc_ds635");	
	}
	else if (gv.EM_dataset == 636){		
		strcpy(sp[0].dataset,"tc_ds636");	
	}

	sp[0].bulk_res_norm 		 = gv.BR_norm;
	sp[0].n_iterations 		     = gv.global_ite;
	sp[0].status 		         = gv.status;
	
	sp[0].nOx					 = gv.len_ox;
	sp[0].rho					 = gv.system_density;
	sp[0].fO2					 = log10(gv.system_fO2);
	sp[0].dQFM					 = log10(gv.system_deltaQFM);
	sp[0].aH2O					 = gv.system_aH2O;
	sp[0].aSiO2					 = gv.system_aSiO2;
	sp[0].aTiO2					 = gv.system_aTiO2;
	sp[0].aAl2O3				 = gv.system_aAl2O3;
	sp[0].aMgO					 = gv.system_aMgO;
	sp[0].aFeO				 	 = gv.system_aFeO;
	strcpy(sp[0].buffer,gv.buffer);	

	sp[0].buffer_n				 = gv.buffer_n;

	sp[0].alpha				 	 = gv.system_expansivity;
	sp[0].beta				 	 = gv.system_compressibility*10.;
	sp[0].V				 	 	 = gv.system_volume_cm3mol;	
	sp[0].V_cm3				 	 = gv.system_volume*1e6;	
	sp[0].cp				 	 = gv.system_cp;	
	sp[0].entropy				 = gv.system_entropy;
	sp[0].enthalpy				 = gv.system_enthalpy;
	sp[0].system_oxygen			 = 0.0;
	sp[0].Fe3_Fe2_ratio			 = 0.0;

	if (gv.O_id != -1 && gv.FeO_id != -1 && z_b.bulk_rock[gv.O_id] != 0.0){
		double buffer_mol    = 0.0;
		int    buffer_active = 0;
		for (int ii = 0; ii < gv.len_pp; ii++){
			if (gv.pp_flags[ii][1] == 1 && gv.pp_flags[ii][4] == 1){
				buffer_active = 1;
				buffer_mol    = gv.pp_n_mol[ii];
				break;
			}
		}
		if (buffer_active == 0){
			sp[0].system_oxygen = z_b.bulk_rock[gv.O_id];
			sp[0].Fe3_Fe2_ratio = z_b.bulk_rock[gv.O_id]*2.0/(z_b.bulk_rock[gv.FeO_id] + z_b.bulk_rock[gv.O_id]*2.0);	
		}
		else{
			sp[0].system_oxygen = z_b.bulk_rock[gv.O_id] - buffer_mol;
			sp[0].Fe3_Fe2_ratio = sp[0].system_oxygen*2.0/(z_b.bulk_rock[gv.FeO_id] + sp[0].system_oxygen*2.0);
		}
	}

	sp[0].bulkMod				 = gv.system_bulkModulus;
	sp[0].shearMod				 = gv.system_shearModulus;
	sp[0].Vp					 = gv.system_Vp;
	sp[0].Vs					 = gv.system_Vs;

	sp[0].bulkModulus_M  		 = gv.melt_bulkModulus,
	sp[0].bulkModulus_S  		 = gv.solid_bulkModulus,
	sp[0].shearModulus_S  		 = gv.solid_shearModulus,
	sp[0].Vp_S  		 		 = gv.solid_Vp,
	sp[0].Vs_S  		 		 = gv.solid_Vs,

	sp[0].G = 0.0;

	sp[0].P 			 		 = z_b.P;
	sp[0].T 			 		 = z_b.T;
	sp[0].X 			 		 = 1.0;
	
	sum_Molar_mass_bulk = 0.0;
	sp[0].M_sys  		= 0.0;
	for (i = 0; i < nox; i++){

		sp[0].bulk_S[i] 	 		 = 0.0;
		sp[0].bulk_S_wt[i] 	 		 = 0.0;
		sp[0].bulk_M[i] 	 		 = 0.0;
		sp[0].bulk_M_wt[i] 	 		 = 0.0;
		sp[0].bulk_F[i] 	 		 = 0.0;
		sp[0].bulk_F_wt[i] 	 		 = 0.0;
	}

	sp[0].n_ph			 		 = gv.n_phase;
	sp[0].n_PP			 		 = 0;
	sp[0].n_SS			 		 = 0;
	sp[0].n_mSS			 		 = 0;
	sp[0].frac_S				 = 0.0;
	sp[0].frac_M				 = 0.0;
	sp[0].frac_F				 = 0.0;
	sp[0].frac_S_wt				 = 0.0;
	sp[0].frac_M_wt				 = 0.0;
	sp[0].frac_F_wt				 = 0.0;
	sp[0].frac_S_vol			 = 0.0;
	sp[0].frac_M_vol			 = 0.0;
	sp[0].frac_F_vol			 = 0.0;
	sp[0].entropy_S				 = 0.0;
	sp[0].entropy_M				 = 0.0;
	sp[0].entropy_F				 = 0.0;
	sp[0].rho_S				 	 = 0.0;
	sp[0].rho_M				 	 = 0.0;
	sp[0].rho_F				 	 = 0.0;
	sp[0].cp_wt					 = 0.0;
	sp[0].s_cp					 = 0.0;
};


void mSS_output_struct(			global_variable 	 gv,
								simplex_data	    *splx_data,
								bulk_info 	 		 z_b,

								PP_ref 				*PP_ref_db,
								SS_ref 				*SS_ref_db,
								csd_phase_set  		*cp,
								stb_system  		*sp
){
	PC_type 				PC_read[gv.len_ss];
	P2X_type 				P2X_read[gv.len_ss];

	if (strcmp(gv.research_group, "tc") 	== 0 ){
		TC_PC_init(	    		PC_read,
								gv			);
		TC_P2X_init(			P2X_read,
								gv								);		
	}
	else if (strcmp(gv.research_group, "sb") 	== 0 ){
		SB_PC_init(	    		PC_read,
								gv			);
	}
	else if (strcmp(gv.research_group, "gh") 	== 0 ){
		GH_PC_init(	    		PC_read,
								gv			);
		GH_P2X_init(	    	P2X_read,
								gv			);
	}
	else if (strcmp(gv.research_group, "br") 	== 0 ){
		BR_PC_init(	    		PC_read,
								gv			);
		BR_P2X_init(	    	P2X_read,
								gv			);
	}

	int nox  = gv.len_ox;
	int i, j, k, m, n, em_id, ph_id, pc_id;
	

	/* get LP assemblage - This routine retrieves the information of the solution phases and pure phase as computed at equilibrium -> to be used as initial guess */
	m = 0;
	simplex_data *d  = (simplex_data *) splx_data;
	int 	n_lp = (gv.fn_from_state == 1) ? 0 : d->n_Ox;

	for (i = 0; i < n_lp; i++){
		ph_id 		= d->ph_id_A[i][1];


		if (d->ph_id_A[i][0] == 0){			/* if phase is a fake oxide (This may happen for extremely reduced composition systems) */
			for (int j = 0; j < gv.len_ox; j++){
				sp[0].mSS[m].comp_Ppc[j] = 0.0;
			}
			sp[0].mSS[m].comp_Ppc[i]	 = 1.0;

			sp[0].mSS[m].G_Ppc 	= 0.0;
			sp[0].mSS[m].DF_Ppc = 0.0;;

			strcpy(sp[0].mSS[m].info,"lpig");
			strcpy(sp[0].mSS[m].ph_type,"fo");
			strcpy(sp[0].mSS[m].ph_name,"F.OX");
			sp[0].mSS[m].ph_id 		= i;
			sp[0].mSS[m].nOx 		= gv.len_ox;
			sp[0].mSS[m].n_xeos		= 0;
			sp[0].mSS[m].n_em 		= 0;

			sp[0].n_mSS += 1;
			m += 1;
		}			
		if (d->ph_id_A[i][0] == 1){			/* if phase is a pure species */
			for (int j = 0; j < gv.len_ox; j++){
				sp[0].mSS[m].comp_Ppc[j] = PP_ref_db[ph_id].Comp[j]*PP_ref_db[ph_id].factor;
			}

			sp[0].mSS[m].G_Ppc 	= PP_ref_db[ph_id].gbase*PP_ref_db[ph_id].factor;
			sp[0].mSS[m].DF_Ppc = sp[0].mSS[m].G_Ppc;
			for (int j = 0; j < gv.len_ox; j++) {
				sp[0].mSS[m].DF_Ppc -= sp[0].mSS[m].comp_Ppc[j] *gv.gam_tot[j];
			}

			strcpy(sp[0].mSS[m].info,"lpig");
			strcpy(sp[0].mSS[m].ph_type,"pp");
			strcpy(sp[0].mSS[m].ph_name,gv.PP_list[ph_id]);
			sp[0].mSS[m].ph_id 		= ph_id;
			sp[0].mSS[m].nOx 		= gv.len_ox;
			sp[0].mSS[m].n_xeos		= 0;
			sp[0].mSS[m].n_em 		= 0;

			sp[0].n_mSS += 1;
			m += 1;
		}
		else if (d->ph_id_A[i][0] == 2 && strcmp(gv.research_group, "tc") 	== 0 ){ 		/* pure endmembers as solution phase */
			em_id 					= d->ph_id_A[i][3];

			for (j = 0; j < SS_ref_db[ph_id].n_em; j++) {	
				SS_ref_db[ph_id].p[j] = gv.em2ss_shift;
			}
			SS_ref_db[ph_id].p[em_id] = 1.0 - gv.em2ss_shift*SS_ref_db[ph_id].n_em;
			
			(*P2X_read[ph_id])(		&SS_ref_db[ph_id],
									gv.bnd_val					);

			/* get unrotated gbase */
			SS_ref_db[ph_id] = non_rot_hyperplane(	gv, 
													SS_ref_db[ph_id]			);

			if (strcmp(gv.research_group, "tc") 	== 0 ){
				SS_ref_db[ph_id] = PC_function(				gv,
															PC_read,
															SS_ref_db[ph_id],
															z_b,
															ph_id 		);
			}
			else if (strcmp(gv.research_group, "sb") 	== 0 ){
				SS_ref_db[ph_id] = SB_PC_function(			gv,
															PC_read,
															SS_ref_db[ph_id],
															z_b,
															ph_id 		);
			}
			else if (strcmp(gv.research_group, "gh") 	== 0 ){
				SS_ref_db[ph_id] = GH_PC_function(			gv,
															PC_read,
															SS_ref_db[ph_id],
															z_b,
															ph_id 		);
			}

			for (j = 0; j < gv.len_ox; j++){
				sp[0].mSS[m].comp_Ppc[j] = SS_ref_db[ph_id].ss_comp[j]*SS_ref_db[ph_id].factor;
			}
											
			sp[0].mSS[m].G_Ppc 	= SS_ref_db[ph_id].df;
			sp[0].mSS[m].DF_Ppc = SS_ref_db[ph_id].df;
			for (j = 0; j < gv.len_ox; j++) {
				sp[0].mSS[m].DF_Ppc -= sp[0].mSS[m].comp_Ppc[j]*gv.gam_tot[j];
			}

			strcpy(sp[0].mSS[m].info,"lpig");
			strcpy(sp[0].mSS[m].ph_type,"ss_em");
			strcpy(sp[0].mSS[m].ph_name,gv.SS_list[ph_id]);
			sp[0].mSS[m].ph_id 		= ph_id;
			sp[0].mSS[m].em_id 		= em_id;
			sp[0].mSS[m].nOx 		= gv.len_ox;
			sp[0].mSS[m].n_xeos		= SS_ref_db[ph_id].n_xeos;
			sp[0].mSS[m].n_em 		= SS_ref_db[ph_id].n_em;

			for (j = 0; j < SS_ref_db[ph_id].n_em; j++){
				sp[0].mSS[m].p_Ppc[j] 	= SS_ref_db[ph_id].p[j];
				sp[0].mSS[m].mu_Ppc[j] 	= SS_ref_db[ph_id].mu[j]*SS_ref_db[ph_id].z_em[j];
			}
			for (j = 0; j < SS_ref_db[ph_id].n_xeos; j++){
				sp[0].mSS[m].xeos_Ppc[j] = SS_ref_db[ph_id].iguess[j];	
			}

			sp[0].n_mSS += 1;
			m += 1;
		}
		else if (d->ph_id_A[i][0] == 3){				/* solution phase */
			pc_id 					= d->ph_id_A[i][3];

			/* solution phase */
			if (d->ph_id_A[i][0] == 3 && d->stage[i] == 1){
				pc_id 					= d->ph_id_A[i][3];

				for (int ii = 0; ii < SS_ref_db[ph_id].n_xeos; ii++){
					SS_ref_db[ph_id].iguess[ii]  = SS_ref_db[ph_id].xeos_Ppc[pc_id][ii];
				}
			}
			if (d->ph_id_A[i][0] == 3 && d->stage[i] == 0){
				pc_id 					= d->ph_id_A[i][3];

				for (int ii = 0; ii < SS_ref_db[ph_id].n_xeos; ii++){
					SS_ref_db[ph_id].iguess[ii]  = SS_ref_db[ph_id].xeos_pc[pc_id][ii];
				}
			}
			
			/* get unrotated gbase */
			SS_ref_db[ph_id] = non_rot_hyperplane(	gv, 
													SS_ref_db[ph_id]			);

			if (strcmp(gv.research_group, "tc") 	== 0 ){
				SS_ref_db[ph_id] = PC_function(				gv,
															PC_read,
															SS_ref_db[ph_id],
															z_b,
															ph_id 		);
			}
			else if (strcmp(gv.research_group, "sb") 	== 0 ){
				SS_ref_db[ph_id] = SB_PC_function(			gv,
															PC_read,
															SS_ref_db[ph_id],
															z_b,
															ph_id 		);
			}
			else if (strcmp(gv.research_group, "gh") 	== 0 ){
				SS_ref_db[ph_id] = GH_PC_function(			gv,
															PC_read,
															SS_ref_db[ph_id],
															z_b,
															ph_id 		);
			}
			else if (strcmp(gv.research_group, "br") 	== 0 ){
				SS_ref_db[ph_id] = BR_PC_function(			gv,
															PC_read,
															SS_ref_db[ph_id],
															z_b,
															ph_id 		);
			}

			for (j = 0; j < gv.len_ox; j++){
				sp[0].mSS[m].comp_Ppc[j] = SS_ref_db[ph_id].ss_comp[j]*SS_ref_db[ph_id].factor;
			}

			sp[0].mSS[m].G_Ppc 	= SS_ref_db[ph_id].df;
			sp[0].mSS[m].DF_Ppc = SS_ref_db[ph_id].df;
			for (j = 0; j < gv.len_ox; j++) {
				sp[0].mSS[m].DF_Ppc -= sp[0].mSS[m].comp_Ppc[j]*gv.gam_tot[j];
			}

			strcpy(sp[0].mSS[m].info,"lpig");
			strcpy(sp[0].mSS[m].ph_type,"ss");
			strcpy(sp[0].mSS[m].ph_name,gv.SS_list[ph_id]);
			sp[0].mSS[m].ph_id 		= ph_id;
			sp[0].mSS[m].nOx 		= gv.len_ox;
			sp[0].mSS[m].n_xeos		= SS_ref_db[ph_id].n_xeos;
			sp[0].mSS[m].n_em 		= SS_ref_db[ph_id].n_em;

			for (int j = 0; j < SS_ref_db[ph_id].n_em; j++){
				sp[0].mSS[m].p_Ppc[j] 	= SS_ref_db[ph_id].p[j];
				sp[0].mSS[m].mu_Ppc[j] 	= SS_ref_db[ph_id].mu[j]*SS_ref_db[ph_id].z_em[j];
			}
			for (int j = 0; j < SS_ref_db[ph_id].n_xeos; j++){
				sp[0].mSS[m].xeos_Ppc[j] = SS_ref_db[ph_id].iguess[j];	
			}

			sp[0].n_mSS += 1;
			m += 1;
		}
	}

	/* copy metastable phases to sb structure */
	int n_xeos, n_em;
	for (int i = 0; i < gv.len_ss; i++){
		if (SS_ref_db[i].ss_flags[0] == 1){
			if (strcmp(gv.SS_list[i], "DEW") == 0 || strcmp(gv.SS_list[i], "DEW_S24") == 0){ continue; }

			n_em 	 = SS_ref_db[i].n_em;
			n_xeos 	 = SS_ref_db[i].n_xeos;
			for (int l = 0; l < SS_ref_db[i].tot_Ppc; l++){
				if (SS_ref_db[i].info_Ppc[l] == 9 && m < gv.max_n_mSS){

					sp[0].n_mSS += 1;
					strcpy(sp[0].mSS[m].info,"ppc");
					strcpy(sp[0].mSS[m].ph_type,"ss");
					strcpy(sp[0].mSS[m].ph_name,gv.SS_list[i]);
					sp[0].mSS[m].ph_id 		= i;
					sp[0].mSS[m].nOx 		= gv.len_ox;
					sp[0].mSS[m].n_xeos		= n_xeos;
					sp[0].mSS[m].n_em 		= n_em;

					sp[0].mSS[m].G_Ppc 		= SS_ref_db[i].G_Ppc[l];

					sp[0].mSS[m].DF_Ppc = SS_ref_db[i].G_Ppc[l];
					for (int j = 0; j < gv.len_ox; j++) {
						sp[0].mSS[m].DF_Ppc -= SS_ref_db[i].comp_Ppc[l][j]*gv.gam_tot[j];
					}

					for (int j = 0; j < gv.len_ox; j++){
						sp[0].mSS[m].comp_Ppc[j] = SS_ref_db[i].comp_Ppc[l][j];
					}
					for (int j = 0; j < n_em; j++){
						sp[0].mSS[m].p_Ppc[j] 	= SS_ref_db[i].p_Ppc[l][j];
						sp[0].mSS[m].mu_Ppc[j] 	= SS_ref_db[i].mu_Ppc[l][j];
					}
					for (int j = 0; j < n_xeos; j++){
						sp[0].mSS[m].xeos_Ppc[j] 	= SS_ref_db[i].xeos_Ppc[l][j];
					}
					
					m += 1;
				}
			}

		}
	}
	if (m >= gv.max_n_mSS){
		printf("WARNING: maximum number of metastable pseudocompounds has been reached, increase the value in tc_gss_init_function.c (SP_INIT_function)\n");
	}

}

/**
	calibration_output_struct

	Only runs when gv.calibration == 1 (default 0, off). For every solution phase model
	that is structurally feasible for the current bulk (SS_ref_db[i].ss_flags[0] == 1) --
	a strictly broader set than the final stable assemblage, and not limited to the
	narrow near-hyperplane window mSS_output_struct's own near-miss loop uses -- this
	locally minimizes from ~n_em starting points, sampled by even stride across that
	model's full tot_Ppc pseudocompound list (not just the best point, and not a fixed
	percentage: the sample count tracks each model's own compositional dimensionality).
	The best (lowest driving force) of those converged local minima is kept.

	That candidate is then checked against every phase already in the FINAL stable
	assemblage (cp[j].ss_flags[1] == 1, not ss_flags[0] which only means "considered
	during search") of the SAME model: if its compositional variables are within
	gv.PC_min_dist * gv.SS_PC_stp[i] * sqrt(n_xeos) of an already-stable instance (the
	same scale-aware distance metric phase_update_function.c already uses for a related
	purpose), it is rejected as a redundant rediscovery of that stable phase. Otherwise
	it is APPENDED to sp[0].mSS[] (mSS_output_struct itself is never modified -- this is
	strictly additive, continuing whatever m/n_mSS it already left), tagged
	info="calib" so callers can tell these apart from mSS_output_struct's own "lpig"
	(LP-levelling-basis warm-start) and "ppc" (near-miss) entries. A kept result whose
	OWN model is already stable elsewhere in the assemblage under a different
	composition is intentionally NOT rejected -- that is precisely the case (a second,
	distinct local minimum of an already-stable model) that signals a nearby solvus.

	Self-contained: builds its own local SS_objective/NLopt_opt/PC_read/P2X_read tables
	(same research-group-branching pattern ComputeEquilibrium_Point and
	mSS_output_struct already use), rather than threading them through
	fill_output_struct's signature -- keeps this an additive, low-risk change with no
	existing function signature touched except the one new call site in
	fill_output_struct.
*/
void calibration_output_struct(		global_variable 	 gv,
										bulk_info 	 		 z_b,
										SS_ref 				*SS_ref_db,
										csd_phase_set  		*cp,
										stb_system  		*sp
){
	obj_type 				SS_objective[gv.len_ss];
	PC_type 				PC_read[gv.len_ss];
	P2X_type 				P2X_read[gv.len_ss];
	NLopt_type 				NLopt_opt[gv.len_ss];
	int 					has_p2x = 0;

	if (strcmp(gv.research_group, "tc") 	== 0 ){
		TC_SS_objective_init_function(		SS_objective,	gv	);
		TC_NLopt_opt_init(					NLopt_opt,		gv	);
		TC_PC_init(							PC_read,		gv	);
		TC_P2X_init(						P2X_read,		gv	);
		has_p2x = 1;
	}
	else if (strcmp(gv.research_group, "sb") 	== 0 ){
		SB_SS_objective_init_function(		SS_objective,	gv	);
		SB_NLopt_opt_init(					NLopt_opt,		gv	);
		SB_PC_init(							PC_read,		gv	);
	}
	else if (strcmp(gv.research_group, "gh") 	== 0 ){
		GH_SS_objective_init_function(		SS_objective,	gv	);
		GH_NLopt_opt_init(					NLopt_opt,		gv	);
		GH_PC_init(							PC_read,		gv	);
		GH_P2X_init(						P2X_read,		gv	);
		has_p2x = 1;
	}
	else if (strcmp(gv.research_group, "br") 	== 0 ){
		BR_SS_objective_init_function(		SS_objective,	gv	);
		BR_NLopt_opt_init(					NLopt_opt,		gv	);
		BR_PC_init(							PC_read,		gv	);
	}

	gv.ns_tol    = fmin(gv.ns_tol,    1e-12);
	gv.ns_tol_pg = fmin(gv.ns_tol_pg, 1e-9);
	int ns_only  = (gv.ss_solver == 1 && gv.solver == 0);

	int m = sp[0].n_mSS;		/* continue directly from wherever mSS_output_struct left off */

	for (int i = 0; i < gv.len_ss; i++){
		if (SS_ref_db[i].ss_flags[0] != 1 && SS_ref_db[i].ss_flags[3] != 1){ continue; }
		if (m >= gv.max_n_mSS){ break; }

		int n_em   = SS_ref_db[i].n_em;
		int n_xeos = SS_ref_db[i].n_xeos;
		int tot    = SS_ref_db[i].tot_Ppc;
		int use_em = (tot <= 0 && has_p2x == 1 && P2X_read[i] != NULL);
		if ((tot <= 0 && use_em == 0) || n_em <= 0 || n_xeos <= 0){ continue; }

		int n_act  = 0;
		for (int e = 0; e < n_em; e++){ if (SS_ref_db[i].z_em[e] == 1.0){ n_act += 1; } }
		if (use_em == 1 && n_act == 0){ continue; }

		int stride = (use_em == 1) ? 1 : tot / n_em;
		if (stride < 1){ stride = 1; }
		int n_try  = (use_em == 1) ? n_em : tot;

		int    best_found = 0;
		double best_df    = 0.0;
		double best_xeos[n_xeos];
		double best_comp[gv.len_ox];
		double best_p[n_em];
		double best_mu[n_em];

		if (use_em == 1 && n_act == 1){
			int e = 0;
			for (int k = 0; k < n_em; k++){ if (SS_ref_db[i].z_em[k] == 1.0){ e = k; } }
			for (int jj = 0; jj < n_em; jj++){ SS_ref_db[i].p[jj] = (jj == e) ? 1.0 : 0.0; }
			(*P2X_read[i])(&SS_ref_db[i], gv.bnd_val);
			double factor = z_b.fbc/SS_ref_db[i].ape[e];
			double df 	  = SS_ref_db[i].gbase[e];
			for (int j = 0; j < gv.len_ox; j++){ df -= SS_ref_db[i].Comp[e][j]*gv.gam_tot[j]; }
			best_found = 1;
			best_df    = df*factor;
			for (int k = 0; k < n_xeos; k++){ best_xeos[k] = isfinite(SS_ref_db[i].iguess[k]) ? SS_ref_db[i].iguess[k] : 0.0; }
			for (int j = 0; j < gv.len_ox; j++){ best_comp[j] = SS_ref_db[i].Comp[e][j]*factor; }
			for (int k = 0; k < n_em; k++){
				best_p[k]  = (k == e) ? 1.0 : 0.0;
				best_mu[k] = (k == e) ? SS_ref_db[i].gbase[e] : 0.0;
			}
			n_try = 0;
		}

		for (int l = 0; l < n_try; l += stride){
			if (use_em == 1){
				if (SS_ref_db[i].z_em[l] != 1.0){ continue; }
				for (int jj = 0; jj < n_em; jj++){ SS_ref_db[i].p[jj] = (SS_ref_db[i].z_em[jj] == 1.0) ? gv.em2ss_shift : 0.0; }
				SS_ref_db[i].p[l] = 1.0 - gv.em2ss_shift*(n_act - 1);
				(*P2X_read[i])(&SS_ref_db[i], gv.bnd_val);
				if (ns_pc_mode(gv, &SS_ref_db[i]) == 1){
					double xp[n_xeos];
					for (int k = 0; k < n_xeos; k++){ xp[k] = SS_ref_db[i].iguess[k]; }
					if (!ns_project_x(gv, &SS_ref_db[i], xp)){ continue; }
					for (int k = 0; k < n_xeos; k++){ SS_ref_db[i].iguess[k] = xp[k]; }
				}
			}
			else{
				for (int k = 0; k < n_xeos; k++){
					SS_ref_db[i].iguess[k] = SS_ref_db[i].xeos_Ppc[l][k];
				}
			}

			SS_ref_db[i] = rotate_hyperplane(				gv,
															SS_ref_db[i]			);

			SS_ref_db[i] = ss_local_min(					gv,
															NLopt_opt,
															i,
															SS_ref_db[i],
															gv.box_size_mode_PGE	);

			if (ns_only && SS_ref_db[i].ns_ok == 1 && SS_ref_db[i].ns_absent == 1 && SS_ref_db[i].ns_status != 3){ continue; }

			SS_ref_db[i] = PC_function(					gv,
															PC_read,
															SS_ref_db[i],
															z_b,
															i						);

			SS_ref_db[i] = SS_UPDATE_function(			gv,
															SS_ref_db[i],
															z_b,
															gv.SS_list[i]			);

			if (SS_ref_db[i].sf_ok != 1){ continue; }

			if (best_found == 0 || SS_ref_db[i].df < best_df){
				best_found = 1;
				best_df    = SS_ref_db[i].df;
				for (int k = 0; k < n_xeos; k++){ best_xeos[k] = SS_ref_db[i].xeos[k]; }
				for (int j = 0; j < gv.len_ox; j++){ best_comp[j] = SS_ref_db[i].ss_comp[j]*SS_ref_db[i].factor; }
				for (int k = 0; k < n_em; k++){
					best_p[k]  = SS_ref_db[i].p[k];
					best_mu[k] = SS_ref_db[i].mu[k]*SS_ref_db[i].z_em[k];
				}
			}
		}

		if (best_found == 0){ continue; }

		/* reject only if this SPECIFIC converged minimum duplicates an already-stable
		   instance of THIS model -- a different local minimum of an already-stable
		   model is kept on purpose (possible nearby solvus) */
		int is_dup = 0;
		for (int j = 0; j < gv.len_cp; j++){
			if (cp[j].ss_flags[1] != 1){ continue; }
			if (cp[j].id != i){ continue; }
			if (cp[j].n_xeos != n_xeos){ continue; }

			double dist = 0.0;
			for (int k = 0; k < n_xeos; k++){
				double d = best_xeos[k] - cp[j].xeos[k];
				dist += d*d;
			}
			dist = sqrt(dist);

			if (dist < gv.PC_min_dist * gv.SS_PC_stp[i] * sqrt((double)n_xeos)){
				is_dup = 1;
				break;
			}
		}
		if (is_dup == 1){ continue; }

		strcpy(sp[0].mSS[m].info,		"calib");
		strcpy(sp[0].mSS[m].ph_type,	"ss");
		strcpy(sp[0].mSS[m].ph_name,	gv.SS_list[i]);
		sp[0].mSS[m].ph_id    = i;
		sp[0].mSS[m].em_id    = 0;
		sp[0].mSS[m].nOx      = gv.len_ox;
		sp[0].mSS[m].n_xeos   = n_xeos;
		sp[0].mSS[m].n_em     = n_em;

		/* best_df is NLopt_opt[i]'s own returned minf, i.e. SS_ref_db[i].df straight
		   after the (*NLopt_opt[i])() call above -- unlike the LP-basis/near-miss loops
		   in mSS_output_struct (which call non_rot_hyperplane, leaving gb_lvl un-
		   projected, so THEY still need an explicit -comp*gam_tot step afterward), this
		   function calls rotate_hyperplane first, which already sets
		   gb_lvl[k] = gbase[k] - sum(Comp[k][j]*gam_tot[j]) -- confirmed directly in
		   objective_functions.c: obj_ig_g (the NLopt objective for e.g. garnet) reads
		   gb_lvl, not gbase. So best_df is ALREADY the Gamma-hyperplane driving force;
		   subtracting comp*gam_tot again here would double-count that projection (this
		   was tried first and produced deltaG ~899 for a phase whose own G was ~4 --
		   confirmed as the cause by checking obj_ig_g's source directly, not guessed). */
		sp[0].mSS[m].G_Ppc  = best_df;
		sp[0].mSS[m].DF_Ppc = best_df;
		for (int j = 0; j < gv.len_ox; j++){
			sp[0].mSS[m].comp_Ppc[j] = best_comp[j];
		}
		for (int k = 0; k < n_xeos; k++){
			sp[0].mSS[m].xeos_Ppc[k] = best_xeos[k];
		}
		for (int k = 0; k < n_em; k++){
			sp[0].mSS[m].p_Ppc[k]  = best_p[k];
			sp[0].mSS[m].mu_Ppc[k] = best_mu[k];
		}

		sp[0].n_mSS += 1;
		m += 1;
	}

	if (m >= gv.max_n_mSS){
		printf("WARNING: maximum number of metastable pseudocompounds has been reached during calibration_output_struct, increase the value in tc_gss_init_function.c (SP_INIT_function)\n");
	}
};

/**
  Save final result of minimization
*/
void fill_output_struct(		global_variable 	 gv,
								simplex_data	    *splx_data,
								bulk_info 	 		 z_b,

								PP_ref 				*PP_ref_db,
								SS_ref 				*SS_ref_db,
								csd_phase_set  		*cp,
								stb_system  		*sp
){
	double G = 0.0;
	double sum,	sum_wt, sum_mol, sum_vol, sum_em_wt, sum_ph_mass, sum_oxygens;
	double phase_mass;
	int nox  = gv.len_ox;
	int i, j, k, m, n, em_id, ph_id, pc_id;
	
	reset_output_struct(gv, z_b, sp);

	for (j = 0; j < nox; j++){
		strcpy(sp[0].oxides[j],gv.ox[j]);	
		strcpy(sp[0].elements[j],z_b.elName[j]);	
		sp[0].G 				+= z_b.bulk_rock[j]*gv.gam_tot[j];
	}

	for (i = 0; i < nox; i++){
		sp[0].bulk[i] 	 		 = z_b.bulk_rock[i];
		sp[0].gamma[i] 	 		 = gv.gam_tot[i];
	}
	double n_at_bulk = 0.0;
	for (i = 0; i < nox; i++){
		n_at_bulk += z_b.bulk_rock[i] * z_b.apo[i];
	}

	double mass_bulk = 0.0;
	for (i = 0; i < nox; i++){
		mass_bulk += z_b.bulk_rock[i] * z_b.masspo[i];
		sp[0].bulk_wt[i] = z_b.bulk_rock[i] * z_b.masspo[i];
	}
	for (i = 0; i < nox; i++){
		sp[0].bulk_wt[i] 	 	/= mass_bulk;
	}
	sp[0].M_sys = mass_bulk;

	/* copy data from solution phases */
	n = 0;
	m = 0;
	for (int i = 0; i < gv.len_cp; i++){
		if ( cp[i].ss_flags[1] == 1){

			strcpy(sp[0].ph[n],cp[i].name);
			strcpy(sp[0].sol_name[n],SS_ref_db[cp[i].id].fName);

			sp[0].ph_frac[n]  	 = cp[i].ss_n_mol;
			sp[0].ph_frac_wt[n]  = cp[i].ss_n_wt;
			sp[0].ph_frac_1at[n] = cp[i].ss_n;
			sp[0].ph_type[n]  	 = 1;
			sp[0].ph_id[n] 		 = m;
			sp[0].ph_id_db[n]    = cp[i].id;
			sp[0].n_SS 			+= 1;

			G = 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				G += cp[i].ss_comp_mol[j]*gv.gam_tot[j];
			}

			sp[0].SS[m].n_xeos   = cp[i].n_xeos;
			sp[0].SS[m].n_em 	 = cp[i].n_em;
			sp[0].SS[m].n_sf 	 = cp[i].n_sf;
			/* solution phase composition */

			sum_oxygens = 0.0;
			for (j = 0; j < gv.len_ox; j++){
				sp[0].SS[m].Comp_apfu[j]		= cp[i].ss_comp[j]*z_b.cpo[j];
				sum_oxygens					   += cp[i].ss_comp[j]*z_b.opo[j];
				sp[0].SS[m].Comp[j]				= cp[i].ss_comp_mol[j];
				sp[0].SS[m].Comp_wt[j]			= cp[i].ss_comp_wt[j];
			}
			phase_mass = calculate_mass_phase( nox, z_b, sp[0].SS[m].Comp);

			sp[0].SS[m].nOx 	 = gv.len_ox;
			sp[0].SS[m].f 		 = cp[i].factor;
			sp[0].SS[m].G 		 = G;
			sp[0].SS[m].deltaG	 = cp[i].df;
			double n_ox_ss = 0.0;
			for (j = 0; j < gv.len_ox; j++){ n_ox_ss += cp[i].ss_comp[j]; }
			sp[0].SS[m].V 		 = cp[i].volume*10./n_ox_ss;
			sp[0].SS[m].V_fu 	 = cp[i].volume*10.;
			sp[0].SS[m].cp 		 = cp[i].phase_cp/n_ox_ss;
			sp[0].SS[m].rho 	 = cp[i].phase_density;
			sp[0].SS[m].alpha 	 = cp[i].phase_expansivity;
			sp[0].SS[m].beta 	 = cp[i].phase_compressibility*10.;
			sp[0].SS[m].entropy  = cp[i].phase_entropy;
			sp[0].SS[m].enthalpy = cp[i].phase_entropy*z_b.T + G;
			sp[0].SS[m].bulkMod  = cp[i].phase_bulkModulus/10.;
			sp[0].SS[m].shearMod = cp[i].phase_shearModulus/10.;
			sp[0].SS[m].Vp 		 = sqrt((cp[i].phase_bulkModulus/10. + 4.0/3.0*cp[i].phase_shearModulus/10.)/(cp[i].phase_density/1e3));
			sp[0].SS[m].Vs 		 = sqrt(cp[i].phase_shearModulus/10.0/(cp[i].phase_density/1e3));

			sp[0].SS[m].pH 		 	  = NAN;
			sp[0].SS[m].chargeResidual = NAN;
			sp[0].SS[m].sumMolality    = NAN;
			sp[0].SS[m].G_water        = NAN;
			for (j = 0; j < cp[i].n_em; j++){
				sp[0].SS[m].molality[j] = NAN;
				sp[0].SS[m].activity[j] = NAN;
			}
			if (strcmp( cp[i].name, "DEW") == 0 || strcmp( cp[i].name, "DEW_S24") == 0){
				AQ_data AQ_pH = init_DEW_aqueous_model_at_point(	DEW_N_SPECIES_DB,
																	gv.EM_dataset,
																	gv.len_ox,
																	z_b.id,
																	z_b.bulk_rock,
																	z_b.apo,
																	z_b.ElEntropy,
																	SS_ref_db[cp[i].id].P,
																	SS_ref_db[cp[i].id].T			);
				sp[0].SS[m].pH   = DEW_aq_pH(	&AQ_pH,
												cp[i].p_em,
												SS_ref_db[cp[i].id].T,
												SS_ref_db[cp[i].id].P			);

				int n_sp = AQ_pH.n_sp;
				double *m_sp    = malloc(n_sp * sizeof(double));
				double  gamma_e[5];
				double  a_coef;
				DEW_aq_activity_state(	&AQ_pH,
										cp[i].p_em,
										SS_ref_db[cp[i].id].T,
										SS_ref_db[cp[i].id].P,
										m_sp, gamma_e, &a_coef			);

				double z_res = 0.0, sum_m = 0.0;
				for (j = 0; j < n_sp; j++){
					int z_id = (int)fabs(AQ_pH.z[j]);
					sp[0].SS[m].molality[j] = m_sp[j];
					sp[0].SS[m].activity[j] = m_sp[j]*gamma_e[z_id];
					z_res += m_sp[j]*AQ_pH.z[j];
					sum_m += m_sp[j];
				}
				sp[0].SS[m].activity[n_sp] = a_coef;

				sp[0].SS[m].chargeResidual = fabs(z_res);
				sp[0].SS[m].sumMolality    = sum_m;
				sp[0].SS[m].G_water        = AQ_pH.gb_w;

				free(m_sp);
				free_DEW_aqueous_model(&AQ_pH);
			}

			if (gv.O_id != -1){
				sp[0].SS[m].Comp_apfu[gv.O_id]    += sum_oxygens;
			}

			for (j = 0; j < cp[i].n_xeos; j++){	
				sp[0].SS[m].compVariables[j] 	= cp[i].xeos[j];
			}

			for (j = 0; j < cp[i].n_xeos; j++){	
				strcpy(sp[0].SS[m].compVariablesNames[j],SS_ref_db[cp[i].id].CV_list[j]);	
			}

			for (j = 0; j < cp[i].n_sf; j++){	
				sp[0].SS[m].siteFractions[j] 	= cp[i].sf[j];
			}

			for (j = 0; j < cp[i].n_sf; j++){	
				strcpy(sp[0].SS[m].siteFractionsNames[j],SS_ref_db[cp[i].id].SF_list[j]);	
			}


			sum_ph_mass = 0.0;
			for (j = 0; j < cp[i].n_em; j++){
				sum_em_wt = 0.0;
				for (k = 0; k < gv.len_ox; k++){
					sum_em_wt += SS_ref_db[cp[i].id].Comp[j][k]*cp[i].p_em[j]*z_b.masspo[k];
				}
				sp[0].SS[m].emFrac_wt[j] 		= sum_em_wt;
				sum_ph_mass					   += sp[0].SS[m].emFrac_wt[j];
				strcpy(sp[0].SS[m].emNames[j],SS_ref_db[cp[i].id].EM_list[j]);	
				sp[0].SS[m].emFrac[j] 			= cp[i].p_em[j];

				sp[0].SS[m].emChemPot[j] 		= cp[i].mu[j];
				for (int k = 0; k < gv.len_ox; k++){
					sp[0].SS[m].emChemPot[j] += SS_ref_db[cp[i].id].Comp[j][k]*gv.gam_tot[k];
				}
				sp[0].SS[m].emChemPot[j] 		*= cp[i].factor;
				
				
				sum_wt  = 0.0;
				sum_mol = 0.0;
				sum_oxygens = 0.0;
				for (k = 0; k < gv.len_ox; k++){
					sp[0].SS[m].emComp[j][k]	= SS_ref_db[cp[i].id].Comp[j][k];
					sp[0].SS[m].emComp_wt[j][k]	= sp[0].SS[m].emComp[j][k]*z_b.masspo[k];
					sp[0].SS[m].emComp_apfu[j][k]	= SS_ref_db[cp[i].id].Comp[j][k]*z_b.cpo[k];;
					sum_oxygens					   += SS_ref_db[cp[i].id].Comp[j][k]*z_b.opo[k];
					sum_wt 					   += sp[0].SS[m].emComp_wt[j][k];
					sum_mol 				   += sp[0].SS[m].emComp[j][k];
				}
				if (gv.O_id != -1){
					/* sum_oxygens is the endmember's TOTAL oxygen-atom count (summed across every
					   oxide component's own oxygen contribution, including the O component's).
					   The generic per-k loop above already wrote a "raw" value into the O_id slot
					   (Comp[j][O_id]*cpo[O_id], counting only the O component's own term once) -
					   that value must be REPLACED by the true total, not added to it, otherwise
					   the O component's contribution is counted twice. */
					sp[0].SS[m].emComp_apfu[j][gv.O_id]    = sum_oxygens;
				}

				/* sum_wt/sum_mol are sums of signed formation-reaction coefficients for
				   DEW's charged aqueous species (Comp[] can be negative there, unlike
				   every other phase's plain non-negative oxide recipe) and can legitimately
				   be ~0 or negative for some species. Normalizing by a non-positive sum
				   either divides by zero (NaN/Inf) or silently flips every sign, so leave
				   the raw (already-assigned) signed values in that case instead. */
				for (k = 0; k < gv.len_ox; k++){
					if (sum_wt > 1e-8){
						sp[0].SS[m].emComp_wt[j][k]	/= sum_wt;
					}
					if (sum_mol > 1e-8){
						sp[0].SS[m].emComp[j][k]	/= sum_mol;
					}
				}
			}
			for (j = 0; j < cp[i].n_em; j++){
				sp[0].SS[m].emFrac_wt[j] 	   /= sum_ph_mass;

			}

			if (strcmp( cp[i].name, "liq") == 0 || strcmp( cp[i].name, "fl") == 0 || strcmp( cp[i].name, "DEW") == 0
			 || strcmp( cp[i].name, "liq_W14") == 0 || strcmp( cp[i].name, "liq_G16") == 0 || strcmp( cp[i].name, "liq_G25w") == 0 || strcmp( cp[i].name, "liqmn_R27") == 0 || strcmp( cp[i].name, "liq_S26") == 0 || strcmp( cp[i].name, "liq_W24d") == 0
			 || strcmp( cp[i].name, "fl_G25") == 0 || strcmp( cp[i].name, "fl_EF21") == 0 || strcmp( cp[i].name, "fl_H03") == 0 || strcmp( cp[i].name, "DEW_S24") == 0){
				if (strcmp( cp[i].name, "liq") == 0 || strcmp( cp[i].name, "liq_W14") == 0 || strcmp( cp[i].name, "liq_G16") == 0 || strcmp( cp[i].name, "liq_G25w") == 0 || strcmp( cp[i].name, "liqmn_R27") == 0 || strcmp( cp[i].name, "liq_S26") == 0 || strcmp( cp[i].name, "liq_W24d") == 0){
					if (gv.n_phase == 1){
						sp[0].entropy_M 			= cp[i].phase_entropy;
						sp[0].frac_M 				= 1.0;
						sp[0].frac_M_wt				= 1.0;
						sp[0].frac_M_vol		    = 1.0;
					}
					else{
						sp[0].entropy_M 			= cp[i].phase_entropy*cp[i].ss_n_mol;
						sp[0].frac_M 				= cp[i].ss_n_mol;
						sp[0].frac_M_wt				= cp[i].ss_n_wt;
					}
					sp[0].rho_M  				= cp[i].phase_density;

					for (j = 0; j < gv.len_ox; j++){
						sp[0].bulk_M[j]	   		= cp[i].ss_comp_mol[j];
						sp[0].bulk_M_wt[j]	    = cp[i].ss_comp_wt[j];
					}

					sp[0].frac_M_wt 		    = cp[i].ss_n_wt;

				}
				else{
					sp[0].entropy_F 			= cp[i].phase_entropy*cp[i].ss_n_mol;
					sp[0].frac_F 				= cp[i].ss_n_mol;
					sp[0].frac_F_wt 			= cp[i].ss_n_wt;
					sp[0].rho_F  				= cp[i].phase_density;
					for (j = 0; j < gv.len_ox; j++){
						sp[0].bulk_F[j]	   		= cp[i].ss_comp_mol[j];
						sp[0].bulk_F_wt[j]	   	= cp[i].ss_comp_wt[j];
					}
				}
			}
			else {
				sp[0].entropy_S 			   += cp[i].phase_entropy*cp[i].ss_n_mol;
				sp[0].frac_S 				   += cp[i].ss_n_mol;
				sp[0].frac_S_wt				   += cp[i].ss_n_wt;
				for (j = 0; j < gv.len_ox; j++){
					sp[0].bulk_S[j]	   		   += cp[i].ss_n_mol*cp[i].ss_comp_mol[j];
					sp[0].bulk_S_wt[j]	   	   += cp[i].ss_n_wt*cp[i].ss_comp_wt[j];
				}
				sp[0].rho_S  				   += cp[i].ss_n_wt/cp[i].phase_density;
			}

			n 					+= 1;
			m 					+= 1;
		}
	}
	/* copy data from pure phases */
	m = 0;
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 1){
			strcpy(sp[0].ph[n],gv.PP_list[i]);
			sp[0].ph_frac_1at[n]  = gv.pp_n[i];
		}
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0){
			/* native mu-fix fictive phase: has no real physical properties
			   (phase_density/bulkModulus/shearModulus etc are deliberately
			   0 at construction, pp_min_function.c) - still gets a real,
			   uniquely-numbered ph[]/PP[] slot below (name, mode, mass,
			   composition, G, deltaG are all safe/meaningful for it), but
			   is excluded from the density-dependent lines (Vp/Vs) and
			   from the system-wide aggregates (cp_wt, entropy_S/frac_S/
			   frac_S_wt/rho_S/bulk_S, or the H2O-labelled equivalents),
			   the same way buffer= phases are already excluded from those
			   aggregates by never reaching this branch at all. */
			int is_mu_fix = (gv.n_mu_fix > 0 && i >= gv.len_pp - gv.n_mu_fix);

			strcpy(sp[0].ph[n],gv.PP_list[i]);

			sp[0].ph_frac[n]  	 = gv.pp_n_mol[i];
			sp[0].ph_frac_wt[n]  = gv.pp_n_wt[i];
			sp[0].ph_frac_1at[n]  = gv.pp_n[i];
			sp[0].ph_type[n]  	 = 0;
			sp[0].ph_id[n] 		 = m;
			sp[0].ph_id_db[n]    = i;
			sp[0].n_PP 			+= 1;

			sum_oxygens = 0.0;
			for (j = 0; j < gv.len_ox; j++){
				sp[0].PP[m].Comp_apfu[j] = PP_ref_db[i].Comp[j]*z_b.cpo[j];;
				sum_oxygens 			  += PP_ref_db[i].Comp[j]*z_b.opo[j];
				sp[0].PP[m].Comp[j]		 = PP_ref_db[i].Comp_mol[j];
				sp[0].PP[m].Comp_wt[j]   = PP_ref_db[i].Comp_wt[j];
			}
			if (gv.O_id != -1){
				sp[0].PP[m].Comp_apfu[gv.O_id]    += sum_oxygens;
			}

			phase_mass = calculate_mass_phase( nox, z_b, sp[0].PP[m].Comp);

			sp[0].PP[m].nOx 	 = gv.len_ox;
			sp[0].PP[m].f 		 = PP_ref_db[i].factor;
			G = 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				G += PP_ref_db[i].Comp_mol[j]*gv.gam_tot[j];
			}
			sp[0].PP[m].G 		 = G;

			sp[0].PP[m].deltaG	 = PP_ref_db[i].gb_lvl;
			double n_ox_pp = 0.0;
			for (int j = 0; j < gv.len_ox; j++){ n_ox_pp += PP_ref_db[i].Comp[j]; }
			if (!(n_ox_pp > 0.0)){
				n_ox_pp = 0.0;
				for (int j = 0; j < gv.len_ox; j++){ if (PP_ref_db[i].Comp[j] > 0.0){ n_ox_pp += PP_ref_db[i].Comp[j]; } }
			}
			sp[0].PP[m].V 		 = PP_ref_db[i].volume*10./n_ox_pp;
			sp[0].PP[m].V_fu 	 = PP_ref_db[i].volume*10.;
			sp[0].PP[m].cp 		 = PP_ref_db[i].phase_cp/n_ox_pp;

			sp[0].PP[m].rho 	 = PP_ref_db[i].phase_density;
			sp[0].PP[m].alpha 	 = PP_ref_db[i].phase_expansivity;
			sp[0].PP[m].beta 	 = PP_ref_db[i].phase_compressibility*10.;
			sp[0].PP[m].entropy  = PP_ref_db[i].phase_entropy;
			sp[0].PP[m].enthalpy = PP_ref_db[i].phase_entropy*z_b.T + G;
			sp[0].PP[m].bulkMod  = PP_ref_db[i].phase_bulkModulus/10.;
			sp[0].PP[m].shearMod = PP_ref_db[i].phase_shearModulus/10.;

			if (!is_mu_fix){
				sp[0].PP[m].Vp 		 = sqrt((PP_ref_db[i].phase_bulkModulus/10. + 4.0/3.0*PP_ref_db[i].phase_shearModulus/10.)/(PP_ref_db[i].phase_density/1e3));
				sp[0].PP[m].Vs 		 = sqrt(PP_ref_db[i].phase_shearModulus/10.0/(PP_ref_db[i].phase_density/1e3));

				if  (strcmp( gv.PP_list[i], "H2O") != 0){
					sp[0].entropy_S 	+= PP_ref_db[i].phase_entropy*gv.pp_n_mol[i];
					sp[0].frac_S 		+= gv.pp_n_mol[i];
					sp[0].frac_S_wt		+= gv.pp_n_wt[i];
					sp[0].rho_S  		+= gv.pp_n_wt[i]/PP_ref_db[i].phase_density;
					for (j = 0; j < gv.len_ox; j++){
						sp[0].bulk_S[j]	+= gv.pp_n_mol[i]*PP_ref_db[i].Comp_mol[j];
						sp[0].bulk_S_wt[j]	+= gv.pp_n_wt[i]*PP_ref_db[i].Comp_wt[j];
					}
				}
				if  (strcmp( gv.PP_list[i], "H2O") == 0){
					sp[0].entropy_F 	= PP_ref_db[i].phase_entropy*gv.pp_n_mol[i];
					sp[0].frac_F 		= gv.pp_n_mol[i];
					sp[0].frac_F_wt		= gv.pp_n_wt[i];
					sp[0].rho_F  		= PP_ref_db[i].phase_density;
					for (j = 0; j < gv.len_ox; j++){
						sp[0].bulk_F[j]	= PP_ref_db[i].Comp_mol[j];
						sp[0].bulk_F_wt[j]	= PP_ref_db[i].Comp_wt[j];
					}
				}
			}
			else{
				sp[0].PP[m].Vp = 0.0;
				sp[0].PP[m].Vs = 0.0;
			}
			n 			    	+= 1;
			m 					+= 1;
		}
	}
	

	// compute volume fraction and normalize other fractions
	sum_vol = 0.0;
	sum_mol = 0.0;
	sum_wt  = 0.0;
	n = 0;
	for (int i = 0; i < gv.len_cp; i++){
		if ( cp[i].ss_flags[1] == 1){
			sp[0].ph_frac_vol[n] = sp[0].ph_frac_wt[n] / sp[0].SS[n].rho;

			if (strcmp( cp[i].name, "liq") == 0 || strcmp( cp[i].name, "fl") == 0 || strcmp( cp[i].name, "DEW") == 0
			 || strcmp( cp[i].name, "liq_W14") == 0 || strcmp( cp[i].name, "liq_G16") == 0 || strcmp( cp[i].name, "liq_G25w") == 0 || strcmp( cp[i].name, "liqmn_R27") == 0 || strcmp( cp[i].name, "liq_S26") == 0 || strcmp( cp[i].name, "liq_W24d") == 0
			 || strcmp( cp[i].name, "fl_G25") == 0 || strcmp( cp[i].name, "fl_EF21") == 0 || strcmp( cp[i].name, "fl_H03") == 0 || strcmp( cp[i].name, "DEW_S24") == 0){
				if (strcmp( cp[i].name, "liq") == 0 || strcmp( cp[i].name, "liq_W14") == 0 || strcmp( cp[i].name, "liq_G16") == 0 || strcmp( cp[i].name, "liq_G25w") == 0 || strcmp( cp[i].name, "liqmn_R27") == 0 || strcmp( cp[i].name, "liq_S26") == 0 || strcmp( cp[i].name, "liq_W24d") == 0){
						sp[0].frac_M_vol      = sp[0].ph_frac_vol[n];
				}
				else{
						sp[0].frac_F_vol      = sp[0].ph_frac_vol[n];
				}
			}
			else{
				sp[0].frac_S_vol += sp[0].ph_frac_vol[n];
			}

			sum_vol += sp[0].ph_frac_vol[n];
			sum_mol += sp[0].ph_frac[n];
			sum_wt  += sp[0].ph_frac_wt[n];
			n+=1;
		}
	}
	m = 0;
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0){
			/* mirror the mu-fix handling above: a real ph_frac_vol[]/PP[]
			   slot either way (keeps this loop's n/m in step with the one
			   above), but skip the density division (PP[m].rho is 0 for a
			   fictive phase, which would give Inf/NaN) and the volume/mol/
			   wt aggregate contribution for it */
			int is_mu_fix = (gv.n_mu_fix > 0 && i >= gv.len_pp - gv.n_mu_fix);

			if (!is_mu_fix){
				sp[0].ph_frac_vol[n] =  sp[0].ph_frac_wt[n] / sp[0].PP[m].rho;

				if  (strcmp( gv.PP_list[i], "H2O") != 0){
					sp[0].frac_S_vol += sp[0].ph_frac_vol[n];
				}
				if  (strcmp( gv.PP_list[i], "H2O") == 0){
					sp[0].frac_F_vol = sp[0].ph_frac_vol[n];
				}

				sum_vol += sp[0].ph_frac_vol[n];
				sum_mol += sp[0].ph_frac[n];
				sum_wt  += sp[0].ph_frac_wt[n];
			}
			else{
				sp[0].ph_frac_vol[n] = 0.0;
			}
			m +=1;
			n +=1;
		}
	}
	for (int i = 0; i < gv.n_phase; i++){
		sp[0].ph_frac_vol[i] 	/= sum_vol;
		sp[0].ph_frac[i] 		/= sum_mol;
		sp[0].ph_frac_wt[i] 	/= sum_wt;
	}


	/* The following section normalizes the entries for S (solid), M (melt) and F (fluid) which are entries useful for geodynamic coupling */
	// normalize rho_S and bulk_S (use harmonic mean)
	if (sp[0].frac_S > 0.0){
		sp[0].rho_S  = sp[0].frac_S_wt / sp[0].rho_S;
	}

	sum = 0.0;
	sum_mol = 0.0;
	for (j = 0; j < gv.len_ox; j++){
		sum 				   += sp[0].bulk_S_wt[j];
		sum_mol 			   += sp[0].bulk_S[j];
	}
	for (j = 0; j < gv.len_ox; j++){
		sp[0].bulk_S_wt[j]	   /= sum;
		sp[0].bulk_S[j] 	   /= sum_mol;
	}

	// normalize bulk_M
	sum 	= 0.0;
	sum_mol = 0.0;
	for (j = 0; j < gv.len_ox; j++){
		sum 				   += sp[0].bulk_M_wt[j];
		sum_mol 			   += sp[0].bulk_M[j];
	}
	for (j = 0; j < gv.len_ox; j++){
		sp[0].bulk_M_wt[j]	   /= sum;
		sp[0].bulk_M[j] 	   /= sum_mol;
	}

	// normalize bulk_F
	sum 	= 0.0;
	sum_mol = 0.0;
	for (j = 0; j < gv.len_ox; j++){
		sum 				   += sp[0].bulk_F_wt[j];
		sum_mol 			   += sp[0].bulk_F[j];
	}
	for (j = 0; j < gv.len_ox; j++){
		sp[0].bulk_F_wt[j]	   /= sum;
		sp[0].bulk_F[j] 	   /= sum_mol;
	}

	// Normalize the fraction of S + M + F = 1.0
	sum = sp[0].frac_F + sp[0].frac_M + sp[0].frac_S;
	sp[0].frac_F /= sum;
	sp[0].frac_M /= sum;
	sp[0].frac_S /= sum;

	// sp[0].entropy_S /= sum;
	// sp[0].entropy_M /= sum;
	// sp[0].entropy_F /= sum;

	sum = sp[0].frac_F_wt + sp[0].frac_M_wt + sp[0].frac_S_wt;

	sp[0].frac_F_wt /= sum;
	sp[0].frac_M_wt /= sum;
	sp[0].frac_S_wt /= sum;

	sum = sp[0].frac_F_vol + sp[0].frac_M_vol + sp[0].frac_S_vol;

	sp[0].frac_F_vol /= sum;
	sp[0].frac_M_vol /= sum;
	sp[0].frac_S_vol /= sum;


	for (j = 0; j < gv.len_ox; j++){
		if (sp[0].frac_F == 0.0){
			sp[0].bulk_F[j] = 0.0;
			sp[0].bulk_F_wt[j] = 0.0;
		}
		if (sp[0].frac_M == 0.0){
			sp[0].bulk_M[j] = 0.0;
			sp[0].bulk_M_wt[j] = 0.0;
		}
		if (sp[0].frac_S == 0.0){
			sp[0].bulk_S[j] = 0.0;
			sp[0].bulk_S_wt[j] = 0.0;
		}
	}


	/* compute cp as J/K/kg for given bulk-rock composition */
	sp[0].cp_wt 				= gv.system_cp*1e6/mass_bulk;
	sp[0].s_cp 					= sp[0].cp_wt;

	mSS_output_struct(	gv,
						splx_data,
						z_b,
						PP_ref_db,
						SS_ref_db,
						cp,
						sp 			);

	if (gv.calibration == 1){
		calibration_output_struct(	gv,
									z_b,
									SS_ref_db,
									cp,
									sp			);
	}

}


/**
 	thermocalc like output
*/
void output_thermocalc(			global_variable 	 gv,
								bulk_info 	 		 z_b,

								PP_ref 				*PP_ref_db,
								SS_ref 				*SS_ref_db,
								csd_phase_set  		*cp,
								stb_system  		*sp
){
	FILE *loc_min;
	char out_lm[255];
	
	int rank, numprocs;
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	int i,j,m,n,k,n_ss;

	/* output active phase fraction*/
	#ifdef USE_MPI
		if (numprocs==1){	sprintf(out_lm,	"%s_thermocalc_style_output.txt"		,gv.outpath); 	}
		else 			{	sprintf(out_lm,	"%s_thermocalc_style_output.%i.txt"		,gv.outpath, rank); 	}
	#else
		sprintf(out_lm,	"%s_thermocalc_style_output.txt"		,gv.outpath);
	#endif

	loc_min 	= fopen(out_lm, 	"a"); 
	fprintf(loc_min, "============================================================\n");
	
	n_ss = 0;
	for (i = 0; i < gv.len_cp; i++){
		if ( cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	"%4s ", cp[i].name);
			n_ss += 1;
		}
	}
	for (i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1){
			fprintf(loc_min, 	"%4s ", gv.PP_list[i]);
		}
	}	
	fprintf(loc_min, " {%10.5f, %10.5f} kbar/°C\n\n",z_b.P,z_b.T-273.15);
	
	fprintf(loc_min, "Compositional variables (solution phase):\n");		
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	" %5s", cp[i].name);
			for (j = 0; j < cp[i].n_xeos; j++){
				fprintf(loc_min, 	"%10.5f ", cp[i].xeos[j]);
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
		}
	}
	
	fprintf(loc_min, "\nEnd-members fraction (solution phase):\n");		
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			
			fprintf(loc_min, 	" %5s", "");
			for (j = 0; j < cp[i].n_em; j++){
				fprintf(loc_min, 	"%10s ", SS_ref_db[cp[i].id].EM_list[j]);
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
			
			fprintf(loc_min, 	" %5s", cp[i].name);
			for (j = 0; j < cp[i].n_em; j++){
				fprintf(loc_min, 	"%10.5f ", cp[i].p_em[j]);
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
		}
	}

	fprintf(loc_min, "\nEnd-members PGE expression [exp(-mu/(RT))]:\n");		
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			
			fprintf(loc_min, 	" %5s", "");
			for (j = 0; j < cp[i].n_em; j++){
				fprintf(loc_min, 	"%10s ", SS_ref_db[cp[i].id].EM_list[j]);
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
			
			fprintf(loc_min, 	" %5s", cp[i].name);
			for (j = 0; j < cp[i].n_em; j++){
				fprintf(loc_min, 	"%10.5f ", cp[i].xi_em[j]);
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
		}
	}

	fprintf(loc_min, "\nEnd-members delta_mu:\n");		
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			
			fprintf(loc_min, 	" %5s", "");
			for (j = 0; j < cp[i].n_em; j++){
				fprintf(loc_min, 	"%10s ", SS_ref_db[cp[i].id].EM_list[j]);
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
			
			fprintf(loc_min, 	" %5s", cp[i].name);
			for (j = 0; j < cp[i].n_em; j++){
				fprintf(loc_min, 	"%10.5f ", cp[i].mu[j]);
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
		}
	}

	fprintf(loc_min, "\nSite fractions:\n");		
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	" %5s", cp[i].name);
			for (j = 0; j < (cp[i].n_sf); j++){
				fprintf(loc_min, 	"%10.5f ", cp[i].sf[j]); // *-1.0 because inequality are given as -x <= 0 in NLopt
			}
			for (k = j; k < gv.len_ox; k++){
				fprintf(loc_min, 	"%10s ", "-");
			}		
			fprintf(loc_min, "\n");	
		}
	}
	
	fprintf(loc_min, "\nOxide compositions [mol fraction] (normalized on 1 atom basis):\n");	
	fprintf(loc_min, "%5s"," ");
	for (i = 0; i < gv.len_ox; i++){
		fprintf(loc_min, " %10s", gv.ox[i]);
	}
	fprintf(loc_min, "\n %5s","SYS");	
	for (i = 0; i < gv.len_ox; i++){
		fprintf(loc_min, "%10.5f ",z_b.bulk_rock[i]);
	}
	fprintf(loc_min, "\n");	
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	" %5s", cp[i].name);
			for (j = 0; j < gv.len_ox; j++){
				fprintf(loc_min, "%10.5f ", cp[i].ss_comp[j]*cp[i].factor);
			}
			fprintf(loc_min, "\n");
		}
	}

	for (i = 0; i < gv.len_pp; i++){ 
		if (gv.pp_flags[i][1] == 1){
			fprintf(loc_min, 	" %5s", gv.PP_list[i]);
			for (j = 0; j < gv.len_ox; j++){
				fprintf(loc_min, "%10.5f ", PP_ref_db[i].Comp[j]*PP_ref_db[i].factor);
			}
			fprintf(loc_min, "\n");
		}
	}
	
	double G;
	fprintf(loc_min, "\n");	
	fprintf(loc_min, "Stable mineral assemblage:\n");	
	fprintf(loc_min, "%6s%12s %12s %12s %12s %12s %12s %12s %12s %12s %12s %12s %12s %12s\n","phase","mod[mol fr]","f","G[kJ/mol]" ,"V[cm3/mol]" ,"Cp[kJ/K/mol]","Rho[kg/m3]","Alpha[1/K]","S[kJ/K/mol]","H[kJ/mol]","BulkMod[GPa]","ShearMod[GPa]","Vp[km/s]","Vs[km/s]");
				
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			

			G = 0.0;
			for (j = 0; j < gv.len_ox; j++){
				G += cp[i].ss_comp[j]*gv.gam_tot[j];
			}

			double n_ox = 0.0;
			for (j = 0; j < gv.len_ox; j++){ n_ox += cp[i].ss_comp[j]; }
			fprintf(loc_min, "%6s", cp[i].name);
			fprintf(loc_min, "%+12.5f %+12.5f %+12.5f %+12.5f %+12.5f %+12.5f %+12.8f %+12.6f %+12.6f %+12.2f %+12.2f %+12.2f %+12.2f",
						cp[i].ss_n,
						cp[i].factor,
						G/n_ox,
						cp[i].volume*10./n_ox,
						cp[i].phase_cp/n_ox,
						cp[i].phase_density,
						cp[i].phase_expansivity,
						cp[i].phase_entropy,
						cp[i].phase_enthalpy,
						cp[i].phase_bulkModulus/10.,
						cp[i].phase_shearModulus/10.,
						sqrt((cp[i].phase_bulkModulus/10. +4.0/3.0*cp[i].phase_shearModulus/10.)/(cp[i].phase_density/1e3)),
						sqrt(cp[i].phase_shearModulus/10.0/(cp[i].phase_density/1e3)) 
					);
			fprintf(loc_min, "\n");
		}
	}
	
	for (i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1){ 
			double n_ox = 0.0;
			for (j = 0; j < gv.len_ox; j++){ n_ox += PP_ref_db[i].Comp[j]; }
			if (!(n_ox > 0.0)){ n_ox = 0.0; for (j = 0; j < gv.len_ox; j++){ if (PP_ref_db[i].Comp[j] > 0.0){ n_ox += PP_ref_db[i].Comp[j]; } } }
			fprintf(loc_min, "%6s", gv.PP_list[i]);
			fprintf(loc_min, "%+12.5f %+12.5f %+12.5f %+12.5f %+12.5f %+12.5f %+12.8f %+12.6f %+12.6f %+12.2f %+12.2f %+12.2f %+12.2f",
					gv.pp_n[i],
					PP_ref_db[i].factor,
					PP_ref_db[i].gbase/n_ox,
					PP_ref_db[i].volume*10./n_ox,
					PP_ref_db[i].phase_cp/n_ox,
					PP_ref_db[i].phase_density,
					PP_ref_db[i].phase_expansivity,
					PP_ref_db[i].phase_entropy,
					PP_ref_db[i].phase_enthalpy,
					PP_ref_db[i].phase_bulkModulus/10.,
					PP_ref_db[i].phase_shearModulus/10.,
					sqrt((PP_ref_db[i].phase_bulkModulus/10. +4.0/3.0*PP_ref_db[i].phase_shearModulus/10.)/(PP_ref_db[i].phase_density/1e3)),
					sqrt(PP_ref_db[i].phase_shearModulus/10.0/(PP_ref_db[i].phase_density/1e3))
				);
			fprintf(loc_min, "\n");
		}
	}
	
	G = 0.0;
	for (j = 0; j < gv.len_ox; j++){
		G += z_b.bulk_rock[j]*gv.gam_tot[j];
	}
	fprintf(loc_min, "%6s %24s %+12.5f %+12.5f %+12.5f %+12.5f %12s %+12.6f %+12.6f %+12.5f %+12.5f %+12.5f %+12.5f\n",
			"SYS",
			" ",
			G,
			gv.system_volume*10.,
			gv.system_cp,
			gv.system_density,
			" ",
			gv.system_entropy,
			gv.system_enthalpy,
			gv.system_bulkModulus,
			gv.system_shearModulus,
			gv.system_Vp,
			gv.system_Vs
	);
	
	/* output solution phase composition */ 	
	fprintf(loc_min, "\nGamma[J] (chemical potential of oxides):\n");
	for (i = 0; i < gv.len_ox; i++){
		fprintf(loc_min, "%6s %+12.5f\n", gv.ox[i], gv.gam_tot[i]);
	}
	fprintf(loc_min, "\nG-hyperplane distance[J]:\n");
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	"%5s %+10e\n", cp[i].name,cp[i].df);
		}
	}
	fprintf(loc_min, "\n\n");

	/* save initial guess for THERMOCALC */
	fprintf(loc_min, "Initial guess for THERMOCALC:\n");
	fprintf(loc_min, "%% ----------------------------------------------------------\n");
	fprintf(loc_min, "%% at P =  %12.8f, T = %12.8f, for: ",z_b.P,z_b.T-273.15);
	for (i = 0; i < gv.len_cp; i++){
		if ( cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	"%s ", cp[i].name);

		}
	}
	fprintf(loc_min, "\n");
	fprintf(loc_min, "%% ----------------------------------------------------------\n");
	fprintf(loc_min, "ptguess  %12.8f %12.8f\n",z_b.P,z_b.T-273.15);
	fprintf(loc_min, "%% ----------------------------------------------------------\n");
	n = 1;
	for (i = 0; i < gv.len_cp; i++){
		if ( cp[i].ss_flags[1] == 1){
			for (j = 0; j < cp[i].n_xeos; j++){
				if (strlen(cp[i].name) == 1){
					fprintf(loc_min, 	"xyzguess %5s(%1s) %10f\n", SS_ref_db[cp[i].id].CV_list[j], cp[i].name, cp[i].xeos[j]);
				}
				else if (strlen(cp[i].name) == 2){
					fprintf(loc_min, 	"xyzguess %5s(%2s) %10f\n", SS_ref_db[cp[i].id].CV_list[j], cp[i].name, cp[i].xeos[j]);
				} 
				else if (strlen(cp[i].name) == 3){
					fprintf(loc_min, 	"xyzguess %5s(%3s) %10f\n", SS_ref_db[cp[i].id].CV_list[j], cp[i].name, cp[i].xeos[j]);
				} 
				else if (strlen(cp[i].name) == 4){
					fprintf(loc_min, 	"xyzguess %5s(%4s) %10f\n", SS_ref_db[cp[i].id].CV_list[j], cp[i].name, cp[i].xeos[j]);
				} 
				else if (strlen(cp[i].name) == 5){
					fprintf(loc_min, 	"xyzguess %5s(%5s) %10f\n", SS_ref_db[cp[i].id].CV_list[j], cp[i].name, cp[i].xeos[j]);
				} 												
			}	
			if (n < n_ss){
				fprintf(loc_min, 	"%% -----------------------------\n");
			}
			n += 1;
		}
	}
	fprintf(loc_min, 	"%% —————————————————————————————\n");

	fclose(loc_min);
}

/**
 	output used for the graphic user interface
*/
void output_gui(				global_variable 	 gv,
								bulk_info 	 		 z_b,

								PP_ref 				*PP_ref_db,
								SS_ref 				*SS_ref_db,
								csd_phase_set  		*cp,
								stb_system  		*sp
){
	FILE *loc_min;
	char out_lm[255];
	
	int rank, numprocs;
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	int i,j,m,n,k;

	#ifdef USE_MPI
		if (numprocs==1){	sprintf(out_lm,	"%s_pseudosection_output.txt"		,gv.outpath); 		}
		else 			{	sprintf(out_lm,	"%s_pseudosection_output.%i.txt"	,gv.outpath, rank); }
	#else
		sprintf(out_lm,	"%s_pseudosection_output.txt"		,gv.outpath);
	#endif

	/* get number of repeated phases for the solvi */
	int n_solvi[gv.len_ss];
	for (i = 0; i < gv.len_ss; i++){
		n_solvi[i] = 0;
	}
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			n_solvi[cp[i].id] += 1;
		}
	}

	loc_min 	= fopen(out_lm, 	"a"); 
	fprintf(loc_min, "%i %i %.10f %.10f %.10f %.10f", gv.numPoint+1, gv.status, z_b.P, z_b.T-273.15, gv.G_system,gv.BR_norm);

	for (i = 0; i < gv.len_ox; i++){
		fprintf(loc_min," %0.10f", gv.gam_tot[i]);
	}
	for (i = gv.len_ox; i < 11; i++){
		fprintf(loc_min," %0.10f", 0.0);
	}
	fprintf(loc_min, " %.10f %.10f %.10f",gv.system_Vp,gv.system_Vs,gv.system_entropy);

	fprintf(loc_min, "\n");
	m = 0;
	for (i = 0; i < gv.len_cp; i++){ 
		if (cp[i].ss_flags[1] == 1){
			
			if (n_solvi[cp[i].id] > 1){
				fprintf(loc_min, 	"%s_%d \t %.10f \t %.10f \t", cp[i].name,n_solvi[cp[i].id], cp[i].ss_n, cp[i].phase_density);
			}
			else{
				fprintf(loc_min, 	"%s \t %.10f \t %.10f \t", cp[i].name, cp[i].ss_n, cp[i].phase_density);
			}

			fprintf(loc_min, 	"%d ", cp[i].n_xeos);
			for (j = 0; j < (cp[i].n_xeos); j++){
				fprintf(loc_min, 	"%.10f ", cp[i].xeos[j]);
			}
			for (j = 0; j < (cp[i].n_em); j++){
				fprintf(loc_min, 	"%10s ",  SS_ref_db[cp[i].id].EM_list[j]);	
				fprintf(loc_min, 	"%.10f ", cp[i].p_em[j]);
			}
			fprintf(loc_min, 	"%d ",   gv.len_ox);
			for (int j = 0; j < gv.len_ox; j++){
				fprintf(loc_min, 	"%10s ",   gv.ox[j]);	
				fprintf(loc_min, 	"%.10f ",  sp[0].SS[m].Comp_wt[j]);	
				// fprintf(loc_min, 	"%.10f ",  cp[i].ss_comp[j]*cp[i].factor);	
			}
			fprintf(loc_min, 	"%.10f ",  sp[0].ph_frac_wt[m]);	
			fprintf(loc_min, "\n");
			m += 1;
		}
	}	
	n = 0;
	for (i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1){
			fprintf(loc_min, 	"%s \t %.10f \t %.10f \t", gv.PP_list[i], gv.pp_n[i], PP_ref_db[i].phase_density);
			fprintf(loc_min, 	"%d ",   0);
			fprintf(loc_min, 	"%d ",   gv.len_ox);

			for (int j = 0; j < gv.len_ox; j++){
				fprintf(loc_min, 	"%10s ",   gv.ox[j]);	
				fprintf(loc_min, 	"%.10f ",  sp[0].PP[n].Comp_wt[j]);	
				// fprintf(loc_min, 	"%.10f ",  PP_ref_db[i].Comp[j]*PP_ref_db[i].factor);	
			}
			fprintf(loc_min, 	"%.10f ",  sp[0].ph_frac_wt[m+n]);	
			fprintf(loc_min, "\n");
			n += 1;
		}
	}	
	fprintf(loc_min, "\n");
	fclose(loc_min);


}


/**
 	output used for the matlab interface
*/
void output_matlab(				global_variable 	 gv,
								bulk_info 	 		 z_b,

								PP_ref 				*PP_ref_db,
								SS_ref 				*SS_ref_db,
								csd_phase_set  		*cp,
								stb_system  		*sp
){
	FILE *loc_min;
	char out_lm[255];
	
	int rank, numprocs;
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	int i,j,m,n,k;

	/* output active phase fraction*/
	#ifdef USE_MPI
		if (numprocs==1){	sprintf(out_lm,	"%s_matlab_output.txt"		,gv.outpath); 	}
		else 			{	sprintf(out_lm,	"%s_matlab_output.%i.txt"		,gv.outpath, rank); 	}
	#else
		sprintf(out_lm,	"%s_matlab_output.txt"		,gv.outpath);
	#endif

	loc_min 	= fopen(out_lm, 	"a"); 
	fprintf(loc_min, "============================================================\n");
	
	for (i = 0; i < gv.len_cp; i++){
		if ( cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	"%4s ", cp[i].name);
		}
	}
	for (i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1){
			fprintf(loc_min, 	"%4s ", gv.PP_list[i]);
		}
	}	
	fprintf(loc_min, " {%10.5f, %10.5f} kbar/°C\n\n",z_b.P,z_b.T-273.15);
	
	fprintf(loc_min, "\nEnd-members fractions[wt fr]\n");	

	for (m = 0; m < gv.n_cp_phase; m++){
		fprintf(loc_min, 	" %5s", "");
		for (j = 0; j < sp[0].SS[m].n_em; j++){
			fprintf(loc_min, 	"%10s ", sp[0].SS[m].emNames[j]);
		}
		for (k = j; k < gv.len_ox; k++){
			fprintf(loc_min, 	"%10s ", "-");
		}	
		fprintf(loc_min, "\n");

		fprintf(loc_min, 	" %5s", sp[0].ph[m]);
		for (j = 0; j < sp[0].SS[m].n_em; j++){
			fprintf(loc_min, 	"%10.5f ", sp[0].SS[m].emFrac_wt[j]);
		}
		for (k = j; k < gv.len_ox; k++){
			fprintf(loc_min, 	"%10s ", "-");
		}		
		fprintf(loc_min, "\n");	
	}

	fprintf(loc_min, "\n\nSite fractions:\n");		
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	" %5s", cp[i].name);
			fprintf(loc_min, "\n");	
			for (j = 0; j < (cp[i].n_sf); j++){
				fprintf(loc_min, 	"%8s ", SS_ref_db[cp[i].id].SF_list[j]); // *-1.0 because inequality are given as -x <= 0 in NLopt
			}
			for (k = j; k < 18; k++){
				fprintf(loc_min, 	"%8s ", "-");
			}		
			fprintf(loc_min, "\n");	
			for (j = 0; j < (cp[i].n_sf); j++){
				fprintf(loc_min, 	"%8.5f ", cp[i].sf[j]); // *-1.0 because inequality are given as -x <= 0 in NLopt
			}
			for (k = j; k < 18; k++){
				fprintf(loc_min, 	"%8s ", "-");
			}		
			fprintf(loc_min, "\n");	
		}
	}
	
	fprintf(loc_min, "\n\nOxide compositions [wt fr]:\n");	
	fprintf(loc_min, "%5s"," ");
	for (i = 0; i < gv.len_ox; i++){
		fprintf(loc_min, " %10s", gv.ox[i]);
	}
	fprintf(loc_min, "\n %5s","SYS");
	for (int i = 0; i < gv.len_ox; i++){
		fprintf(loc_min, "%10.5f ",sp[0].bulk_wt[i]);
	}
	fprintf(loc_min, "\n");	

	for (int m = 0; m < gv.n_cp_phase; m++){
		fprintf(loc_min, 	" %5s", sp[0].ph[m]);
		for (int j = 0; j < gv.len_ox; j++){
			fprintf(loc_min, "%10.5f ", sp[0].SS[m].Comp_wt[j]);
		}
		fprintf(loc_min, "\n");
	}
	n = 0;
	for (m = gv.n_cp_phase; m < gv.n_phase; m++){
		fprintf(loc_min, 	" %5s", sp[0].ph[m]);
		for (j = 0; j < gv.len_ox; j++){
			fprintf(loc_min, "%10.5f ", sp[0].PP[n].Comp_wt[j]);
		}
		fprintf(loc_min, "\n");
		n += 1;
	}

	double G;
	fprintf(loc_min, "\n\n");	
	fprintf(loc_min, "Stable mineral assemblage:\n");	
	fprintf(loc_min, "%6s%15s %13s %17s %17s %12s %12s %12s %12s %12s %12s %12s %12s %12s\n","phase","fraction[wt]","G[kJ/mol]" ,"V_molar[cm3/mol]","V_partial[cm3/mol]" ,"Cp[kJ/K/mol]","Rho[kg/m3]","Alpha[1/K]","S[kJ/K/mol]","H[kJ/mol]","BulkMod[GPa]","ShearMod[GPa]","Vp[km/s]","Vs[km/s]");

	n = 0;		
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){

			G = 0.0;
			for (j = 0; j < gv.len_ox; j++){
				G += cp[i].ss_comp[j]*gv.gam_tot[j];
			}

			double n_ox = 0.0;
			for (j = 0; j < gv.len_ox; j++){ n_ox += cp[i].ss_comp[j]; }
			fprintf(loc_min, "%6s", cp[i].name);
			fprintf(loc_min, "%+15.5f %+13.5f %+17.5f %+17.5f %+12.5f %+12.5f %+12.8f %+12.6f %+14.4f %+12.2f %+12.2f %+12.2f %+12.2f",
						sp[0].ph_frac_wt[n],
						G/n_ox,
						cp[i].volume*10./n_ox,
						cp[i].volume*10./n_ox*cp[i].ss_n*cp[i].factor_norm,
						cp[i].phase_cp/n_ox,
						cp[i].phase_density,
						cp[i].phase_expansivity,
						cp[i].phase_entropy,
						cp[i].phase_enthalpy,
						cp[i].phase_bulkModulus/10.,
						cp[i].phase_shearModulus/10.,
						sqrt((cp[i].phase_bulkModulus/10. +4.0/3.0*cp[i].phase_shearModulus/10.)/(cp[i].phase_density/1e3)),
						sqrt(cp[i].phase_shearModulus/10.0/(cp[i].phase_density/1e3)) 
					);
			fprintf(loc_min, "\n");
			n += 1;
		}
	}
	int n_ss = n;
	for (i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1){ 
			double n_ox = 0.0;
			for (j = 0; j < gv.len_ox; j++){ n_ox += PP_ref_db[i].Comp[j]; }
			if (!(n_ox > 0.0)){ n_ox = 0.0; for (j = 0; j < gv.len_ox; j++){ if (PP_ref_db[i].Comp[j] > 0.0){ n_ox += PP_ref_db[i].Comp[j]; } } }
			fprintf(loc_min, "%6s", gv.PP_list[i]);
			fprintf(loc_min, "%+15.5f %+13.5f %+17.5f %+17.5f %+12.5f %+12.5f %+12.8f %+12.6f %+14.4f %+12.2f %+12.2f %+12.2f %+12.2f",
					sp[0].ph_frac_wt[n],
					PP_ref_db[i].gbase/n_ox,
					PP_ref_db[i].volume*10./n_ox,
					PP_ref_db[i].volume*10./n_ox*gv.pp_n[i]*PP_ref_db[i].factor_norm,
					PP_ref_db[i].phase_cp/n_ox,
					PP_ref_db[i].phase_density,
					PP_ref_db[i].phase_expansivity,
					PP_ref_db[i].phase_entropy,
					PP_ref_db[i].phase_enthalpy,
					PP_ref_db[i].phase_bulkModulus/10.,
					PP_ref_db[i].phase_shearModulus/10.,
					sqrt((PP_ref_db[i].phase_bulkModulus/10. +4.0/3.0*PP_ref_db[i].phase_shearModulus/10.)/(PP_ref_db[i].phase_density/1e3)),
					sqrt(PP_ref_db[i].phase_shearModulus/10.0/(PP_ref_db[i].phase_density/1e3))
				);
			fprintf(loc_min, "\n");
			n+=1;
		}
	}
	
	G = 0.0;
	for (j = 0; j < gv.len_ox; j++){
		G += z_b.bulk_rock[j]*gv.gam_tot[j];
	}
	fprintf(loc_min, "%6s %14s %+13.5f %17s %+17.5f %+12.5f %+12.5f %+12.8f %+12.6f %+14.4f %+12.5f %+12.5f %+12.5f %+12.5f\n",
			"SYS",
			" ",
			G,
			" ",
			gv.system_volume_cm3mol,
			gv.system_cp,
			gv.system_density,
			gv.system_expansivity,
			gv.system_entropy,
			gv.system_enthalpy,
			gv.system_bulkModulus,
			gv.system_shearModulus,
			gv.system_Vp,
			gv.system_Vs
	);
	
	/* output solution phase composition */ 	
	fprintf(loc_min, "\n\nGamma[kJ/mol] (chemical potential of oxides):\n");
	for (i = 0; i < gv.len_ox; i++){
		fprintf(loc_min, "%6s %+12.5f\n", gv.ox[i], gv.gam_tot[i]);
	}

	fprintf(loc_min, "\n\nSystem fugacity:\n");
	fprintf(loc_min, 	"%6s %+10e\n", "log10(fO2)",log10(gv.system_fO2));
	fprintf(loc_min, 	"%6s %+10e\n", "log10(dQFM)",log10(gv.system_deltaQFM));

	fprintf(loc_min, "\n\nSystem activity:\n");
	fprintf(loc_min, 	"%6s %+10e\n", "aH2O",gv.system_aH2O);
	fprintf(loc_min, 	"%6s %+10e\n", "aSiO2",gv.system_aSiO2);
	fprintf(loc_min, 	"%6s %+10e\n", "aTiO2",gv.system_aTiO2);
	fprintf(loc_min, 	"%6s %+10e\n", "aAl2O3",gv.system_aAl2O3);
	fprintf(loc_min, 	"%6s %+10e\n", "aMgO",gv.system_aMgO);
	fprintf(loc_min, 	"%6s %+10e\n", "aFeO",gv.system_aFeO);

	fprintf(loc_min, "\n\nG-hyperplane distance[J]:\n");
	for (i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			fprintf(loc_min, 	"%5s %+10e\n", cp[i].name,cp[i].df);
		}
	}
	fprintf(loc_min, "\n\n");

	/* save initial guess for THERMOCALC */
	if (gv.output_matlab == 2){
		fprintf(loc_min, "Initial guess for THERMOCALC\n");
		fprintf(loc_min, "%% ----------------------------------------------------------\n");
		fprintf(loc_min, "%% at P = %10f, T = %10f, for: ",z_b.P,z_b.T-273.15);
		for (i = 0; i < gv.len_cp; i++){
			if ( cp[i].ss_flags[1] == 1){
				if (strlen(cp[i].name) == 1){
					fprintf(loc_min, 	"%1s ", cp[i].name);
				}
				else if (strlen(cp[i].name) == 2){
					fprintf(loc_min, 	"%2s ", cp[i].name);
				}
				else if (strlen(cp[i].name) == 3){
					fprintf(loc_min, 	"%3s ", cp[i].name);
				}
				else if (strlen(cp[i].name) == 4){
					fprintf(loc_min, 	"%4s ", cp[i].name);
				}
				else if (strlen(cp[i].name) == 5){
					fprintf(loc_min, 	"%5s ", cp[i].name);
				}
			}
		}
		for (i = 0; i < gv.len_pp; i++){
			if (gv.pp_flags[i][1] == 1){ 
				if (strlen(gv.PP_list[i]) == 1){
					fprintf(loc_min, "%1s ", gv.PP_list[i]);
				}
				else if (strlen(gv.PP_list[i]) == 2){
					fprintf(loc_min, "%2s ", gv.PP_list[i]);
				}
				else if (strlen(gv.PP_list[i]) == 3){
					fprintf(loc_min, "%3s ", gv.PP_list[i]);
				}
				else if (strlen(gv.PP_list[i]) == 4){
					fprintf(loc_min, "%4s ", gv.PP_list[i]);
				}
				else if (strlen(gv.PP_list[i]) == 5){
					fprintf(loc_min, "%5s ", gv.PP_list[i]);
				}
			}
		}

		fprintf(loc_min, "\n");
		fprintf(loc_min, "%% ----------------------------------------------------------\n");
		fprintf(loc_min, "ptguess %10f %10f\n",z_b.P,z_b.T-273.15);
		fprintf(loc_min, "%% ----------------------------------------------------------\n");
		n = 0;
		for (i = 0; i < gv.len_cp; i++){
			if ( cp[i].ss_flags[1] == 1){
				n +=1;
				for (j = 0; j < SS_ref_db[cp[i].id].n_xeos; j++){
					if (strlen(cp[i].name) == 1){
						fprintf(loc_min, 	"xyzguess %5s(%1s) %10f\n", SS_ref_db[cp[i].id].CV_list[j],cp[i].name, cp[i].xeos[j]);
					}
					else if (strlen(cp[i].name) == 2){
						fprintf(loc_min, 	"xyzguess %5s(%2s) %10f\n", SS_ref_db[cp[i].id].CV_list[j],cp[i].name, cp[i].xeos[j]);
					}
					else if (strlen(cp[i].name) == 3){
						fprintf(loc_min, 	"xyzguess %5s(%3s) %10f\n", SS_ref_db[cp[i].id].CV_list[j],cp[i].name, cp[i].xeos[j]);
					}
					else if (strlen(cp[i].name) == 4){
						fprintf(loc_min, 	"xyzguess %5s(%4s) %10f\n", SS_ref_db[cp[i].id].CV_list[j],cp[i].name, cp[i].xeos[j]);
					}
					else if (strlen(cp[i].name) == 5){
						fprintf(loc_min, 	"xyzguess %5s(%5s) %10f\n", SS_ref_db[cp[i].id].CV_list[j],cp[i].name, cp[i].xeos[j]);
					}
				}
				if (n < n_ss){
					fprintf(loc_min, "%% -----------------------------\n");
				}
				
			}
		}
		fprintf(loc_min, "%% —————————————————————————————\n");
	}


	fclose(loc_min);	
}



/**
  Save final result of minimization
*/
void save_results_function(		global_variable 	 gv,
								bulk_info 	 		 z_b,

								PP_ref 				*PP_ref_db,
								SS_ref 				*SS_ref_db,
								csd_phase_set  		*cp,
								stb_system  		*sp
){
	
	FILE *loc_min;
	char out_lm[255];
	
	int i,j, rank, numprocs;
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	if (gv.output_matlab >= 1){
		output_matlab(					gv,											/** global variables (e.g. Gamma) 	*/
										z_b,										/** bulk-rock informations 			*/
										PP_ref_db,									/** pure phase database 			*/
										SS_ref_db,									/** solution phase database 		*/
										cp,
										sp						);
	}

	if (gv.verbose == 1 && gv.output_matlab == 0){
		output_thermocalc(				gv,											/** global variables (e.g. Gamma) 	*/
										z_b,										/** bulk-rock informations 			*/
										PP_ref_db,									/** pure phase database 			*/
										SS_ref_db,									/** solution phase database 		*/
										cp,
										sp						);
	}
	
	/** ----------------------------------------------------------------------------------------------- **/
	/** MATLAB GRID OUTPUT **/
	if (gv.verbose == 0){
		output_gui(						gv,											/** global variables (e.g. Gamma) 	*/
										z_b,										/** bulk-rock informations 			*/
										PP_ref_db,									/** pure phase database 			*/
										SS_ref_db,									/** solution phase database 		*/
										cp,
										sp						);
	}
};

/**
  Parallel file dump for phase diagrams
*/
void mergeParallelFiles(global_variable gv){

	int i, rank, numprocs,  MAX_LINE_LENGTH=200;
	char out_lm[255];
	char in_lm[255];
	char c; 
	char buf[MAX_LINE_LENGTH];
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	#ifdef USE_MPI
		if (numprocs == 1){ return; }
	#else
		return;
	#endif

	sprintf(out_lm,	"%s_pseudosection_output.txt"		,gv.outpath);
   	FILE *fp2 = fopen(out_lm, "w"); 

	fprintf(fp2, "// NUMBER\tSTATUS[S,R1,R2,F]\tP[kbar]\tT[C]\tG_sys[G]\tBR_norm[wt]\tVp[km/s]\tVs[km/s]\tGAMMA[G]; PHASE[name]\tMODE[wt]\tRHO[kg.m-3]\tX-EOS\n");

	// Open file to be merged 
	for (i = 0; i < numprocs; i++){
		// open file
		sprintf(in_lm,	"%s_pseudosection_output.%i.txt"		,gv.outpath, i);
		FILE *fp1 = fopen(in_lm, "r"); 
		
		fgets(buf, MAX_LINE_LENGTH, fp1);					// skip first line = comment (we don't want to copy that)
	
		// Copy contents of first file to file3.txt 
		while ((c = fgetc(fp1)) != EOF){ 
			fputc(c, fp2); 
		}
		fclose(fp1); 
	}
   fclose(fp2);
}


/**
  Parallel file dump for phase diagrams
*/
void mergeParallel_matlab(global_variable gv){

	int i, rank, numprocs,  MAX_LINE_LENGTH=200;
	char out_lm[255];
	char in_lm[255];
	char c; 
	char buf[MAX_LINE_LENGTH];
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	#ifdef USE_MPI
		if (numprocs == 1){ return; }
	#else
		return;
	#endif

	sprintf(out_lm,	"%s_matlab_output.txt"		,gv.outpath);
   	FILE *fp2 = fopen(out_lm, "w"); 

	// Open file to be merged 
	for (i = 0; i < numprocs; i++){
		// open file
		sprintf(in_lm,	"%s_matlab_output.%i.txt"		,gv.outpath, i);
		FILE *fp1 = fopen(in_lm, "r"); 
		
		fgets(buf, MAX_LINE_LENGTH, fp1);					// skip first line = comment (we don't want to copy that)
	
		// Copy contents of first file to file3.txt 
		while ((c = fgetc(fp1)) != EOF){ 
			fputc(c, fp2); 
		}
		fclose(fp1); 
	}
   fclose(fp2);
}


/**
  Parallel file dump for phase diagrams
*/
void mergeParallel_residual_Files(global_variable gv){

	int i, rank, numprocs,  MAX_LINE_LENGTH=2048;
	char out_lm[255];
	char in_lm[255];
	char c; 
	char buf[MAX_LINE_LENGTH];
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	#ifdef USE_MPI
		if (numprocs == 1){ return; }
	#else
		return;
	#endif
	sprintf(out_lm,	"%s_residual_norm.txt"		,gv.outpath);
   	FILE *fp2 = fopen(out_lm, "w"); 

	// Open file to be merged 
	for (i = 0; i < numprocs; i++){
		// open file
		sprintf(in_lm,	"%s_residual_norm.%i.txt"		,gv.outpath, i);
		FILE *fp1 = fopen(in_lm, "r"); 
		
		fgets(buf, MAX_LINE_LENGTH, fp1);					// skip first line = comment (we don't want to copy that)
	
		// Copy contents of first file to file3.txt 
		while ((c = fgetc(fp1)) != EOF){ 
			fputc(c, fp2); 
		}
		fclose(fp1); 
	}
   fclose(fp2);
}


/**
  Parallel file dump for local minima search
*/
void mergeParallel_LocalMinima_Files(global_variable gv){

	int i, rank, numprocs,  MAX_LINE_LENGTH=200;
	char out_lm[255];
	char in_lm[255];
	char c; 
	char buf[MAX_LINE_LENGTH];
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	#ifdef USE_MPI
		if (numprocs == 1){ return; }
	#else
		return;
	#endif

	sprintf(out_lm,	"%s__LOCAL_MINIMA.txt"		,gv.outpath);
   	FILE *fp2 = fopen(out_lm, "w"); 

	fprintf(fp2, "// PHASE_NAME[char]\tN_x-eos[n]\tN_POINTS\tGAMMA[G]\n");
	fprintf(fp2, "// NUMBER\t INITIAL ENDMEMBER PROPORTIONS[n+1]\tINITIAL_GUESS_x_eos[n]\tFINAL_x-eos[n]\tFINAL ENDMEMBER PROPORTIONS[n+1]\tDRIVING_FORCE[dG]\n");
	

	// Open file to be merged 
	for (i = 0; i < numprocs; i++){
		// open file
		sprintf(in_lm,	"%s__LOCAL_MINIMA.%i.txt"		,gv.outpath, i);
		FILE *fp1 = fopen(in_lm, "r"); 
		
		fgets(buf, MAX_LINE_LENGTH, fp1);					// skip 1th line = comment (we don't want to copy that)
		fgets(buf, MAX_LINE_LENGTH, fp1);					// skip 2nd line = comment (we don't want to copy that)
		if (i>0){
			fgets(buf, MAX_LINE_LENGTH, fp1);				// skip 3rd line = info about Gamma (only needed once)
		}
	
		// Copy contents of first file to file3.txt 
		while ((c = fgetc(fp1)) != EOF){ 
			fputc(c, fp2); 
		}
		fclose(fp1); 
	}
   fclose(fp2); 
}

/**
  Parallel file dump for first stage of levelling minimization only
*/
void mergeParallel_LevellingGamma_Files(global_variable gv){

	int i, rank, numprocs,  MAX_LINE_LENGTH=200;
	char out_lm[255];
	char in_lm[255];
	char c; 
	char buf[MAX_LINE_LENGTH];
	
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	#ifdef USE_MPI
		if (numprocs == 1){ return; }
	#else
		return;
	#endif
	sprintf(out_lm,	"%s__LEVELLING_GAMMA.txt"		,gv.outpath);
   	FILE *fp2 = fopen(out_lm, "w"); 

	fprintf(fp2, "// BULK-ROCK[len_ox]\tP[kbar]\tT[°C]\tGAMMA[G]\n");

	// Open file to be merged 
	for (i = 0; i < numprocs; i++){
		// open file
		sprintf(in_lm,	"%s__LEVELLING_GAMMA.%i.txt"		,gv.outpath, i);
		FILE *fp1 = fopen(in_lm, "r"); 
		
		fgets(buf, MAX_LINE_LENGTH, fp1);					// skip 1th line = comment (we don't want to copy that)
		fgets(buf, MAX_LINE_LENGTH, fp1);					// skip 2nd line = comment (we don't want to copy that)
		if (i>0){
			fgets(buf, MAX_LINE_LENGTH, fp1);					// skip 3rd line = info about Gamma (only needed once)
		}
	
		// Copy contents of first file to file3.txt 
		while ((c = fgetc(fp1)) != EOF){ 
			fputc(c, fp2); 
		}
		fclose(fp1); 
	}
   fclose(fp2); 
}

