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
The purpose is to use G0 of pure-phases and endmembers 
of solid solutions to find out the potential stable       
phases. The final set of SS at equilibrium are contained  
in the estimated leveling assemblage.  

Levelling occurs in two stages:

- Stage 1: levelling using pure species only and a simplex approach
- Stage 2: levelling using progressive solution phase minimization and simplex approach
                     
*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <complex.h> 
#if __APPLE__
	//extern void dgetrf( int* M, int* N, double* A, int* lda, int* ipiv, int* info);
	//extern void dgetrs(char* T, int* N, int* nrhs, double* A, int* lda, int* ipiv, double* B, int* ldb, int* info);
	extern void dgesv( int* n, int* nrhs, double* a, int* lda, int* ipiv, double* b, int* ldb, int* info );
#else
	#include <lapacke.h> 
#endif 

#ifdef USE_MPI
	#include "mpi.h"
#endif

#include "MAGEMin.h"
#include "face_function.h"
#include "simplex_levelling.h"
#include "gem_function.h"
#include "pp_min_function.h"
#include "dump_function.h"
#include "nlopt.h"
#include "toolkit.h"
#include "PGE_function.h"
#include "all_solution_phases.h"
#include "TC_database/DEW_aq_solver.h"

#define SPLX_PEN_PIV 1e-6
#define SPLX_PEN_N   1e-12

/**
  function to calculate delta G (position of potential phases with current G hyperplane*)
*/
void update_dG(	simplex_data *splx_data
){

	simplex_data *d  = (simplex_data *) splx_data;
	double F;
	double minF = 0.0;
	int i,j;

	VecMatMul(	d->B1,
				d->A1,
				d->B,
				d->n_Ox	);
	
	d->dG_B = d->g0_B;
	for ( j = 0; j < d->n_Ox; j++){
		d->dG_B -= d->B1[j]*d->g0_A[j];
	}

	d->ph2swp = -1;	
	if (d->dG_B < d->dG_B_tol){	
		d->min_F  =  d->min_F_tol;												/** max value for F, tentative here because F can tend to +inf */
		for ( i = 0; i < d->n_Ox; i++){
			if (!(d->B1[i] > 1e-10)){ continue; }
			F = (d->n_vec[i])/d->B1[i];
			if (F < d->min_F && F > minF){
				d->min_F  = F;
				d->ph2swp = i;
			}
		}
		for ( i = 0; i < d->n_Ox; i++){
			if (d->ph_id_A[i][0] != 0 || !(fabs(d->B1[i]) > SPLX_PEN_PIV)){ continue; }
			if (!(fabs(d->n_vec[i]) <= SPLX_PEN_N*fabs(d->B1[i]))){ continue; }
			if (d->ph2swp < 0 || d->min_F > 0.0 || fabs(d->B1[i]) > fabs(d->B1[d->ph2swp])){
				d->min_F  = 0.0;
				d->ph2swp = i;
			}
		}
	}
}



/**
  update Gamma using LAPACKE dgesv
*/	
void update_local_gamma(	double *A1, 
							double *g0_A, 
							double *gam, 
							int 	n			){
	int k;
	for (int i = 0; i < n; i++){
		gam[i] = 0.0;
		for (int j = 0; j < n; j++){
			k = i + j*n;
			gam[i] += g0_A[j]*A1[k];
		}
	}
};

/**
  update global Gamma 
*/	
void update_global_gamma( 				bulk_info 			z_b,
										simplex_data 	   *splx_data
){

	simplex_data *d  = (simplex_data *) splx_data;

	/** update gam_tot using solution phase levelling gamma */
	for (int i = 0; i < d->n_Ox; i++){
		d->gamma_delta[z_b.nzEl_array[i]] 	= d->gamma_ss[i] - d->gamma_tot[z_b.nzEl_array[i]];
		d->gamma_tot[z_b.nzEl_array[i]]     = d->gamma_ss[i];
	}	
	
};

/**
  update global Gamma 
*/	
void update_global_gamma_LU( 				bulk_info 			z_b,
											simplex_data 	   *splx_data
){

	simplex_data *d  = (simplex_data *) splx_data;

	int i,j,k,l;

	/* LAPACKE memory allocation */
	int 	nrhs   = 1;													/** number of rhs columns, 1 is vector*/
	int 	lda    = d->n_Ox;											/** leading dimesion of A*/
	int 	ldb    = 1;													/** leading dimension of b*/
	int 	ipiv[d->n_Ox];												/** pivot indices*/
	int 	info;														/** get info from lapacke function*/	

	for (i = 0; i < d->n_Ox;i++){
		d->gamma_ss[i] = d->g0_A[i];
		ipiv[i] = 0;
	}
	for (i = 0; i < d->n_Ox;i++){
		for (j = 0; j < d->n_Ox;j++){
			k = i + j*d->n_Ox;
			l = j + i*d->n_Ox;
			
#if __APPLE__			
			d->Alu[l] = d->A[l];	// apple accelerate uses lapack (colum major) 
#else
			d->Alu[k] = d->A[l];	// lapacke can use row major
#endif
		}
	}

	/**
		call lapacke to solve system of linear equation using LU 
	*/
#if __APPLE__
	
	/*
	// Factorisation
	dgetrf(&d->n_Ox, &d->n_Ox, d->Alu, &d->n_Ox, ipiv, &info);

	char T = 'T';
	dgetrs(						&T,
								&d->n_Ox, 
								&nrhs, 
								d->Alu, 
								&d->n_Ox, 
								ipiv, 
								d->gamma_ss, 
								&d->n_Ox,
								&info				);
	*/
	
	
	dgesv(						&d->n_Ox, 
								&nrhs, 
								d->Alu, 
								&d->n_Ox, 
								ipiv, 
								d->gamma_ss, 
								&d->n_Ox,
								&info	);
	
#else	
	info = LAPACKE_dgesv(		LAPACK_ROW_MAJOR, 
								d->n_Ox, 
								nrhs, 
								d->Alu, 
								lda, 
								ipiv, 
								d->gamma_ss, 
								ldb					);
#endif
	/** update gam_tot using solution phase levelling gamma */
	for (int i = 0; i < d->n_Ox; i++){
		d->gamma_delta[z_b.nzEl_array[i]] 	= d->gamma_ss[i] - d->gamma_tot[z_b.nzEl_array[i]];
		d->gamma_tot[z_b.nzEl_array[i]]     = d->gamma_ss[i];
	}	

};




#define SPLX_REFACTOR_FREQ 16
#define SPLX_PIVOT_MIN     1e-6

static void splx_update_inverse(simplex_data *d, global_variable *gv){
	int    n   = d->n_Ox;
	int    r   = d->ph2swp;
	double piv = d->B1[r];

	if (gv->rank1_update == 0 || d->n_swp % SPLX_REFACTOR_FREQ == 0 || fabs(piv) < SPLX_PIVOT_MIN){
		for (int k = 0; k < n*n; k++){ d->A1[k] = d->A[k];}
		inverseMatrix(	gv->ipiv,
						d->A1,
						n,
						gv->work,
						gv->lwork,
						gv->precond		);
		return;
	}

	double *Xr = &d->A1[r*n];
	double  ip = 1.0/piv;
	for (int i = 0; i < n; i++){ Xr[i] *= ip; }
	for (int c = 0; c < n; c++){
		if (c == r){ continue; }
		double b = d->B1[c];
		if (b == 0.0){ continue; }
		double *Xc = &d->A1[c*n];
		for (int i = 0; i < n; i++){ Xc[i] -= Xr[i]*b; }
	}
}

/**
  function to swp pure phases
*/	
void initialize_initial_guess(		bulk_info 	 		 z_b,
									simplex_data 		*splx_data,
									global_variable 	 gv,
									
									PP_ref 				*PP_ref_db,
									SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;
	int     k;
	

	for (int k = 0; k < d->n_Ox*d->n_Ox; k++){ d->A1[k] = d->A[k];}

	/** inverse guessed assemblage stoechiometry matrix */
	inverseMatrix(	gv.ipiv,
					d->A1,
					d->n_Ox,
					gv.work,
					gv.lwork,
					gv.precond		);

	/** update phase fractions */
	MatVecMul(		d->A1,
					z_b.bulk_rock_cat,
					d->n_vec,
					d->n_Ox		);	

}





/**
  function to swp pure phases
*/	
void swap_pure_phases(				bulk_info 	 		 z_b,
									simplex_data 		*splx_data,
									global_variable 	 gv,
									
									PP_ref 				*PP_ref_db,
									SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;
	int     k;
	
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][0] == 1){
			
			d->g0_B 		= PP_ref_db[i].gbase*PP_ref_db[i].factor;
			d->ph_id_B[0]  	= 1;															/** added phase is a pure species */
			d->ph_id_B[1]	= i;	
			d->ph_id_B[2]	= 0;															/** save pure species index */
		
			/* retrieve the composition in the right (reduced) chemical space */
			for (int j = 0; j < z_b.nzEl_val; j++){
				d->B[j] = PP_ref_db[i].Comp[z_b.nzEl_array[j]]*PP_ref_db[i].factor; 
			}
			
			/** update deltaG with respect to G hyperplane */
			update_dG(splx_data);

			/** swap phase */
			if (d->ph2swp != -1){															/** if the phase can be added */
				d->swp 						   = 1;
				d->n_swp 					  += 1;
				d->ph_id_A[d->ph2swp][0] = d->ph_id_B[0];
				d->ph_id_A[d->ph2swp][1] = d->ph_id_B[1];
				d->ph_id_A[d->ph2swp][2] = d->ph_id_B[2];
				d->g0_A[d->ph2swp] 	     = d->g0_B;
				
				for (int j = 0; j < d->n_Ox; j++){				
					k = d->ph2swp + j*d->n_Ox;
					d->A[k] = d->B[j];
				}
				
				splx_update_inverse(d, &gv);

				/** update phase fractions */
				MatVecMul(		d->A1,
								z_b.bulk_rock_cat,
								d->n_vec,
								d->n_Ox		);	
			}
		}
	}
	
}

/**
  function to swp pure endmembers
*/	
void swap_pure_endmembers(				bulk_info 	 		 z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){

	simplex_data *d  = (simplex_data *) splx_data;

	int     k;
	double factor;

	for (int i = 0; i < gv.len_ss; i++){												/**loop to pass informations from active endmembers */
		// if (SS_ref_db[i].ss_flags[0] == 1 && strcmp( gv.SS_list[i], "aq17") != 0 && strcmp( gv.SS_list[i], "chl") != 0 && strcmp( gv.SS_list[i], "g") != 0 && strcmp( gv.SS_list[i], "ep") != 0 && strcmp( gv.SS_list[i], "fsp") != 0 && strcmp( gv.SS_list[i], "mu") != 0){												/** if SS is not filtered out then continue */
		/* the "!= 0" form here is the evidently-intended fix for a pre-existing
		   "== 1" typo (strcmp only returns exactly 1 by chance, so the old form
		   made this filter dead code for every research group) - but making it
		   live changes tc/um/mantle's existing LP-swap behavior (regression
		   confirmed on tc "um" db, 20kbar/600C: Status 0 -> -1), so it's scoped
		   to "gh" only here; tc/um/mantle keep the old (inert) behavior */
		if ( strcmp(gv.research_group, "gh") == 0 ){										/** if SS is not filtered out then continue */
			if (SS_ref_db[i].ss_flags[0] == 1){												/** if SS is not filtered out then continue */

				for (int l = 0; l < SS_ref_db[i].n_em; l++){	
					/** if bulk-rock satisfy the compositions of endmembers, retrieve their informations */
					if (SS_ref_db[i].z_em[l] == 1.0){ 
						
						/* update normalizing factor for solution models than need it */
						factor 	= z_b.fbc/SS_ref_db[i].ape[l];	

						d->g0_B		  = SS_ref_db[i].gbase[l]*factor;
						d->ph_id_B[0] = 2;														/** added phase is a pure species */
						d->ph_id_B[1] = i;														/** save pure species index */
						d->ph_id_B[2] = 0;														/** save used initial guess */	
						
						/** retrieve the composition in the right (reduced) chemical space */
						for (int j = 0; j < z_b.nzEl_val; j++){
							d->B[j] 	 = SS_ref_db[i].Comp[l][z_b.nzEl_array[j]]*factor; 
						}

						/** update deltaG with respect to G hyperplane */
						update_dG(splx_data);
										
						/** swap phase */
						if (d->ph2swp != -1){													/** if the phase can be added */
							d->swp 						   = 1;
							d->n_swp 					  += 1;
							d->ph_id_A[d->ph2swp][0] = d->ph_id_B[0];
							d->ph_id_A[d->ph2swp][1] = d->ph_id_B[1];
							d->ph_id_A[d->ph2swp][2] = d->ph_id_B[2];
							d->ph_id_A[d->ph2swp][3] = l;
							d->g0_A[d->ph2swp] 	   	 = d->g0_B;
							
							for (int j = 0; j < d->n_Ox; j++){				
								int k = d->ph2swp + j*d->n_Ox;
								d->A[k] = d->B[j];
							}
							splx_update_inverse(d, &gv);

							/** update phase fractions */
							MatVecMul(		d->A1,
											z_b.bulk_rock_cat,
											d->n_vec,
											d->n_Ox		);	
						}
					}
				}
			}}
	}

}

/**
  function to swp solution phase pseudocompounds
*/
static void splx_gamma(simplex_data *d, double *gam){
	for (int j = 0; j < d->n_Ox; j++){
		gam[j] = 0.0;
		for (int i = 0; i < d->n_Ox; i++){ gam[j] += d->A1[j + i*d->n_Ox]*d->g0_A[i]; }
	}
}

static int splx_prefilter(simplex_data *d, const double *gam){
	double dG = d->g0_B;
	for (int j = 0; j < d->n_Ox; j++){ dG -= d->B[j]*gam[j]; }
	if (dG > d->dG_B_tol + 1.0e-9*(1.0 + fabs(d->g0_B))){
		d->dG_B   = dG;
		d->ph2swp = -1;
		return 1;
	}
	return 0;
}

void swap_pseudocompounds(				bulk_info 	 		 z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;

	int     i,j,k,l, max_n_pc;
	
	double gam[d->n_Ox];
	splx_gamma(d, gam);
	for ( i = 0; i < gv.len_ss; i++){										/**loop to pass informations from active endmembers */
		if (SS_ref_db[i].ss_flags[0] == 1){

			max_n_pc = SS_ref_db[i].tot_pc[0] ;

			for ( l = 0; l < max_n_pc; l++){

				d->g0_B		  = SS_ref_db[i].G_pc[l];
				d->ph_id_B[0] = 3;														/** added phase is a pure species */
				d->ph_id_B[1] = i;														/** save solution phase index */
				d->ph_id_B[2] = 0;														/** save pseudocompound index */
			
				/* retrieve the composition in the right (reduced) chemical space */
				for ( j = 0; j < z_b.nzEl_val; j++){
					d->B[j] = SS_ref_db[i].comp_pc[l][z_b.nzEl_array[j]]; 
				}

				/** update deltaG with respect to G hyperplane */
				if (!splx_prefilter(d, gam)){ update_dG(splx_data); }
				
				/** save updated driving force */
				SS_ref_db[i].DF_pc[l] = d->dG_B;
				
				/** swap phase */
				if (d->ph2swp != -1){													/** if the phase can be added */
					d->swp 				 	 = 1;
					d->n_swp 				+= 1;
					d->ph_id_A[d->ph2swp][0] = d->ph_id_B[0];
					d->ph_id_A[d->ph2swp][1] = d->ph_id_B[1];
					d->ph_id_A[d->ph2swp][2] = d->ph_id_B[2];
					d->ph_id_A[d->ph2swp][3] = l;									/** save pseudocompound number */
					d->g0_A[d->ph2swp] 	     = d->g0_B;
					
					for ( j = 0; j < d->n_Ox; j++){				
						 k = d->ph2swp + j*d->n_Ox;
						d->A[k] = d->B[j];
					}
					
					splx_update_inverse(d, &gv);

					/** update phase fractions */
					MatVecMul(		d->A1,
									z_b.bulk_rock_cat,
									d->n_vec,
									d->n_Ox		);
					splx_gamma(d, gam);
				}
			}
		}
	}
}

/**
  function to swp solution phase pseudocompounds during PGE iterations
*/	
void swap_PGE_pseudocompounds(			bulk_info 	 		 z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;

	int     k, max_n_Ppc;
	
	double gam[d->n_Ox];
	splx_gamma(d, gam);
	for (int i = 0; i < gv.len_ss; i++){										/**loop to pass informations from active endmembers */
		if (SS_ref_db[i].ss_flags[0] == 1){

			max_n_Ppc = SS_ref_db[i].tot_Ppc;

			for (int l = 0; l < max_n_Ppc; l++){

				d->g0_B		  = SS_ref_db[i].G_Ppc[l];
				d->ph_id_B[0] = 3;														/** added phase is a pure species */
				d->ph_id_B[1] = i;														/** save solution phase index */
				d->ph_id_B[2] = 0;														/** save pseudocompound index */
			
				/* retrieve the composition in the right (reduced) chemical space */
				for (int j = 0; j < z_b.nzEl_val; j++){
					d->B[j] = SS_ref_db[i].comp_Ppc[l][z_b.nzEl_array[j]]; 
				}

				/** update deltaG with respect to G hyperplane */
				if (!splx_prefilter(d, gam)){ update_dG(splx_data); }
				
				/** save updated driving force */
				SS_ref_db[i].DF_Ppc[l] = d->dG_B;

				/** swap phase */
				if (d->ph2swp != -1){													/** if the phase can be added */
					d->swp 				 	 = 1;
					d->n_swp 				+= 1;
					d->ph_id_A[d->ph2swp][0] = d->ph_id_B[0];
					d->ph_id_A[d->ph2swp][1] = d->ph_id_B[1];
					d->ph_id_A[d->ph2swp][2] = d->ph_id_B[2];
					d->ph_id_A[d->ph2swp][3] = l;										/** save pseudocompound number */
					d->g0_A[d->ph2swp] 	     = d->g0_B;
					d->stage[d->ph2swp] 	 = 1;										/** just to indicate that the phase belongs to stage 2 of LP */
					
					for (int j = 0; j < d->n_Ox; j++){				
						int k = d->ph2swp + j*d->n_Ox;
						d->A[k] = d->B[j];
					}
					
					splx_update_inverse(d, &gv);

					/** update phase fractions */
					MatVecMul(		d->A1,
									z_b.bulk_rock_cat,
									d->n_vec,
									d->n_Ox		);
					splx_gamma(d, gam);
				}
			}
		}
	}

}


/**
  function to run simplex linear programming 
*/	
void fill_simplex_arrays_A(				bulk_info 	 		 z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){

	simplex_data *d  = (simplex_data *) splx_data;
	/* fill reference assemblage */

	for (int k = 0; k < z_b.nzEl_val; k++) {
		d->g0_A[k]    		    = 1e6;								/** penalty G CHECKTHISOUT */
		d->ph_id_A[k][0]  	    = 0;								/** phase_id for penalty phase */
		d->A[k+k*z_b.nzEl_val]  = 1.0;								/** eye matrix for stoichiometry */
		d->A1[k+k*z_b.nzEl_val] = 1.0;
		d->n_vec[k] 		    = z_b.bulk_rock[z_b.nzEl_array[k]];	/** initial phase fraction simply corresponds to the bulk rock composition Ax = br */
	}

}

/**
	print levelling informations 
*/
void print_levelling(		bulk_info 	 		 z_b,
							global_variable 	 gv,
							
							PP_ref 				*PP_ref_db,
							SS_ref 				*SS_ref_db
){
	int max_n_pc;
	
	printf("\n");
	printf("DISPLAY SWAP NUMBER FOR EACH PC\n");
	printf("-------------------------------\n");
	for (int i = 0; i < gv.len_ss; i++){

		int n_em = SS_ref_db[i].n_em;
		max_n_pc = SS_ref_db[i].tot_pc[0] ;	

		for (int l = 0; l < max_n_pc; l++){
			SS_ref_db[i].DF_pc[l] = SS_ref_db[i].G_pc[l];
			for (int j = 0; j < gv.len_ox; j++) {
				SS_ref_db[i].DF_pc[l] -= SS_ref_db[i].comp_pc[l][j]*gv.gam_tot[j];
			}
			
			// if (SS_ref_db[i].DF_pc[l] < 1.0){
				printf(" %4s %04d #stage %04d | ",gv.SS_list[i],l,SS_ref_db[i].info[l]);
				printf("DF: %+4f | ", SS_ref_db[i].DF_pc[l]);
				//for (int j = 0; j < SS_ref_db[i].n_xeos; j++){
					//printf(" %+4f",SS_ref_db[i].xeos_pc[l][j]);
				//}
				//for (int k = SS_ref_db[i].n_xeos; k < 10; k++){
					//printf(" %4s","-");
				//}
				//printf(" | ");

				// for (int j = 0; j < SS_ref_db[i].n_em; j++){
				// 	for (int k = 0; k < gv.len_ox; k++) {
				// 		SS_ref_db[i].mu_pc[l][j] -= SS_ref_db[i].comp_pc[l][k]*gv.gam_tot[k];
				// 	}
				// 	printf(" %+4f",SS_ref_db[i].mu_pc[l][j]);
				// }
				for (int k = SS_ref_db[i].n_em; k < 11; k++){
					printf(" %4s","-");
				}
				printf(" | ");
				for (int j = 0; j < SS_ref_db[i].n_em; j++){
					printf(" %+4f",SS_ref_db[i].p_pc[l][j]);
				}
				for (int k = SS_ref_db[i].n_em; k < 11; k++){
					printf(" %4s","-");
				}
				printf("\n");

			// }
		}
	}
}

/**
	Generate pseudocompounds
*/
static void store_em_pseudocompound(	int 		 		 ss,
										bulk_info 	 		 z_b,
										global_variable 	 gv,
										simplex_data 		*d,
										SS_ref 				*SS_ref_db,
										obj_type 			*SS_objective,
										double 				*xeos				){
	int n_x = SS_ref_db[ss].n_xeos;
	for (int i = 0; i < n_x; i++){
		if (xeos[i] > SS_ref_db[ss].bounds_ref[i][1]){ xeos[i] = SS_ref_db[ss].bounds_ref[i][1]; }
		if (xeos[i] < SS_ref_db[ss].bounds_ref[i][0]){ xeos[i] = SS_ref_db[ss].bounds_ref[i][0]; }
	}
	double G = (*SS_objective[ss])(n_x, xeos, NULL, &SS_ref_db[ss]);
	if (isnan(G) || isinf(G)){ return; }
	for (int i = 0; i < SS_ref_db[ss].n_sf; i++){
		if (SS_ref_db[ss].sf[i] < 0.0 || isnan(SS_ref_db[ss].sf[i]) || isinf(SS_ref_db[ss].sf[i])){ return; }
	}
	for (int j = 0; j < gv.len_ox; j++){
		SS_ref_db[ss].ss_comp[j] = 0.0;
		for (int i = 0; i < SS_ref_db[ss].n_em; i++){
			SS_ref_db[ss].ss_comp[j] += SS_ref_db[ss].Comp[i][j]*SS_ref_db[ss].p[i]*SS_ref_db[ss].z_em[i];
		}
	}
	if (SS_ref_db[ss].id_pc[0] >= SS_ref_db[ss].n_pc){
		SS_ref_db[ss].id_pc[0] = 0;
		printf("MAXIMUM PC REACHED for %4s\n", gv.SS_list[ss]);
	}
	int m_pc = SS_ref_db[ss].id_pc[0];
	SS_ref_db[ss].info[m_pc]      = 0;
	SS_ref_db[ss].factor_pc[m_pc] = SS_ref_db[ss].factor;
	SS_ref_db[ss].DF_pc[m_pc]     = G;
	for (int j = 0; j < gv.len_ox; j++){ SS_ref_db[ss].comp_pc[m_pc][j] = SS_ref_db[ss].ss_comp[j]*SS_ref_db[ss].factor; }
	for (int j = 0; j < SS_ref_db[ss].n_em; j++){ SS_ref_db[ss].p_pc[m_pc][j] = SS_ref_db[ss].p[j]; }
	for (int j = 0; j < n_x; j++){ SS_ref_db[ss].xeos_pc[m_pc][j] = xeos[j]; }
	SS_ref_db[ss].G_pc[m_pc] = G;
	SS_ref_db[ss].id_pc[0]  += 1;
	if (SS_ref_db[ss].tot_pc[0] < SS_ref_db[ss].n_pc){ SS_ref_db[ss].tot_pc[0] += 1; }
}

void generate_pseudocompounds(	int 		 		 ss,
								bulk_info 	 		 z_b,
								global_variable 	 gv,
								simplex_data 		*splx_data,
								SS_ref 				*SS_ref_db,
								PC_ref 				*SS_pc_xeos,
								obj_type 			*SS_objective,
								P2X_type 			*P2X_read				){

	simplex_data *d  = (simplex_data *) splx_data;
	struct ss_pc get_ss_pv;							
	double sum, G, df, ape;
	int i,j,k,l,p,swp;
	int m_pc    = 0;								/** pseudocompound index to store negative DF vallues */
	
	/* change of base using Gamma */
	for (int k = 0; k < SS_ref_db[ss].n_em; k++) {
		SS_ref_db[ss].gb_lvl[k] = SS_ref_db[ss].gbase[k];
	}

	int rg_br_gh = (strcmp(gv.research_group, "br") == 0 || strcmp(gv.research_group, "gh") == 0);
	int rg_sb    = (strcmp(gv.research_group, "sb") == 0);
	int ns_pc    = (strcmp(gv.research_group, "tc") == 0 || strcmp(gv.research_group, "sb") == 0 || strcmp(gv.research_group, "br") == 0 || strcmp(gv.research_group, "gh") == 0) ? ns_pc_mode(gv, &SS_ref_db[ss]) : 0;

	if (ns_pc == 2){ return; }
	int rg_gh    = (strcmp(gv.research_group, "gh") == 0);
	int n_pv     = (SS_ref_db[ss].n_xeos > SS_ref_db[ss].n_em) ? SS_ref_db[ss].n_xeos : SS_ref_db[ss].n_em;

	for (int k = 0; k < gv.n_SS_PC[ss]; k++){
		for (int i = 0; i < n_pv; i++){
			get_ss_pv.xeos_pc[i] = SS_pc_xeos[ss].ss_pc_xeos[k].xeos_pc[i];
		}

		if (rg_br_gh || rg_sb){
			double pc_sum = 0.0;
			for (int i = 0; i < SS_ref_db[ss].n_xeos; i++){
				if (SS_ref_db[ss].z_em[i] == 0.0){
					get_ss_pv.xeos_pc[i] = 0.0;
				}
				pc_sum += get_ss_pv.xeos_pc[i];
			}
			if (pc_sum > 0.0){
				for (int i = 0; i < SS_ref_db[ss].n_xeos; i++){
					get_ss_pv.xeos_pc[i] /= pc_sum;
				}
			}
		}

		/* TMP, not so elegant way to deal with cases were an oxide of the bulk rock composition = 0.0 */	
		for (int i = 0; i < SS_ref_db[ss].n_xeos; i++){
			if (get_ss_pv.xeos_pc[i] > SS_ref_db[ss].bounds_ref[i][1]){
				get_ss_pv.xeos_pc[i] = SS_ref_db[ss].bounds_ref[i][1];
			}
			if (get_ss_pv.xeos_pc[i] < SS_ref_db[ss].bounds_ref[i][0]){
				get_ss_pv.xeos_pc[i] = SS_ref_db[ss].bounds_ref[i][0];
			}
		}
		if (ns_pc == 1 && !ns_project_x(gv, &SS_ref_db[ss], get_ss_pv.xeos_pc)){ continue; }
		if (SS_ref_db[ss].ns_mode == 5 && DEW_XW_MIN > 0.0){
			int 	w   = SS_ref_db[ss].n_xeos - 1;
			double 	xw  = get_ss_pv.xeos_pc[w];
			if (xw < DEW_XW_MIN && xw < 1.0){
				double a = (DEW_XW_MIN - xw)/(1.0 - xw);
				for (int i = 0; i < SS_ref_db[ss].n_xeos; i++){ get_ss_pv.xeos_pc[i] *= (1.0 - a); }
				get_ss_pv.xeos_pc[w] += a;
			}
		}

		G 	= (*SS_objective[ss])(SS_ref_db[ss].n_xeos, get_ss_pv.xeos_pc, 	NULL, &SS_ref_db[ss]);

		SS_ref_db[ss].sf_ok = 1;
		for (int i = 0; i < SS_ref_db[ss].n_sf && !rg_sb; i++){
			if (SS_ref_db[ss].sf[i] < 0.0 || isnan(SS_ref_db[ss].sf[i]) == 1|| isinf(SS_ref_db[ss].sf[i]) == 1){
				SS_ref_db[ss].sf_ok = 0;
				SS_ref_db[ss].sf_id = i;
				break;
			}
		}

		/* gh phases only: Sigma(p)=1 sanity check - see the matching check
		   in PC_function (TC_database/objective_functions.c) for the full
		   explanation; not needed for tc/sb, whose last endmember is
		   always the implicit dependent 1-sum(others) variable. */
		if (SS_ref_db[ss].sf_ok == 1 && rg_gh){
			double sum_p = 0.0;
			for (int i = 0; i < SS_ref_db[ss].n_em; i++){
				sum_p += SS_ref_db[ss].p[i];
			}
			if (fabs(sum_p - 1.0) > 1.0e-4){
				SS_ref_db[ss].sf_ok = 0;
			}
		}

		/* get composition of solution phase */
		for (j = 0; j < gv.len_ox; j++){
			SS_ref_db[ss].ss_comp[j] = 0.0;
			for (i = 0; i < SS_ref_db[ss].n_em; i++){
				SS_ref_db[ss].ss_comp[j] += SS_ref_db[ss].Comp[i][j]*SS_ref_db[ss].p[i]*SS_ref_db[ss].z_em[i];
			} 
		}

		df = G;
		for (int j = 0; j < d->n_Ox; j++) {
			df -= SS_ref_db[ss].ss_comp[z_b.nzEl_array[j]]*d->gamma_tot[z_b.nzEl_array[j]]*SS_ref_db[ss].factor;
		}

		/** store 
		 * pseudocompound */
		if ( (df < gv.max_G_pc || k % 10 == 0) && SS_ref_db[ss].sf_ok == 1){	/** if the driving force is lower than the filter or if it is the last one */

			/* bounds check > ring-buffer */
    		if (SS_ref_db[ss].id_pc[0] >= SS_ref_db[ss].n_pc){ 
        		SS_ref_db[ss].id_pc[0] = 0; 
        		printf("MAXIMUM PC REACHED for %4s\n", gv.SS_list[ss]);
    		}

			m_pc = SS_ref_db[ss].id_pc[0];
			SS_ref_db[ss].info[m_pc]      = 0;
			SS_ref_db[ss].factor_pc[m_pc] = SS_ref_db[ss].factor;
			SS_ref_db[ss].DF_pc[m_pc]     = G;
			
			/* get pseudocompound composition */
			for ( j = 0; j < gv.len_ox; j++){				
				SS_ref_db[ss].comp_pc[m_pc][j] = SS_ref_db[ss].ss_comp[j]*SS_ref_db[ss].factor;	/** composition */
			}
			for ( j = 0; j < SS_ref_db[ss].n_em; j++){												/** save coordinates */
				SS_ref_db[ss].p_pc[m_pc][j]  = SS_ref_db[ss].p[j];																					
			}
			/* save xeos */
			for ( j = 0; j < SS_ref_db[ss].n_xeos; j++){		
				SS_ref_db[ss].xeos_pc[m_pc][j] = get_ss_pv.xeos_pc[j];							/** compositional variables */
			}	
			
			SS_ref_db[ss].G_pc[m_pc] = G;
			
			/* add increment to the number of considered phases */
			SS_ref_db[ss].id_pc[0]   += 1;
			/* only increase tot_pc if ring buffer not filled*/
			if (SS_ref_db[ss].tot_pc[0] < SS_ref_db[ss].n_pc){
        		SS_ref_db[ss].tot_pc[0] += 1;
    		}
		}
	}

	if (P2X_read != NULL && gv.face_n > 0 && strcmp(gv.research_group, "tc") == 0 && gv.solver == 0 && gv.ss_solver > 0){
		int n_em = SS_ref_db[ss].n_em, n_act = 0;
		for (int e = 0; e < n_em; e++){ if (SS_ref_db[ss].z_em[e] == 1.0){ n_act += 1; } }
		for (int e = 0; e < n_em && n_act >= 1; e++){
			if (SS_ref_db[ss].z_em[e] != 1.0){ continue; }
			for (int jj = 0; jj < n_em; jj++){ SS_ref_db[ss].p[jj] = (SS_ref_db[ss].z_em[jj] == 1.0) ? gv.em2ss_shift : 0.0; }
			SS_ref_db[ss].p[e] = 1.0 - gv.em2ss_shift*(n_act - 1);
			(*P2X_read[ss])(&SS_ref_db[ss], gv.bnd_val);
			double xeos[SS_ref_db[ss].n_xeos];
			for (int jj = 0; jj < SS_ref_db[ss].n_xeos; jj++){ xeos[jj] = SS_ref_db[ss].iguess[jj]; }
			if (ns_pc == 1 && !ns_project_x(gv, &SS_ref_db[ss], xeos)){ continue; }
			store_em_pseudocompound(ss, z_b, gv, d, SS_ref_db, SS_objective, xeos);
		}
	}
}


/** 
  Get bounds for pseudocompounds compositional bounds after levelling
*/
void reduce_ss_list( SS_ref 			*SS_ref_db,
					 global_variable 	 gv				){
						 
	int max_n_pc;			 
	int phase_on;
	if (gv.face_n > 0){ return; }
	for (int iss = 0; iss < gv.len_ss; iss++){										/**loop to pass informations from active endmembers */
		if (SS_ref_db[iss].ss_flags[0] == 1){
			phase_on = 0;
			
			max_n_pc = SS_ref_db[iss].tot_pc[0] ;
			
			for (int l = 0; l < max_n_pc; l++){
				/* if the driving force of the pseudocompound is lower to the filter then consider it */
				if (SS_ref_db[iss].DF_pc[l]*SS_ref_db[iss].factor_pc[l] < gv.bnd_filter_pc){
					phase_on = 1;
				}	
			}
			/* if no generated pseudocompound are close to the hyperplane then turn off the solution phase */
			if (phase_on == 0){
				if (gv.verbose > 0){
					printf("  -> deleted = %s\n",gv.SS_list[iss]);
				}
				SS_ref_db[iss].ss_flags[0] = 0;
				SS_ref_db[iss].ss_flags[1] = 0;
				SS_ref_db[iss].ss_flags[2] = 0;
				SS_ref_db[iss].ss_flags[3] = 1;
			}
		}
	}				 
}

global_variable update_global_info(		bulk_info 	 		 z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PC_type             *PC_read,
										P2X_type 			*P2X_read,
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db,
										csd_phase_set  		*cp
){	
	simplex_data *d  = (simplex_data *) splx_data;

	face_project_gamma(gv, d->gamma_tot);

	/* copy gamma total to the global variables */
	for (int i = 0; i < gv.len_ox; i++){
		gv.gam_tot[i]   = d->gamma_tot[i];
		gv.gam_tot_0[i] = d->gamma_tot[i];
	}

	double distance;
	double min_distance;
	double mid_dG;
	
	int ph_id, npc, id, id_min_distance;
	int id_cp = 0;
	int pc_id;
	int em_id;
	int phase_on[gv.len_ss];
	int i, j, k, ii;
	int m_pc;
	
	/* initialize phase active in the considered assemblage */
	for (i = 0; i < gv.len_ss; i++){
		phase_on[i] = 0;
	}

	/** 
		get initial conditions for active phases
	*/
	for (i = 0; i < d->n_Ox; i++){

		ph_id 		= d->ph_id_A[i][1];
		// printf(" %d %d ",i,d->ph_id_A[i][0]);
		/* if phase is a pure species */
		if (d->ph_id_A[i][0] == 1 ){

			gv.pp_flags[ph_id][1] 	= 1;
			gv.pp_flags[ph_id][2] 	= 0;
			gv.pp_n[ph_id]          = d->n_vec[i];
			gv.n_pp_phase		   += 1;
			gv.n_phase 			   += 1;
		}
		/* pure endmembers as solution phase */
		if (d->ph_id_A[i][0] == 2){

			phase_on[ph_id] 		= 1;
			em_id 					= d->ph_id_A[i][3];

			for (j = 0; j < SS_ref_db[ph_id].n_em; j++) {	
				SS_ref_db[ph_id].p[j] = gv.em2ss_shift;
			}
			SS_ref_db[ph_id].p[em_id] = 1.0 - gv.em2ss_shift*SS_ref_db[ph_id].n_em;

			(*P2X_read[ph_id])(		&SS_ref_db[ph_id],
									gv.bnd_val					);

			/* get unrotated gbase - PC_function's objective functions (e.g. obj_DEW) read
			   d->gb_lvl, not d->gbase, by convention (see obj_DEW's own comment). This
			   call was missing here (present in the equivalent block in dump_function.c's
			   fill_output_struct), leaving gb_lvl stale/unrefreshed for this point whenever
			   the simplex levelling picks a phase's pure single endmember as an initial
			   candidate - most consequential for DEW, whose objective function derives
			   real G/mu from gb_lvl via DEW_aq_evaluate every time it's called, unlike
			   phases that only read it while NLopt is actively minimizing (and so almost
			   always found it already fresh from that same call chain). */
			SS_ref_db[ph_id] = non_rot_hyperplane(	gv,
													SS_ref_db[ph_id]			);

			SS_ref_db[ph_id] = PC_function(	gv,
											PC_read,
											SS_ref_db[ph_id],
											z_b,
											ph_id 					);

			strcpy(cp[id_cp].name,gv.SS_list[ph_id]);				/* get phase name */	
			
			cp[id_cp].split 		= 0;							
			cp[id_cp].id 			= ph_id;						/* get phase id */
			cp[id_cp].n_xeos		= SS_ref_db[ph_id].n_xeos;		/* get number of compositional variables */
			cp[id_cp].n_em			= SS_ref_db[ph_id].n_em;		/* get number of endmembers */
			cp[id_cp].n_sf			= SS_ref_db[ph_id].n_sf;		/* get number of site fractions */
			
			cp[id_cp].df			= 0.0;
			cp[id_cp].factor		= SS_ref_db[ph_id].factor;	
			
			cp[id_cp].ss_flags[0] 	= 1;							/* set flags */
			cp[id_cp].ss_flags[1] 	= 1;
			cp[id_cp].ss_flags[2] 	= 0;
			
			cp[id_cp].ss_n          = d->n_vec[i];			/* get initial phase fraction */
			
			for (ii = 0; ii < SS_ref_db[ph_id].n_em; ii++){
				cp[id_cp].p_em[ii]  = SS_ref_db[ph_id].p[ii];
			}
			for (ii = 0; ii < SS_ref_db[ph_id].n_xeos; ii++){
				cp[id_cp].dguess[ii]  = SS_ref_db[ph_id].iguess[ii];
				cp[id_cp].xeos[ii]    = SS_ref_db[ph_id].iguess[ii];
			}

			gv.n_solvi[ph_id] 	   += 1;
			id_cp 				   += 1;
			gv.len_cp 			   += 1;
			gv.n_cp_phase 		   += 1;
			gv.n_phase             += 1;

			/** 
			   add PC to Ppc list 
			*/
			if (SS_ref_db[ph_id].id_Ppc >= SS_ref_db[ph_id].n_Ppc){ SS_ref_db[ph_id].id_Ppc = 0; printf("MAXIMUM STORAGE SPACE FOR PC IS REACHED, INCREASED #PC_MAX\n");}
			m_pc = SS_ref_db[ph_id].id_Ppc;

			SS_ref_db[ph_id].info_Ppc[m_pc]   = 2;
			SS_ref_db[ph_id].DF_Ppc[m_pc]     = SS_ref_db[ph_id].df;
			
			/* get pseudocompound composition */
			for ( j = 0; j < gv.len_ox; j++){				
				SS_ref_db[ph_id].comp_Ppc[m_pc][j] = SS_ref_db[ph_id].ss_comp[j]*SS_ref_db[ph_id].factor;	/** composition */
			}
			for ( j = 0; j < SS_ref_db[ph_id].n_em; j++){												/** save coordinates */
				SS_ref_db[ph_id].p_Ppc[m_pc][j]    = SS_ref_db[ph_id].p[j];										
				SS_ref_db[ph_id].mu_Ppc[m_pc][j]   = SS_ref_db[ph_id].mu[j];										
			}
			/* save xeos */
			for ( j = 0; j < SS_ref_db[ph_id].n_xeos; j++){		
				SS_ref_db[ph_id].xeos_Ppc[m_pc][j] = SS_ref_db[ph_id].iguess[j];							/** compositional variables */
			}	
			SS_ref_db[ph_id].G_Ppc[m_pc] = SS_ref_db[ph_id].df;
			
			/* add increment to the number of considered phases */
			if (SS_ref_db[ph_id].tot_Ppc < SS_ref_db[ph_id].n_Ppc){
				SS_ref_db[ph_id].tot_Ppc += 1;
			}
			else{
				SS_ref_db[ph_id].tot_Ppc = SS_ref_db[ph_id].n_Ppc;
			}
			SS_ref_db[ph_id].id_Ppc  += 1;


		}
		
		/* solution phase */
		if (d->ph_id_A[i][0] == 3){

			pc_id 					= d->ph_id_A[i][3];
			phase_on[ph_id] 		= 1;
			
			strcpy(cp[id_cp].name,gv.SS_list[ph_id]);				/* get phase name */	
			
			cp[id_cp].split 		= 0;							
			cp[id_cp].id 			= ph_id;						/* get phase id */
			cp[id_cp].n_xeos		= SS_ref_db[ph_id].n_xeos;		/* get number of compositional variables */
			cp[id_cp].n_em			= SS_ref_db[ph_id].n_em;		/* get number of endmembers */
			cp[id_cp].n_sf			= SS_ref_db[ph_id].n_sf;		/* get number of site fractions */
			
			cp[id_cp].df			= SS_ref_db[ph_id].DF_pc[pc_id];
			cp[id_cp].factor		= SS_ref_db[ph_id].factor_pc[pc_id];	
			
			cp[id_cp].ss_flags[0] 	= 1;							/* set flags */
			cp[id_cp].ss_flags[1] 	= 1;
			cp[id_cp].ss_flags[2] 	= 0;
			
			cp[id_cp].ss_n          = d->n_vec[i];			/* get initial phase fraction */
			
			for (int ii = 0; ii < SS_ref_db[ph_id].n_em; ii++){
				cp[id_cp].p_em[ii]  = SS_ref_db[ph_id].p_pc[pc_id][ii];
			}
			for (int ii = 0; ii < SS_ref_db[ph_id].n_xeos; ii++){
				cp[id_cp].dguess[ii]  = SS_ref_db[ph_id].xeos_pc[pc_id][ii];
				cp[id_cp].xeos[ii]    = SS_ref_db[ph_id].xeos_pc[pc_id][ii];
			}

			gv.n_solvi[ph_id] 	   += 1;
			id_cp 				   += 1;
			gv.len_cp 			   += 1;
			gv.n_cp_phase 		   += 1;
			gv.n_phase             += 1;


			/** 
			   add PC to Ppc list 
			*/
			if (SS_ref_db[ph_id].id_Ppc >= SS_ref_db[ph_id].n_Ppc){ SS_ref_db[ph_id].id_Ppc = 0; printf("MAXIMUM STORAGE SPACE FOR PC IS REACHED, INCREASED #PC_MAX\n");}
			m_pc = SS_ref_db[ph_id].id_Ppc;

			SS_ref_db[ph_id].info_Ppc[m_pc]   = SS_ref_db[ph_id].info[pc_id];
			SS_ref_db[ph_id].DF_Ppc[m_pc]     = SS_ref_db[ph_id].DF_pc[pc_id];
			
			/* get pseudocompound composition */
			for ( j = 0; j < gv.len_ox; j++){				
				SS_ref_db[ph_id].comp_Ppc[m_pc][j] = SS_ref_db[ph_id].comp_pc[pc_id][j];	/** composition */
			}
			for ( j = 0; j < SS_ref_db[ph_id].n_em; j++){												/** save coordinates */
				SS_ref_db[ph_id].p_Ppc[m_pc][j]  = SS_ref_db[ph_id].p_pc[pc_id][j];										
				// SS_ref_db[ph_id].mu_Ppc[m_pc][j] = SS_ref_db[ph_id].mu_pc[pc_id][j];										
			}
			/* save xeos */
			for ( j = 0; j < SS_ref_db[ph_id].n_xeos; j++){		
				SS_ref_db[ph_id].xeos_Ppc[m_pc][j] = SS_ref_db[ph_id].xeos_pc[pc_id][j];							/** compositional variables */
			}	
			SS_ref_db[ph_id].G_Ppc[m_pc] = SS_ref_db[ph_id].G_pc[pc_id];
			
			/* add increment to the number of considered phases */
			if (SS_ref_db[ph_id].tot_Ppc < SS_ref_db[ph_id].n_Ppc){
				SS_ref_db[ph_id].tot_Ppc += 1;
			}
			else{
				SS_ref_db[ph_id].tot_Ppc = SS_ref_db[ph_id].n_Ppc;
			}
			SS_ref_db[ph_id].id_Ppc  += 1;

		}
	}

	/** 
		get initial conditions for phases not active but close to the G-hyperplane (not predicted to be stable during levelling)
	*/
	int max_n_pc;
	double pc_df;
	for (int i = 0; i < gv.len_ss; i++){
		ph_id = i;
		if (phase_on[i] == 0 && SS_ref_db[i].ss_flags[0] == 1){
			pc_id	 = -1;
			pc_df 	 = 1e6;
			max_n_pc = SS_ref_db[i].tot_pc[0] ;
			
			for (int l = 0; l < max_n_pc; l++){
				if (SS_ref_db[i].DF_pc[l]*SS_ref_db[i].factor_pc[l] < pc_df){
					pc_df   = SS_ref_db[i].DF_pc[l]*SS_ref_db[i].factor_pc[l];
					pc_id	= l;
				}	
			}
			
			if (pc_id != -1){
				strcpy(cp[id_cp].name,gv.SS_list[ph_id]);				/* get phase name */	
				
				cp[id_cp].id 			= ph_id;						/* get phaseid */
				cp[id_cp].n_xeos		= SS_ref_db[ph_id].n_xeos;		/* get number of compositional variables */
				cp[id_cp].n_em			= SS_ref_db[ph_id].n_em;		/* get number of endmembers */
				cp[id_cp].n_sf			= SS_ref_db[ph_id].n_sf;		/* get number of site fractions */
					
				cp[id_cp].df			= SS_ref_db[ph_id].DF_pc[pc_id];
				cp[id_cp].factor		= SS_ref_db[ph_id].factor_pc[pc_id];	
				
				cp[id_cp].ss_flags[0] 	= 1;							/* set flags */
				cp[id_cp].ss_flags[1] 	= 0;
				cp[id_cp].ss_flags[2] 	= 1;
				
				cp[id_cp].ss_n          = 0.0;							/* get initial phase fraction */
				
				for (int ii = 0; ii < SS_ref_db[ph_id].n_em; ii++){
					cp[id_cp].p_em[ii]    = SS_ref_db[ph_id].p_pc[pc_id][ii];
				}
				for (int ii = 0; ii < SS_ref_db[ph_id].n_xeos; ii++){
					cp[id_cp].dguess[ii]  = SS_ref_db[ph_id].xeos_pc[pc_id][ii];
					cp[id_cp].xeos[ii]    = SS_ref_db[ph_id].xeos_pc[pc_id][ii];
				}
				
				gv.n_solvi[ph_id] 	+= 1;
				gv.len_cp 			+= 1;
				id_cp 				+= 1;
				
				if (gv.len_cp == gv.max_n_cp){
					printf(" !! Maxmimum number of allowed phases under consideration reached !!\n    -> check your problem and potentially increase gv.max_n_cp\n");
					break;
				}
			}
		}
	}

	// // compute mass balance residual after levelling (check up)
	// for (int j = 0; j < gv.len_ox; j++){
	// 	gv.mass_residual[j] = -z_b.bulk_rock[j];
	// 	for (int i = 0; i < gv.len_pp; i++){
	// 		if (gv.pp_flags[i][1] == 1){
	// 			gv.mass_residual[j] += PP_ref_db[i].Comp[j]*PP_ref_db[i].factor*gv.pp_n[i];
	// 		}
	// 	}	

	// 	/** calculate residual as function of endmember fractions */
	// 	for (int i = 0; i < gv.len_cp; i++){
	// 		if (cp[i].ss_flags[1] == 1 ){
	// 			int ss = cp[i].id;
	// 			for (int k = 0; k < cp[i].n_em; k++){
	// 				gv.mass_residual[j] += SS_ref_db[ss].Comp[k][j]*cp[i].factor*cp[i].p_em[k]*SS_ref_db[ss].z_em[k]*cp[i].ss_n;
	// 			}
	// 		}
	// 	}
	// }	

	if (gv.verbose == 1){
		printf("\n Initial guesses for compositional variables:\n");
		printf("═════════════════════════════════════════════\n");
		
		for (int id_cp = 0; id_cp < gv.len_cp; id_cp++){
			if (cp[id_cp].ss_flags[0] == 1){
				printf(" %5s [%+10f]->  ",cp[id_cp].name,cp[id_cp].df*cp[id_cp].factor);
				for (int i = 0; i < cp[id_cp].n_xeos; i++){
					printf(" %+10f",cp[id_cp].dguess[i]);
				}
				for (int k = cp[id_cp].n_xeos; k < 11; k++){
					printf(" %10s","-");
				}
				printf("\n");
			}
		}
		printf("\n");	

		// printf("\n Levelling Mass Residual check:\n");
		// printf("═════════════════════════════════════════════\n");
		

		// for (int j = 0; j < gv.len_ox; j++){
		// 	printf(" %10s",gv.ox[j]);	
		// }
		// printf("\n");	
		// for (int j = 0; j < gv.len_ox; j++){
		// 	printf(" %.8f",gv.mass_residual[j]);	
		// }
		// printf("\n");	

	}

	return gv;
}



/**
  function to run simplex linear programming with pseudocompounds only
*/	

static void splx_purge_artificial(	bulk_info 	 		 z_b,
									simplex_data 		*d,
									global_variable 	 gv,
									PP_ref 				*PP_ref_db,
									SS_ref 				*SS_ref_db		){
	int    n = d->n_Ox;
	double ntot = 0.0;
	for (int i = 0; i < n; i++){ ntot += fabs(d->n_vec[i]); }
	for (int r = 0; r < n; r++){
		if (d->ph_id_A[r][0] != 0 || !(fabs(d->n_vec[r]) <= 1e-9*(1.0 + ntot))){ continue; }
		double best[2]  = {INFINITY, INFINITY};
		int    bt[2]    = {-1, -1}, bi[2] = {-1, -1}, bl[2] = {-1, -1};
		double B[n], B1[n];
		for (int pass = 0; pass < 2; pass++){
			int nmax = (pass == 0) ? gv.len_pp : gv.len_ss;
			for (int i = 0; i < nmax; i++){
				int lmax;
				if (pass == 0){ if (gv.pp_flags[i][0] != 1){ continue; } lmax = 1; }
				else          { if (SS_ref_db[i].ss_flags[0] != 1){ continue; } lmax = SS_ref_db[i].tot_pc[0]; }
				for (int l = 0; l < lmax; l++){
					double g0 = (pass == 0) ? PP_ref_db[i].gbase*PP_ref_db[i].factor : SS_ref_db[i].G_pc[l];
					for (int j = 0; j < n; j++){
						B[j] = (pass == 0) ? PP_ref_db[i].Comp[z_b.nzEl_array[j]]*PP_ref_db[i].factor : SS_ref_db[i].comp_pc[l][z_b.nzEl_array[j]];
					}
					VecMatMul(B1, d->A1, B, n);
					double w = B1[r];
					if (!(fabs(w) > 1e-8)){ continue; }
					double dG = g0;
					for (int j = 0; j < n; j++){ dG -= B1[j]*d->g0_A[j]; }
					int side = (w > 0.0) ? 0 : 1;
					double ratio = dG/fabs(w);
					if (ratio < best[side]){ best[side] = ratio; bt[side] = pass; bi[side] = i; bl[side] = l; }
				}
			}
		}
		int side = (bi[0] >= 0 && (bi[1] < 0 || fabs(best[0]) <= fabs(best[1]))) ? 0 : 1;
		if (bi[side] < 0){ continue; }
		int i = bi[side], l = bl[side], pass = bt[side];
		d->g0_B = (pass == 0) ? PP_ref_db[i].gbase*PP_ref_db[i].factor : SS_ref_db[i].G_pc[l];
		for (int j = 0; j < n; j++){
			d->B[j] = (pass == 0) ? PP_ref_db[i].Comp[z_b.nzEl_array[j]]*PP_ref_db[i].factor : SS_ref_db[i].comp_pc[l][z_b.nzEl_array[j]];
		}
		VecMatMul(d->B1, d->A1, d->B, n);
		d->ph2swp            = r;
		d->n_swp            += 1;
		d->ph_id_A[r][0]     = (pass == 0) ? 1 : 3;
		d->ph_id_A[r][1]     = i;
		d->ph_id_A[r][2]     = 0;
		d->ph_id_A[r][3]     = (pass == 0) ? 0 : l;
		d->g0_A[r]           = d->g0_B;
		for (int j = 0; j < n; j++){ d->A[r + j*n] = d->B[j]; }
		splx_update_inverse(d, &gv);
		MatVecMul(d->A1, z_b.bulk_rock_cat, d->n_vec, n);
		if (gv.verbose == 1){
			printf(" [LP purge] artificial row %d replaced by %s %s (dual ratio %+.6f, side %d)\n", r, (pass == 0) ? "pure phase" : "PC of", (pass == 0) ? gv.PP_list[i] : gv.SS_list[i], best[side], side);
		}
	}
}

void run_simplex_pseudocompounds(		bulk_info 	 		z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,

										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;

	int     k = 0;
	clock_t t = clock();

	d->swp = 1;
	while (d->swp == 1 && k < 32){					/** as long as a phase can be added to the guessed assemblage, go on */
		k 		   += 1;
		d->swp      = 0;
		t 			= clock();
		if (gv.EM_database != 6 && strcmp(gv.research_group, "sb") 	!= 0){ //TMP fix, at the moment I don't have the return mapping function from p to x for Mantle database (nor for "sb" yet); "gh" has its own p2x_gh_generic (GH_P2X_init), see gh_objective_functions.c
			swap_pure_endmembers(				z_b,
												splx_data,
												gv,
												PP_ref_db,
												SS_ref_db	);
		}

		swap_pure_phases(					z_b,
											splx_data,
											gv,
											PP_ref_db,
											SS_ref_db	);

		swap_pseudocompounds(				z_b,
											splx_data,
											gv,
											PP_ref_db,
											SS_ref_db	);		
		t 			= clock() - t; 
		if (gv.verbose == 1){
			double time_taken 	= ((double)t)/CLOCKS_PER_SEC;
			printf("    iteration %4d: %+10f [ms]\n",k, time_taken*1000.0);	
		}		
	}
	if (gv.verbose == 1){
		printf("    (# iterations %d)",k);	
	}

}


/**
  function to run simplex linear programming with pseudocompounds only
*/	
void run_simplex_pseudocompounds_IG(	bulk_info 	 		z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;

	int     k = 0;
	clock_t t = clock();

	d->swp = 1;
	while (d->swp == 1 && k < 32){					/** as long as a phase can be added to the guessed assemblage, go on */
		k 		   += 1;
		d->swp      = 0;
		t 			= clock();
		if (gv.EM_database != 6 && strcmp(gv.research_group, "sb") 	!= 0){ //TMP fix, at the moment I don't have the return mapping function from p to x for Mantle database (nor for "sb" yet); "gh" has its own p2x_gh_generic (GH_P2X_init), see gh_objective_functions.c
			swap_pure_endmembers(				z_b,
												splx_data,
												gv,
												PP_ref_db,
												SS_ref_db	);	
		}
		
		swap_pure_phases(					z_b,
											splx_data,
											gv,
											PP_ref_db,
											SS_ref_db	);	
							
		swap_pseudocompounds(				z_b,
											splx_data,
											gv,
											PP_ref_db,
											SS_ref_db	);		
		t 			= clock() - t; 
		if (gv.verbose == 1){
			double time_taken 	= ((double)t)/CLOCKS_PER_SEC;
			printf("    iteration %4d: %+10f [ms]\n",k, time_taken*1000.0);	
		}		
	}
	if (gv.verbose == 1){
		printf("    (# iterations %d)",k);	
	}

}

/**
  function to run simplex linear programming with pseudocompounds
*/	
void run_initial_guess_levelling(		bulk_info 	 		 z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;

	int i, k, iss;

	if (gv.fixed_bulk == 0){
		fill_simplex_arrays_A(					z_b,
												splx_data,
												gv,
												PP_ref_db,
												SS_ref_db		);
	}
	else{
		initialize_initial_guess(			z_b,
											splx_data,
											gv,
											PP_ref_db,
											SS_ref_db				);		
	}
								
	update_local_gamma(					d->A1,
										d->g0_A,
										d->gamma_ps,
										d->n_Ox					);


	/** update gam_tot using pure species levelling gamma */
	for (i = 0; i < d->n_Ox; i++){
		d->gamma_tot[z_b.nzEl_array[i]] = d->gamma_ps[i];
	}

	/** 
		Pseudocompound levelling with refinement 
	*/
	clock_t t; 
	double time_taken;
	t = clock();
	
	/** run linear programming with simplex approach */
	run_simplex_pseudocompounds_IG(		z_b,
										splx_data,
										gv,
										PP_ref_db,
										SS_ref_db				);
	splx_purge_artificial(z_b, d, gv, PP_ref_db, SS_ref_db);
				
	/* update gamma of SS */
	update_local_gamma(					d->A1,
										d->g0_A,
										d->gamma_ss,
										d->n_Ox			);
										
	t = clock() - t; 
	time_taken  = ((double)t)/CLOCKS_PER_SEC;
	if (gv.verbose == 1){ printf("\n [time to swap SS time (ms) %.8f]\n",time_taken*1000);	}
	
};


/**
  function to run simplex linear programming with pseudocompounds
*/	
void run_metastable_levelling(			bulk_info 	 		 z_b,
										simplex_data 		*splx_data,
										global_variable 	 gv,
										
										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db
){
	simplex_data *d  = (simplex_data *) splx_data;

	int i, k, iss;

	initialize_initial_guess(			z_b,
										splx_data,
										gv,
										PP_ref_db,
										SS_ref_db				);	
									
	update_local_gamma(					d->A1,
										d->g0_A,
										d->gamma_ps,
										d->n_Ox					);


	/** update gam_tot using pure species levelling gamma */
	for (i = 0; i < d->n_Ox; i++){
		d->gamma_tot[z_b.nzEl_array[i]] = d->gamma_ps[i];
	}
	
};


/**
  "all" database (EM_database==8) pseudocompound-seed dispatch: delegates to each
  source database's OWN SS_<db>_pc_init_function, called with that source db's native
  (bare) phase name, so the exact same seed array ends up wired into SS_pc_xeos[iss] as
  it would in the source database itself. See notes/all_database_dispatch_source_map.md
  for the per-phase source-db table this mirrors.
*/
void SS_all_pc_init_function(	PC_ref 	*SS_pc_xeos,
							    int 	 iss,
							    char 	*name,
							    global_variable gv			){

	/* liq (4 citation variants) */
	if      (strcmp( name, "liq_S26") == 0 ){
		SS_igd_pc_init_function(		SS_pc_xeos, iss, "liq"			);	}
	else if (strcmp( name, "liq_G16")  == 0 ){
		SS_mb_pc_init_function(		SS_pc_xeos, iss, "liq", gv		);	}
	else if (strcmp( name, "liq_W14")  == 0 ){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "liq", gv		);	}
	else if (strcmp( name, "liq_G25w") == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "liq", gv		);	}
	else if (strcmp( name, "liqmn_R27") == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "liqmn", gv		);	}

	/* fsp (2 citation variants) */
	else if (strcmp( name, "fsp_H22")   == 0 ){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "fsp", gv		);	}
	else if (strcmp( name, "fsp_H22op") == 0 ){
		SS_igd_pc_init_function(		SS_pc_xeos, iss, "fsp"			);	}

	/* g (4 citation variants) */
	else if (strcmp( name, "g_W24") == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "g", gv		);	}
	else if (strcmp( name, "g_W14") == 0 ){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "g", gv		);	}
	else if (strcmp( name, "g_H18") == 0 ){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "g", gv		);	}
	else if (strcmp( name, "g_T21") == 0 ){
		SS_igd_pc_init_function(		SS_pc_xeos, iss, "g"			);	}

	/* opx (3 citation variants) */
	else if (strcmp( name, "opx_W24") == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "opx", gv		);	}
	else if (strcmp( name, "opx_W14") == 0 ){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "opx", gv		);	}
	else if (strcmp( name, "opx_T21") == 0 ){
		SS_igd_pc_init_function(		SS_pc_xeos, iss, "opx"			);	}

	/* ol (2 citation variants) */
	else if (strcmp( name, "ol_H18") == 0 ){
		SS_igad_pc_init_function(		SS_pc_xeos, iss, "ol"			);	}
	else if (strcmp( name, "ol_H11") == 0 ){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "ol", gv		);	}

	/* ilm (3 citation variants) */
	else if (strcmp( name, "ilm_W24") == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "ilm", gv		);	}
	else if (strcmp( name, "ilm_W00") == 0 ){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "ilm", gv		);	}
	else if (strcmp( name, "ilm_T21") == 0 ){
		SS_igd_pc_init_function(		SS_pc_xeos, iss, "ilm"			);	}

	/* spl (2 citation variants) */
	else if (strcmp( name, "spl_T21") == 0 ){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "spl", gv		);	}
	else if (strcmp( name, "spl_W02") == 0 ){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "spl", gv		);	}

	/* bi (2 citation variants) */
	else if (strcmp( name, "bi_G25") == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "bi", gv		);	}
	else if (strcmp( name, "bi_W14") == 0 ){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "bi", gv		);	}

	/* cd (2 citation variants) */
	else if (strcmp( name, "cd_G25") == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "cd", gv		);	}
	else if (strcmp( name, "cd_W14") == 0 ){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "cd", gv		);	}

	/* fl (3 citation variants) */
	else if (strcmp( name, "fl_G25")  == 0 ){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "fl", gv		);	}
	else if (strcmp( name, "fl_EF21") == 0 ){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "fl", gv		);	}
	else if (strcmp( name, "fl_H03")  == 0 ){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "fl", gv		);	}

	/* non-collision tokens */
	else if (strcmp( name, "ep_H11")    == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "ep", gv		);	}
	else if (strcmp( name, "ma_W14")    == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "ma", gv		);	}
	else if (strcmp( name, "mu_W14")    == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "mu", gv		);	}
	else if (strcmp( name, "sa_W14")    == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "sa", gv		);	}
	else if (strcmp( name, "st_W14")    == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "st", gv		);	}
	else if (strcmp( name, "chl_W14")   == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "chl", gv		);	}
	else if (strcmp( name, "ctd_W14")   == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "ctd", gv		);	}
	else if (strcmp( name, "sp_W02")    == 0){
		SS_mb_pc_init_function(		SS_pc_xeos, iss, "sp", gv		);	}
	else if (strcmp( name, "mt_W00")    == 0){
		SS_mp_pc_init_function(		SS_pc_xeos, iss, "mt", gv		);	}
	else if (strcmp( name, "ilmm_W14")  == 0){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "ilmm", gv		);	}
	else if (strcmp( name, "ilmmn_W14") == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "ilmm", gv		);	}
	else if (strcmp( name, "amp_G16")   == 0){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "amp", gv		);	}
	else if (strcmp( name, "dio_G16")   == 0){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "dio", gv		);	}
	else if (strcmp( name, "aug_G16")   == 0){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "aug", gv		);	}
	else if (strcmp( name, "abc_H11")   == 0){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "abc", gv		);	}
	else if (strcmp( name, "ta_EF21")    == 0){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "ta", gv		);	}
	else if (strcmp( name, "oamp_D12")  == 0){
		SS_mb_pc_init_function(			SS_pc_xeos, iss, "oamp", gv		);	}
	else if (strcmp( name, "DEW_S24") == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "DEW", gv	);	}
	else if (strcmp( name, "cpx_W24")   == 0){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "cpx", gv		);	}
	else if (strcmp( name, "cpx_T21")   == 0){
		SS_igd_pc_init_function(		SS_pc_xeos, iss, "cpx"			);	}
	else if (strcmp( name, "fper")  == 0){
		SS_ig_pc_init_function(		SS_pc_xeos, iss, "fper", gv		);	}
	else if (strcmp( name, "lct_W24")   == 0){
		SS_igad_pc_init_function(		SS_pc_xeos, iss, "lct"			);	}
	else if (strcmp( name, "mel_W24")   == 0){
		SS_igad_pc_init_function(		SS_pc_xeos, iss, "mel"			);	}
	else if (strcmp( name, "nph_W24")   == 0){
		SS_igad_pc_init_function(		SS_pc_xeos, iss, "nph"			);	}
	else if (strcmp( name, "kals_W24")  == 0){
		SS_igad_pc_init_function(		SS_pc_xeos, iss, "kals"			);	}
	else if (strcmp( name, "br_E13")    == 0){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "br", gv		);	}
	else if (strcmp( name, "ch_EF21")    == 0){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "ch", gv		);	}
	else if (strcmp( name, "atg_EF21")   == 0){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "atg", gv		);	}
	else if (strcmp( name, "spi_W02")   == 0){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "spi", gv		);	}
	else if (strcmp( name, "po_E10")    == 0){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "po", gv		);	}
	else if (strcmp( name, "anth_D07")  == 0){
		SS_um_pc_init_function(		SS_pc_xeos, iss, "anth", gv		);	}
	else if (strcmp( name, "occm_F11")  == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "occm", gv		);	}
	else if (strcmp( name, "carp_W14")  == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "carp", gv		);	}
	else if (strcmp( name, "plc_B05")   == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "plc", gv		);	}
	else if (strcmp( name, "scp_K04")   == 0){
		SS_mpe_pc_init_function(		SS_pc_xeos, iss, "scp", gv		);	}
		else if (strcmp( name, "liq_H26") == 0){
		SS_igaw_pc_init_function(		SS_pc_xeos, iss, "liq", gv		);	}
	else if (strcmp( name, "liq_W24d") == 0){
		SS_igad_pc_init_function(		SS_pc_xeos, iss, "liq"			);	}
		else if (strcmp( name, "bi_H26") == 0){
		SS_igaw_pc_init_function(		SS_pc_xeos, iss, "bi", gv		);	}
		else if (strcmp( name, "amp_H26") == 0){
		SS_igaw_pc_init_function(		SS_pc_xeos, iss, "amp", gv		);	}
		else if (strcmp( name, "fl_H26") == 0){
		SS_igaw_pc_init_function(		SS_pc_xeos, iss, "fl", gv		);	}
	else{
		printf("\nsolid solution '%s' is not in the database, cannot be initiated [all]\n", name);
	}
}


/**
  function to run simplex linear programming with pseudocompounds
*/
void run_simplex_levelling(				bulk_info 	 		 z_b,
										simplex_data 		*splx_data,

										global_variable 	 gv,

										PP_ref 				*PP_ref_db,
										SS_ref 				*SS_ref_db,
										obj_type			*SS_objective,
										P2X_type			*P2X_read
){
	simplex_data *d  = (simplex_data *) splx_data;

	int i, k, iss;

	swap_pure_phases(					z_b,
										splx_data,
										gv,
										PP_ref_db,
										SS_ref_db				);

	if (gv.EM_database != 6 && strcmp(gv.research_group, "sb") 	!= 0){ //TMP fix, at the moment I don't have the return mapping function from p to x for Mantle database (nor for "sb" yet); "gh" has its own p2x_gh_generic (GH_P2X_init), see gh_objective_functions.c
		swap_pure_endmembers(				z_b,
											splx_data,
											gv,
											PP_ref_db,
											SS_ref_db	);
	}

	update_local_gamma(					d->A1,
										d->g0_A,
										d->gamma_ps,
										d->n_Ox					);


	/** update gam_tot using pure species levelling gamma */
	for (i = 0; i < d->n_Ox; i++){
		d->gamma_tot[z_b.nzEl_array[i]] = d->gamma_ps[i];
	}

	/** 
		Pseudocompound levelling with refinement 
	*/
	clock_t t; 
	double time_taken;
	t = clock();

	/** generate the pseudocompounds -> stored in the SS_ref_db structure */
	if (gv.verbose == 1){ printf(" Generate pseudocompounds:\n"); }
	
	PC_ref 			SS_pc_xeos[gv.len_ss];
	for (iss = 0; iss < gv.len_ss; iss++){
		SS_pc_xeos[iss].pc_own = NULL;
	}

	if (strcmp(gv.research_group, "tc") 	== 0 ){
		if (gv.EM_database == 0){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_mp_pc_init_function(			SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
		if (gv.EM_database == 1){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_mb_pc_init_function(			SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
		if (gv.EM_database == 11){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_mb_pc_init_function(			SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
		else if (gv.EM_database == 2){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_ig_pc_init_function(			SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
	else if (gv.EM_database == 10){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_igaw_pc_init_function(		SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
		else if (gv.EM_database == 22){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_igd_pc_init_function(		SS_pc_xeos, 
												iss,
												gv.SS_list[iss]				);
			}
		}
		else if (gv.EM_database == 3){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_igad_pc_init_function(		SS_pc_xeos, 
												iss,
												gv.SS_list[iss]				);
			}
		}
		else if (gv.EM_database == 4){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_um_pc_init_function(			SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
		else if (gv.EM_database == 5){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_um_pc_init_function(			SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
		else if (gv.EM_database == 6){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_mtl_pc_init_function(		SS_pc_xeos,
												iss,
												gv.SS_list[iss]				);
			}
		}
		else if (gv.EM_database == 7){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_mpe_pc_init_function(		SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
		else if (gv.EM_database == 8){
			for (iss = 0; iss < gv.len_ss; iss++){
				SS_all_pc_init_function(		SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv								);
			}
		}
	}
	else if (strcmp(gv.research_group, "sb") 	== 0 ){
		if (gv.EM_database == 0){
			for (iss = 0; iss < gv.len_ss; iss++){
				SB_sb11_pc_init_function(			SS_pc_xeos, 
													iss,
													gv.SS_list[iss]				);
			}
		}
		else if (gv.EM_database == 1){
			for (iss = 0; iss < gv.len_ss; iss++){
				SB_sb21_pc_init_function(			SS_pc_xeos, 
													iss,
													gv.SS_list[iss]				);
			}
		}
		else if (gv.EM_database == 2){
			for (iss = 0; iss < gv.len_ss; iss++){
				SB_sb24_pc_init_function(			SS_pc_xeos,
													iss,
													gv.SS_list[iss]				);
			}

		}
	}
	else if (strcmp(gv.research_group, "gh") 	== 0 ){
		for (iss = 0; iss < gv.len_ss; iss++){
			GH_pc_init_function(				SS_pc_xeos,
												iss,
												gv.SS_list[iss],
												gv.EM_database				);
		}
	}
	else if (strcmp(gv.research_group, "br") 	== 0 ){
		for (iss = 0; iss < gv.len_ss; iss++){
			BR_pc_init_function(				SS_pc_xeos,
												iss,
												gv.SS_list[iss]				);
		}
	}


	for (iss = 0; iss < gv.len_ss; iss++){
		if (SS_ref_db[iss].ss_flags[0] == 1){

			generate_pseudocompounds(	iss,
										z_b,
										gv,
										splx_data,
										SS_ref_db,
										SS_pc_xeos,
										SS_objective,
										P2X_read					);

			if (gv.verbose == 1){
				printf(" %4s -> %05d active PCs\n",gv.SS_list[iss],SS_ref_db[iss].tot_pc[0] );
			}
		}

	}

	for (iss = 0; iss < gv.len_ss; iss++){
		free(SS_pc_xeos[iss].pc_own);
	}

	t = clock() - t;
	time_taken  = ((double)t)/CLOCKS_PER_SEC; 
	if (gv.verbose == 1){ printf("\n [time to generate PC time (ms) %.8f]\n",time_taken*1000);	}
	t = clock();
	
	/** run linear programming with simplex approach */
	run_simplex_pseudocompounds(		z_b,
										splx_data,
										gv,
										PP_ref_db,
										SS_ref_db				);
	splx_purge_artificial(z_b, (simplex_data *) splx_data, gv, PP_ref_db, SS_ref_db);
				
	/* update gamma of SS */
	update_local_gamma(					d->A1,
										d->g0_A,
										d->gamma_ss,
										d->n_Ox			);
										
	t = clock() - t; 
	time_taken  = ((double)t)/CLOCKS_PER_SEC;
	if (gv.verbose == 1){ printf("\n [time to swap SS time (ms) %.8f]\n",time_taken*1000);	}
	
};

/**
  function to deallocte memory of simplex linear programming (A)
*/	
void destroy_simplex_A(		simplex_data *splx_data
){

	simplex_data *d  = (simplex_data *) splx_data;

    for (int i = 0; i < d->n_Ox; i++){
		free(d->ph_id_A[i]);
	}
	free(d->ph_id_A);

	free(d->A);
	free(d->A1);
	free(d->Alu);

	free(d->pivot);

	free(d->g0_A);
	free(d->dG_A);
	
	free(d->n_vec);

	free(d->gamma_ps);
	free(d->gamma_ss);
	free(d->gamma_tot);
	free(d->gamma_delta);

	free(d->stage);
};



/**
  function to deallocte memory of simplex linear programming (B)
*/	
void destroy_simplex_B(
	simplex_data *splx_data
){
	simplex_data *d  = (simplex_data *) splx_data;

	free(d->ph_id_B);
	free(d->B);
	free(d->B1);
};



/**
  Levelling function when using initial guess
*/	
global_variable run_initial_guess_function(	bulk_info 	 		 z_b,
											global_variable 	 gv,

											PC_type             *PC_read,
											P2X_type			*P2X_read,
											simplex_data		*splx_data,
											PP_ref 				*PP_ref_db,
											SS_ref 				*SS_ref_db,
											csd_phase_set  		*cp
){
	simplex_data *d  = (simplex_data *) splx_data;

	clock_t t; 
	double time_taken;
	t = clock();


	/** run linear programming with simplex approach */
	run_initial_guess_levelling(			z_b,
										    splx_data,
											gv,
											PP_ref_db,
											SS_ref_db		);	

	/* update global variable gamma */
	update_global_gamma_LU(					z_b,
											splx_data		);	
	
						
	/* remove solution from consideration when min driving force is > gv.bnd_filter_pc */
	reduce_ss_list( 						SS_ref_db, 
											gv 				);
	
	/* function to send back the updated initial guess, and phases flags */
	gv = update_global_info(				z_b,
											splx_data,
											gv,

											PC_read,
											P2X_read,
											PP_ref_db,
											SS_ref_db,
											cp				);

	if (gv.verbose == 1){
		printf("\nGet initial guess (Gamma and phase fractions) \n");
		printf("══════════════════════════════════════════════\n\n");
		printf("    P: %+10f T: %+10f\n",z_b.P,z_b.T);
		printf(" [----------------------------------------]\n");
		printf(" [  Ph  |   Ph PROP  |   g0_Ph    |  ix   ]\n");
		printf(" [----------------------------------------]\n");

		for (int i = 0; i < d->n_Ox; i++){
			if (d->ph_id_A[i][0] == 0){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", "F.OX", d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				printf("\n");
			}
			if (d->ph_id_A[i][0] == 1){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", gv.PP_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				printf("\n");
			}
			if (d->ph_id_A[i][0] == 2){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]\n", gv.SS_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
			}
			if (d->ph_id_A[i][0] == 3){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", gv.SS_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				for (int ii = 0; ii < SS_ref_db[d->ph_id_A[i][1]].n_xeos; ii++){
					printf(" %+10f", SS_ref_db[d->ph_id_A[i][1]].xeos_pc[d->ph_id_A[i][3]][ii] );
				}
				printf("\n");
			}
		}
		printf("\n");
		for (int i = 0; i < d->n_Ox; i++){
			printf(" %g", d->gamma_tot[z_b.nzEl_array[i]]);
		}
		printf("\n");
		printf(" [----------------------------------------]\n");
		printf(" [  OXIDE      GAMMA_EM        GAMMA_PC   ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < d->n_Ox; i++){
			printf(" [ %5s %+15f %+15f  ]\n", gv.ox[z_b.nzEl_array[i]], d->gamma_ps[i], d->gamma_tot[z_b.nzEl_array[i]]);
		}
		printf(" [----------------------------------------]\n");
		printf(" [            %4d swaps                  ]\n", d->n_swp);
		printf(" [----------------------------------------]\n");
		
		printf("\n [----------------------------------------]\n");
		printf(" [           ACTIVE PHASES                ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < gv.len_ss; i++){
			if (SS_ref_db[i].ss_flags[0] == 1){
				printf(" [                 %5s                  ]\n",gv.SS_list[i]);
			}
		}
		printf(" [----------------------------------------]\n");
		printf(" [           UNACTIVE PHASES              ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < gv.len_ss; i++){
			if (SS_ref_db[i].ss_flags[0] == 0){
				printf(" [                 %5s                  ]\n",gv.SS_list[i]);
			}
		}
	}

	t 			= clock() - t; 
	time_taken  = ((double)t)/CLOCKS_PER_SEC; // in seconds 
	gv.LVL_time = time_taken*1000;	
	
	return gv;
};		



/**
  Levelling function when using initial guess
*/	
global_variable run_metastable_function(	bulk_info 	 		 z_b,
											global_variable 	 gv,

											PC_type             *PC_read,
											P2X_type			*P2X_read,
											simplex_data		*splx_data,
											PP_ref 				*PP_ref_db,
											SS_ref 				*SS_ref_db,
											csd_phase_set  		*cp
){
	simplex_data *d  = (simplex_data *) splx_data;

	clock_t t; 
	double time_taken;
	t = clock();


	/** run linear programming with simplex approach */
	run_metastable_levelling(				z_b,
										    splx_data,
											gv,
											PP_ref_db,
											SS_ref_db		);	

	/* update global variable gamma */
	update_global_gamma_LU(					z_b,
											splx_data		);	
	
						
	// /* remove solution from consideration when min driving force is > gv.bnd_filter_pc */
	// reduce_ss_list( 						SS_ref_db, 
	// 										gv 				);
	
	/* function to send back the updated initial guess, and phases flags */
	gv = update_global_info(				z_b,
											splx_data,
											gv,

											PC_read,
											P2X_read,
											PP_ref_db,
											SS_ref_db,
											cp				);

	if (gv.verbose == 1){
		printf("\nGet initial guess (Gamma and phase fractions) \n");
		printf("══════════════════════════════════════════════\n\n");
		printf("    P: %+10f T: %+10f\n",z_b.P,z_b.T);
		printf(" [----------------------------------------]\n");
		printf(" [  Ph  |   Ph PROP  |   g0_Ph    |  ix   ]\n");
		printf(" [----------------------------------------]\n");

		for (int i = 0; i < d->n_Ox; i++){
			if (d->ph_id_A[i][0] == 0){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", "F.OX", d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				printf("\n");
			}
			if (d->ph_id_A[i][0] == 1){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", gv.PP_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				printf("\n");
			}
			if (d->ph_id_A[i][0] == 2){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]\n", gv.SS_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
			}
			if (d->ph_id_A[i][0] == 3){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", gv.SS_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				for (int ii = 0; ii < SS_ref_db[d->ph_id_A[i][1]].n_xeos; ii++){
					printf(" %+10f", SS_ref_db[d->ph_id_A[i][1]].xeos_pc[d->ph_id_A[i][3]][ii] );
				}
				printf("\n");
			}
		}
		printf("\n");
		for (int i = 0; i < d->n_Ox; i++){
			printf(" %g", d->gamma_tot[z_b.nzEl_array[i]]);
		}
		printf("\n");
		printf(" [----------------------------------------]\n");
		printf(" [  OXIDE      GAMMA_EM        GAMMA_PC   ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < d->n_Ox; i++){
			printf(" [ %5s %+15f %+15f  ]\n", gv.ox[z_b.nzEl_array[i]], d->gamma_ps[i], d->gamma_tot[z_b.nzEl_array[i]]);
		}
		printf(" [----------------------------------------]\n");
		printf(" [            %4d swaps                  ]\n", d->n_swp);
		printf(" [----------------------------------------]\n");
		
		printf("\n [----------------------------------------]\n");
		printf(" [           ACTIVE PHASES                ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < gv.len_ss; i++){
			if (SS_ref_db[i].ss_flags[0] == 1){
				printf(" [                 %5s                  ]\n",gv.SS_list[i]);
			}
		}
		printf(" [----------------------------------------]\n");
		printf(" [           UNACTIVE PHASES              ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < gv.len_ss; i++){
			if (SS_ref_db[i].ss_flags[0] == 0){
				printf(" [                 %5s                  ]\n",gv.SS_list[i]);
			}
		}
	}

	t 			= clock() - t; 
	time_taken  = ((double)t)/CLOCKS_PER_SEC; // in seconds 
	gv.LVL_time = time_taken*1000;	
	
	return gv;
};		


/**
  Levelling function.
  Memory allocation and initialization is divided in part A and B.
  Part A: Reference assemblage against which candidates are tested
  Part B: Candidate phases
*/	
global_variable run_levelling_function(		bulk_info 	 z_b,
											global_variable 	 gv,

											PC_type             *PC_read,
											P2X_type			*P2X_read,
											obj_type			*SS_objective,	
											simplex_data		*splx_data,
											PP_ref 				*PP_ref_db,
											SS_ref 				*SS_ref_db,
											csd_phase_set  		*cp
){
	simplex_data *d  = (simplex_data *) splx_data;

	clock_t t; 
	double time_taken;
	t = clock();

	/** fill matrices */
	fill_simplex_arrays_A(					z_b,
										    splx_data,
											gv,
											PP_ref_db,
											SS_ref_db		);

	/** run linear programming with simplex approach */
	run_simplex_levelling(					z_b,
										    splx_data,
											gv,
											PP_ref_db,
											SS_ref_db,
											SS_objective,
											P2X_read		);
	
	/* update global variable gamma */
	update_global_gamma_LU(					z_b,
											splx_data		);	
	
										
	/* remove solution from consideration when min driving force is > gv.bnd_filter_pc */
	reduce_ss_list( 						SS_ref_db, 
											gv 				);
	
	
	/* function to send back the updated initial guess, and phases flags */
	gv = update_global_info(				z_b,
											splx_data,
											gv,

											PC_read,
											P2X_read,
											PP_ref_db,
											SS_ref_db,
											cp				);

	if (gv.verbose == 1){
		printf("\nGet initial guess (Gamma and phase fractions) \n");
		printf("══════════════════════════════════════════════\n\n");
		printf("    P: %+10f T: %+10f\n",z_b.P,z_b.T);
		printf(" [----------------------------------------]\n");
		printf(" [  Ph  |   Ph PROP  |   g0_Ph    |  ix   ]\n");
		printf(" [----------------------------------------]\n");

		for (int i = 0; i < d->n_Ox; i++){
			if (d->ph_id_A[i][0] == 0){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", "F.OX", d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				printf("\n");
			}
			if (d->ph_id_A[i][0] == 1){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", gv.PP_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				printf("\n");
			}
			if (d->ph_id_A[i][0] == 2){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]\n", gv.SS_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
			}
			if (d->ph_id_A[i][0] == 3){
				printf(" ['%5s' %+10f  %+12.4f  %5d ]", gv.SS_list[d->ph_id_A[i][1]], d->n_vec[i], d->g0_A[i], d->ph_id_A[i][0]);
				for (int ii = 0; ii < SS_ref_db[d->ph_id_A[i][1]].n_xeos; ii++){
					printf(" %+10f", SS_ref_db[d->ph_id_A[i][1]].xeos_pc[d->ph_id_A[i][3]][ii] );
				}
				printf("\n");
			}
		}
		printf("\n");
		for (int i = 0; i < d->n_Ox; i++){
			printf(" %g", d->gamma_tot[z_b.nzEl_array[i]]);
		}
		printf("\n");
		printf(" [----------------------------------------]\n");
		printf(" [  OXIDE      GAMMA_EM        GAMMA_PC   ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < d->n_Ox; i++){
			printf(" [ %5s %+15f %+15f  ]\n", gv.ox[z_b.nzEl_array[i]], d->gamma_ps[i], d->gamma_tot[z_b.nzEl_array[i]]);
		}
		printf(" [----------------------------------------]\n");
		printf(" [            %4d swaps                  ]\n", d->n_swp);
		printf(" [----------------------------------------]\n");
		
		printf("\n [----------------------------------------]\n");
		printf(" [           ACTIVE PHASES                ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < gv.len_ss; i++){
			if (SS_ref_db[i].ss_flags[0] == 1){
				printf(" [                 %5s                  ]\n",gv.SS_list[i]);
			}
		}
		printf(" [----------------------------------------]\n");
		printf(" [           UNACTIVE PHASES              ]\n");
		printf(" [----------------------------------------]\n");
		for (int i = 0; i < gv.len_ss; i++){
			if (SS_ref_db[i].ss_flags[0] == 0){
				printf(" [                 %5s                  ]\n",gv.SS_list[i]);
			}
		}
	}

	t 			= clock() - t; 
	time_taken  = ((double)t)/CLOCKS_PER_SEC; // in seconds 
	gv.LVL_time = time_taken*1000;	
	
	return gv;
};		



/**
  main levelling routine
*/ 
global_variable Initial_guess(	bulk_info 			z_b,
								global_variable 	gv,

								PC_type            *PC_read,
								P2X_type 		   *P2X_read,
								simplex_data	   *splx_data,
								PP_ref 			   *PP_ref_db,
								SS_ref 			   *SS_ref_db,
								csd_phase_set  	   *cp
){

	if (gv.verbose == 1){
		printf("\nIG: compute Gamma and phase fractions\n");
		printf("════════════════════════════════════════\n");
	}

	/* pseudosection function to get starting guess */
	gv = run_initial_guess_function(	z_b,												/** bulk rock informations    */
										gv,													/** global variables (e.g. Gamma) */

										PC_read,
										P2X_read,
										splx_data,
										PP_ref_db,											/** pure phase database */
										SS_ref_db,											/** solution phase database */
										cp				);
	if (gv.verbose == 1){
		printf(" [   Initial guess time %+12f ms   ]\n",gv.LVL_time);
		printf(" [----------------------------------------]\n\n\n");
	}

	return gv;
};


/**
  main levelling routine
*/ 
global_variable Metastable_calc(	bulk_info 			z_b,
									global_variable 	gv,

									PC_type            *PC_read,
									P2X_type 		   *P2X_read,
									simplex_data	   *splx_data,
									PP_ref 			   *PP_ref_db,
									SS_ref 			   *SS_ref_db,
									csd_phase_set  	   *cp
){

	if (gv.verbose == 1){
		printf("\nMetastability: update Gamma\n");
		printf("════════════════════════════════════════\n");
	}

	/* pseudosection function to get starting guess */
	gv = run_metastable_function(		z_b,												/** bulk rock informations    */
										gv,													/** global variables (e.g. Gamma) */

										PC_read,
										P2X_read,
										splx_data,
										PP_ref_db,											/** pure phase database */
										SS_ref_db,											/** solution phase database */
										cp				);
	if (gv.verbose == 1){
		printf(" [   Initial guess time %+12f ms   ]\n",gv.LVL_time);
		printf(" [----------------------------------------]\n\n\n");
	}

	return gv;
};

/**
  main levelling routine
*/ 
global_variable Levelling(	bulk_info 	z_b,
							global_variable 	gv,

							PC_type            *PC_read,
							P2X_type		   *P2X_read,
							obj_type 		   *SS_objective,
							simplex_data	   *splx_data,
							PP_ref 			   *PP_ref_db,
							SS_ref 			   *SS_ref_db,
							csd_phase_set  	   *cp
){

	if (gv.verbose == 1){
		printf("\nLevelling (endmembers & solution phase)\n");
		printf("════════════════════════════════════════\n");
	}

	/* pseudosection function to get starting guess */
	gv = run_levelling_function(	z_b,												/** bulk rock informations    */
									gv,													/** global variables (e.g. Gamma) */

									PC_read,
									P2X_read,
									SS_objective,
								    splx_data,
									PP_ref_db,											/** pure phase database */
									SS_ref_db,											/** solution phase database */
									cp				);
	if (gv.verbose == 1){
		printf(" [    Levelling time  %+12f ms     ]\n",gv.LVL_time);
		printf(" [----------------------------------------]\n\n\n");
	}

	return gv;
};