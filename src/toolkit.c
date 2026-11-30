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
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <complex.h> 
#if __APPLE__
	/* dgetrf & dgetri routines */
	extern void dgetrf( int* M, int* N, double* A, int* lda, int* ipiv, int* info);
	extern void dgetri( int* N, double* A, int* lda, int* ipiv, double* work, int* lwork, int* info);
#else
	#include <lapacke.h> 
#endif 

#include "MAGEMin.h"

#include "gem_function.h"
#include "simplex_levelling.h"
#include "all_solution_phases.h"
#include "ss_min_function.h"
#include "nlopt.h"

#define FALSE  0
#define TRUE   1

/**
  function to print help and give command line parameters
*/
void print_help(	global_variable gv	){
	
	printf("\n");
	printf(" +---------------+-----------------------+\n");
	printf(" |    MAGEMin    |   %15s  |\n",gv.version);
	printf(" +---------------+-----------------------+\n");
	printf("\n");
	printf(" List of valid arguments:\n");
	printf(" ------------------------\n");	
	printf("\n");
	printf("  --version             : Sends back the called version of MAGEMin\n");	
	printf("  --Verb=       [int]   : Verbose option, 0. inactive, 1. active\n");	
	printf("  --File=       [str]   : File name containing multiple point calculation\n");
	printf("  --n_points=   [int]   : Number of points when using 'File' argument\n");
	printf("  --rg=         [str]   : ResearchGroup, can be 'tc', 'sb', 'gh' or 'br' (THERMOCALC, Stixrude-Lithgow-Bertelloni, Ghiorso/MELTS, Berman/Pourteau)\n");
	printf("  --db=         [str]   : Database, can be 'mp', 'ig', 'igaw', 'igad', 'um'or 'ume'* for TC, 2011/2024 for SB, 'xMELTS'/'rMELTS'/'pMELTS' for GH, or 'po' for BR\n");
	printf("  --ds=         [int]   : TC End-member dataset, 62, 633 or 634 (stands for ds6xx)\n");
	printf("  --test=       [int]   : Number of points when using 'File' argument\n");
	printf("  --Pres=       [float] : Pressure in kilobar\n");
	printf("  --Temp=       [float] : Temperature in Celsius\n");
	printf("  --Bulk=       [float] : Bulk rock composition in [mol] or [wt] fraction**\n");
	printf("  --Gam=        [float] : Chemical potential of oxides (pure components)**\n");
	printf("  --sys_in=     [str]   : inputed system composition, [mol](default) or [wt]\n");
	printf("  --solver=     [int]   : solver: 0 for legacy and 1 for PGE (default)\n");
	printf("  --ss_solver=  [int]   : solution phase local minimizer (legacy solver only): 0 NLopt (default), 1 nullspace with NLopt fallback, 2 both, keep lower df\n");
	printf("  --final_Newton_step= [int] : Newton polish of the converged assemblage (TC/SB/BR/GH): 1 active (default), 0 inactive\n");
	printf("  --out_matlab= [int]   : Matlab text file output, 0. inactive, 1. active\n");
	printf("  --buffer= 	[str]   : choose among O2, qfm, mw, qif, nno, hm, cco, aH2O, aO2, aMgO, aFeO, aAl2O3, aTiO2\n");
	printf("  --buffer_n= 	[float] : multiplier with respect to qfm buffer\n");
	printf("  --mbCpx= 		[int]   : 0. omphacite, 1. augite (applies to metabasite database, see Green et al., 2016)\n");
	printf("  --mbIlm=      [int]   : 0. Ilm, 1. Ilmm see (Green et al., 2016)\n");
	printf("  --mpSp=       [int]   : 0. Sp, 1. Mt1 see (White et al., 2014)\n");
	printf("  --mpIlm=      [int]   : 0. Ilm, 1. Ilmm see (White et al., 2014)\n");
	printf("  --ig_ed=      [int]   : 0. default bi,amp for ig, 1. updated bi,amp for ig\n");
	printf("\n");
	printf(" *'mp': metapelite, 'mb': metabasite, 'ig': igneous H18->G23, 'igaw': igneous alkaline wet, 'igad': igneous alkaline dry, 'um': ultramafic, 'ume': ultramafic extended, 'mtl': mantle\n");
	printf("\n");
	printf(" **the list of oxides must be provided as follow:\n");
	printf("  'ig':               SiO2, Al2O3, CaO, MgO, FeOt, K2O, Na2O, TiO2, O, Cr2O3, H2O\n");
	printf("  'igaw':             SiO2, Al2O3, CaO, MgO, FeOt, K2O, Na2O, TiO2, O, Cr2O3, H2O\n");
	printf("  'igad':             SiO2, Al2O3, CaO, MgO, FeOt, K2O, Na2O, TiO2, O, Cr2O3\n");
	printf("  'mp':               SiO2, Al2O3, CaO, MgO, FeOt, K2O, Na2O, TiO2, O, MnO, H2O\n");
	printf("  'mb':               SiO2, Al2O3, CaO, MgO, FeOt, K2O, Na2O, TiO2, O, H2O\n");
	printf("  'um':               SiO2, Al2O3, MgO, FeOt, O, H2O, S\n");
	printf("  'ume':              SiO2, Al2O3, MgO, FeOt, O, H2O, S, CaO, Na2O\n");
	printf("  'mtl':              SiO2, Al2O3, CaO, MgO, FeOt, Na2O\n");
	printf("\n");
	printf(" Note that FeOt (total iron) is used here!\n");	
	printf("\n\n");
	printf(" Examples of single point calculation:\n");
	printf(" ------------------------------------\n");	
	printf("\n");
    printf("  ./MAGEMin --Verb=1 --db=ig --Temp=718.750 --Pres=30.5000 --test=0 >&log.txt\n");
	printf("  ./MAGEMin --Verb=1 --db=mp --ds=633 --Temp=518.750 --Pres=3.5000 --test=2 >&log.txt\n");
    printf("\n");
	printf(" Here, the verbose is active and the bulk rock composition of 'test 0' is selected. The output of the verbose is saved as a log file 'log.txt'\n");
    printf(" Note that you don't have to use a test bulk composition, you can provide you own using arg '--Bulk='\n");
	printf("\n\n");
	printf(" Example multiple points calculation:\n");
	printf(" ------------------------------------\n");	
    printf("\n");
	printf(" To run multiple points at once you can pass an input file containing the list of points such as\n");
    printf("\n");
    printf("  ./MAGEMin --Verb=1 --db=ig  --File='path_to_file' --n_points=x\n");
    printf("\n");
	printf(" where 'path_to_file' is the location of the file and 'x' is an integer corresponding to the total number of points contained in the file. The file must have one point per line using the following structure\n");
    printf("\n");
	printf("  Mode(0-1), Pressure(kbar), Temperature(C), Gam1, Gam2, ..., Gamn\n");
    printf("\n");
	printf(" *Mode = 0 for global minimization\n");
    printf("\n");
	printf(" A valid list of points is for instance (MAGEMin_input.dat):\n");
    printf("\n");	
    printf("  0 0.0 800.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n");
    printf("  0 4.0 800.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n");
    printf("  0 7.0 800.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n");
    printf("  0 7.0 700.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n");	
    printf("\n");	
	printf(" Example of parallel points calculation:\n");
	printf(" ---------------------------------------\n");	
    printf("\n");	
    printf(" Simply call 'MPI' before MAGEMin and give the number of cores you want to use. Valid calls using previously defined input file are for instance\n");	
    printf("\n");	
    printf("  mpirun -np 8 ./MAGEMin --db=ig --File=/path_to_file/MAGEMin_input.dat --n_points=4\n");
    printf("  mpiexec -n 8 ./MAGEMin --db=ig --File=/path_to_file/MAGEMin_input.dat --n_points=4\n");	
    printf("\n");	
	printf(" Other useful information:\n");
	printf(" -------------------------\n");	
    printf("\n");	 
	printf(" Bulk-rock composition (wt or mol) expressed as FeO and Fe2O3 can be converted using the Matlab GUI to MAGEMin format ( [wt,mol] -> [mol], [FeO and Fe2O3] -> [FeOt and O])\n");
    printf("\n");	 
    printf("\n");	 

}


void print_2D_double_array(double nx, double ny, double **array, char *title){
	int i,j;
	printf(" %s:\n",title);
	for (i = 0; i < nx; i++){
		for (j = 0; j < ny; j++){
			printf(" %+10f",array[i][j]);
		}
		printf("\n");
	}
	printf("\n");
}

void print_1D_double_array(double nx, double *array, char *title){
	int j;
	printf(" %s:\n",title);
	for (j = 0; j < nx; j++){
		printf(" %+10f",array[j]);
	}
	printf("\n");
}


void print_1D_int_array(double nx, int *array, char *title){
	int j;
	printf(" %s:\n",title);
	for (j = 0; j < nx; j++){
		printf(" %d",array[j]);
	}
	printf("\n");
}

/* generate a random double between 0 and a*/
double rnd(double a){
 	double b = ((double)rand()/(double)(RAND_MAX)) * a;
	return a;
}


double SUPCRT_to_HSC(double *ElH, double *comp, int size){
	double cor = 0.0;
	for (int i = 0; i < size; i++){
		cor -= comp[i]*ElH[i];
	}
	return cor;
}
double HSC_to_SUPCRT(double *ElH, double *comp, int size){
	double cor = 0.0;
	for (int i = 0; i < size; i++){
		cor += comp[i]*ElH[i];
	}
	return cor;
}


/* Normalize array to sum to 1 */
double sum_norm_xipi(double *xi, double *pi, int size) {
	int i;
	double norm = 0.0;
	for (i = 0; i < size; i++) {
		norm += fabs(xi[i]*pi[i] - pi[i]);
	}

	return norm;
}


/* Normalize array to sum to 1 */
double* norm_array(double *array, int size) {
	int i;
	double sum = 0.0;
	for (i = 0; i < size; i++) {
		sum += array[i];
	}
	for (i = 0; i < size; i++) {
		array[i] /= sum;
	}	
	return array;
}

/**
  retrieve bulk rock composition and PT compositions
*/
/**
  oxides that are raised to 1e-4 when (almost) absent from the bulk; all others may be zero
*/
int is_core_oxide(						const char 			*research_group,
										int 				 EM_database,
										const char 			*ox				){
	static const char *opt_mp[]   = {"H2O","MnO","O","TiO2","CaO","Na2O","K2O"};
	static const char *opt_mb[]   = {"TiO2","O","CaO","Na2O","K2O","H2O"};
	static const char *opt_ig[]   = {"H2O","TiO2","Cr2O3","O","K2O","Na2O","CaO"};
	static const char *opt_igd[]  = {"TiO2","Cr2O3","O","CaO","Na2O","K2O"};
	static const char *opt_um[]   = {"H2O","S","O"};
	static const char *opt_ume[]  = {"H2O","S","O","Cr2O3","CO2","CaO","Na2O","Al2O3"};
	static const char *opt_mtl[]  = {"CaO","Na2O"};
	static const char *opt_mpe[]  = {"H2O","S","O","MnO","TiO2","CO2","CaO","Na2O","K2O"};
	static const char *opt_all[]  = {"H2O","S","O","MnO","TiO2","CO2","CaO","Na2O","K2O","Cr2O3"};
	const char 	**opt = NULL;
	int 		  n   = 0;

	if (strcmp(research_group, "gh") == 0){ return (strcmp(ox, "FeO") == 0); }
	if (strcmp(research_group, "tc") != 0){ return 0; }

	if 		(EM_database == 0){ 					opt = opt_mp;  n = 7;  }
	else if (EM_database == 1 || EM_database == 11){ opt = opt_mb;  n = 6;  }
	else if (EM_database == 2 || EM_database == 10){ opt = opt_ig;  n = 7;  }
	else if (EM_database == 22 || EM_database == 3){ opt = opt_igd; n = 6;  }
	else if (EM_database == 4){ 					opt = opt_um;  n = 3;  }
	else if (EM_database == 5){ 					opt = opt_ume; n = 8;  }
	else if (EM_database == 6){ 					opt = opt_mtl; n = 2;  }
	else if (EM_database == 7){ 					opt = opt_mpe; n = 9;  }
	else if (EM_database == 8){ 					opt = opt_all; n = 10; }
	else { return 0; }

	for (int k = 0; k < n; k++){
		if (strcmp(ox, opt[k]) == 0){ return 0; }
	}
	return 1;
}

bulk_info retrieve_bulk_PT(				global_variable      gv,
										io_data 		    *input_data,
										int					 sgleP,
										bulk_info 			 z_b			){

	int 	arg_bulk_set = 0;
	for (int i = 0; i < gv.len_ox; i++){
		if (gv.arg_bulk[i] > 0.0){ arg_bulk_set = 1; }
	}

	/* bulk from command line arguments */
	if (arg_bulk_set == 1) {
		if (gv.verbose == 1){
			printf("\n");
			printf("  - Minimization using bulk-rock composition from arg\n");	
		}	
		for (int i = 0; i < gv.len_ox; i++){ 
			gv.bulk_rock[i] = gv.arg_bulk[i];
		}
	}
	/* bulk from file */
	if (strcmp( gv.File, "none") != 0){

		z_b.P = input_data[sgleP].P;
		z_b.T = input_data[sgleP].T + 273.15;					/** K to C 		*/

		if (input_data[sgleP].in_bulk[0] > 0.0){
			if (gv.verbose == 1){
				printf("\n");
				printf("   - Minimization using bulk-rock composition from input file\n");	
			}	
			for (int i = 0; i < gv.len_ox; i++){
				gv.bulk_rock[i] = input_data[sgleP].in_bulk[i];					
			}
		}
	}

	/* transform bulk from wt% to mol% for minimiation */
	if (strcmp( gv.sys_in, "wt") == 0){	
		for (int i = 0; i < gv.len_ox; i++){ gv.bulk_rock[i] /= z_b.masspo[i];}
	}

	if (gv.verbose == 1){	

		if (strcmp(gv.research_group, "tc") == 0) {
			if (gv.EM_database 		== 0){
				printf("  - Database                  : Metapelite (White et al., 2014)\n"	);
			}
			if (gv.EM_database 		== 1){
				printf("  - Database                  : Metabasite (Green et al., 2016)\n"	);
			}
			if (gv.EM_database 		== 11){
				printf("  - Database                  : Metabasite extended (Green et al., 2016 with oamp from Diener et al., 2007 and ta from Rebay et al., 2022)\n"	);
			}
			else if (gv.EM_database == 2){
				printf("  - Database                  : Igneous (Green et al., 2025, corrected after Holland et al., 2018)\n"	);
			}
	else if (gv.EM_database == 10){
				printf("  - Database                  : Igneous alkaline wet (Holland et al., 2026, in progress)\n"	);
			}
			else if (gv.EM_database == 22){
				printf("  - Database                  : Igneous dry (Su et al., 2026, corrected after Tomlinson & Holland, 2021)\n"	);
			}
			else if (gv.EM_database == 3){
				printf("  - Database                  : Igneous alkaline dry (Weller et al., 2024)\n"	);
			}
			else if (gv.EM_database == 4 ){
				printf("  - Database                  : Ultramafic (Evans & Frost., 2021)\n"	);
			}
			else if (gv.EM_database == 5 ){
				printf("  - Database                  : Ultramafic extended (Evans & Frost., 2021 with pl, amp and aug from Green et al., 2016)\n"	);
			}
			else if (gv.EM_database == 6 ){
				printf("  - Database                  : Mantle (Holland et al., 2013)\n"	);
			}
			else if (gv.EM_database == 7 ){
				printf("  - Database                  : Metapelite extended (White et al., 2014 with po from Evans & Frost., 2021, amp dio and aug from Green et al., 2016)\n"	);
			}
			else if (gv.EM_database == 8 ){
				printf("  - Database                  : Global solution dataset - union of mp/mb/mbe/ig/igd/igad/um/ume/mpe - White 2014, Green 2016, Holland 2018/2022/2024/2025, Tomlinson 2021, Evans & Frost 2021, Weller 2024, Baldwin 2005; mtl excluded; default ds636, some phases run off their originally-calibrated dataset)\n"	);
			}
		}
		else if (strcmp(gv.research_group, "sb") == 0) {
			if (gv.EM_database 		== 0){
				printf("  - Database                  : Stixrude and Bertelloni-Lithgow (2011)\n"	);
			}
			if (gv.EM_database 		== 1){
				printf("  - Database                  : Stixrude and Bertelloni-Lithgow (2021)\n"	);
			}
			if (gv.EM_database 		== 2){
				printf("  - Database                  : Stixrude and Bertelloni-Lithgow (2024)\n"	);
			}
		}
		else if (strcmp(gv.research_group, "gh") == 0) {
			printf("  - Database                  : Ghiorso/MELTS liquid, beta test\n"	);
		}


		if (strcmp( gv.sys_in, "mol") == 0){	
			printf("  - input system composition  : mol fraction\n"	);
		}
		else if (strcmp( gv.sys_in, "wt") == 0){	
			printf("  - input system composition  : wt fraction\n"	);
		}
		else{
			printf("  - input system composition  : unknown! [has to be mol or wt]\n");
		}
		printf("  - Buffer                    : %s\n",gv.buffer	);

	}	

	/** Normalize composition to sum to 1. 										*/
	norm_array(							gv.bulk_rock,
										gv.len_ox					);		

	int id_FeO = -1, id_O = -1;
	for (int i = 0; i < gv.len_ox; i++){
		if (strcmp(gv.ox[i], "FeO") == 0){ id_FeO = i; }
		if (strcmp(gv.ox[i], "O")   == 0){ id_O   = i; }
	}
	if (id_FeO >= 0 && id_O >= 0 && gv.bulk_rock[id_FeO] == 0.0 && gv.bulk_rock[id_O] > 0.0){
		gv.bulk_rock[id_O] = 0.0;
		norm_array(						gv.bulk_rock,
										gv.len_ox					);
		if (gv.verbose == 1){
			printf("  - FeO is absent: O (ferric iron) set to 0\n");
		}
	}

	/** here we check if the normalized mol fraction is < 1e-4 for core oxides */
	/** if it is, then the fraction is set to 1e-4 -> this is a current limitation of system component reduction */
	int renorm = 0;
	int ns_red = ((strcmp(gv.research_group, "tc") == 0 || strcmp(gv.research_group, "gh") == 0) && gv.ss_solver > 0 && gv.solver == 0);
	for (int i = 0; i < gv.len_ox; i++){
		if (gv.bulk_rock[i] < 1.0e-4 && !(ns_red && gv.bulk_rock[i] == 0.0) && is_core_oxide(gv.research_group, gv.EM_database, gv.ox[i]) == 1){
			gv.bulk_rock[i] = 1.0e-4;
			renorm = 1;
			if (gv.verbose == 1){
				printf("  - mol of %4s = %+.5f < 1e-4        : set back to 1e-4 to avoid minimization issues\n",gv.ox[i],gv.bulk_rock[i]);
			}
		}
	}
	if (gv.verbose == 1){
		printf("\n");
	}
	if (renorm == 1){
		norm_array(							gv.bulk_rock,
											gv.len_ox					);						
	}

	return z_b;
};


/**
  retrieve bulk rock composition and PT compositions
  This function is not used in the C version of MAGEMin, but can be called via the Julia wrapper MAGEMin_C to normalize the composition
 */
void convert_system_comp(				global_variable      gv,
										char 				*sys_in,
										bulk_info 			 z_b,		
										double 				*bulk_rock			){

	/* transform bulk from wt% to mol% for minimization */
	if (strcmp( sys_in, "wt") == 0){	
		for (int i = 0; i < gv.len_ox; i++){ bulk_rock[i] /= z_b.masspo[i];}
	}

};


/**
  test function for Brent method
*/
double AFunction(int mode, double v, double *data) {
	double val = 0.0;
	if (mode == 0){
		double r 	 = 1.0/v;
		double R1    = data[0];
		double T     = data[1];
		double c1    = data[2];
		double c2    = data[3];
		double c3    = data[4];
		double c4    = data[5];
		double c5    = data[6];
		double c6    = data[7];
		double c7    = data[8];
		double c8    = data[9];
		double c9    = data[10];
		double c10   = data[11];
		double p_bar = data[12];

		val =  R1*T*( (r) + c1*pow(r,2.0) - pow(r,2.0)*( (c3 + 2.0*c4*(r) + 3.0*c5*pow(r,2.0) + 4.0*c6*pow(r,3.0) ) / pow(c2 + c3*(r) + c4*pow(r,2.0) + c5*pow(r,3.0) + c6*pow(r,4.0),2.0)) + c7*pow(r,2.0)*exp(-c8*(r)) + c9*pow(r,2.0)*exp(-c10*(r))) - p_bar;
	}
	else if (mode == 1){
		
		double sfdh    = data[0];
		double P       = data[1];
		double sfdhv   = data[2];
		double sfw     = data[3];
		double T       = data[4];
		double sfwv    = data[5];
		double sfn     = data[6];
		double R       = data[7];
		double sffac   = data[8];

		val = ( sfdh + P*sfdhv + (sfw + P*sfwv)*(2.*v - 1.) + sfn/(sfn + 1.)*R*T * (log(sfn*(1. - v)/(1. + sfn*v)) - sffac*log((1. - v)/(sfn + v))) );
	}
	else if (mode == 2) {

		double sfdh    = data[0];
		double P       = data[1];
		double sfdhv   = data[2];
		double sfw     = data[3];
		double sfwv    = data[4];
		double sffac   = data[5];
		double sfn     = data[6];
		double R       = data[7];
		double T       = data[8];
		
		val = ( sfdh + P*sfdhv + (sfw + P*sfwv)*(2.*v - 1.) + sffac*sfn/(sfn + 1.)*R*T * log(sfn*pow(1. - v,2.0)/((1. + sfn*v)*(sfn + v))) );
	}
	else{
		printf("Mode is not implemented!");
	}
	
  return val;
}

/** 
  TRUE if x1*x2 negative
*/
int RootBracketed(double x1,double x2) {
  int result;
  if ((x1 > 0. && x2 > 0.) || (x1 < 0. && x2 < 0.)) 
    result = FALSE;
  else
    result = TRUE;
  return result;
}

/** 
  returns the minimum of two real numbers
*/
double Minimum(double a,double b) {
  return ((a) < (b) ? (a) : (b));
}

/** 
  returns the maimum of two real numbers
*/
double Maximum(double a,double b) {
  return ((a) > (b) ? (a) : (b));
}

/**
  main Brent root finding routine 
*/
double BrentRoots(  double  x1, 
					double  x2, 
					double *data,
					double  Tolerance,
					
					int 	mode,
					int 	maxIterations,
					double *valueAtRoot,
					
					int 	*niter, 
					int 	*error 			
){

  double FPP = 1e-11, nearzero = 1e-40;

  double result, AA, BB, CC, DD, EE, FA, FB, FC, Tol1, PP, QQ, RR, SS, xm;
  int i, done;
  result 	= 0.0;
  EE 		= 0.0;
  CC 		= 0.0;

  i = 0; done = FALSE;   *error = 0;
  AA = x1;  BB = x2;  FA = AFunction(mode,AA,data); FB = AFunction(mode,BB,data);

  if (!(RootBracketed(FA,FB))) 
    *error = 1;
  else {
    FC = FB;
    do {
      if (!(RootBracketed(FC,FB))) {
        CC = AA; FC = FA; DD = BB - AA; EE = DD;
      }
      if (fabs(FC) < fabs(FB)) {
        AA = BB; BB = CC; CC = AA;
        FA = FB; FB = FC; FC = FA;
      }
      Tol1 = 2.0 * FPP * fabs(BB) + 0.5 * Tolerance;
      xm = 0.5 * (CC-BB);
      if ((fabs(xm) <= Tol1) || (fabs(FA) < nearzero)) {
        result = BB;
        done = TRUE;
        *valueAtRoot = AFunction(mode,result,data);
      } // A root has been found
      else {
        if ((fabs(EE) >= Tol1) && (fabs(FA) > fabs(FB))) {
          SS = FB/ FA;
          if (fabs(AA - CC) < nearzero) {
            PP = 2.0 * xm * SS;
            QQ = 1.0 - SS;
          }
          else {
            QQ = FA/FC;
            RR = FB /FC;
            PP = SS * (2.0 * xm * QQ * (QQ - RR) - (BB-AA) * (RR - 1.0));
            QQ = (QQ - 1.0) * (RR - 1.0) * (SS - 1.0);
          }
          if (PP > nearzero) QQ = -QQ;
          PP = fabs(PP);
          if ((2.0 * PP) < Minimum(3.0*xm *QQ-fabs(Tol1 * QQ), fabs(EE * QQ))) {
            EE = DD;  DD = PP/QQ;
          }
          else {
            DD = xm;   EE = DD;
          }
        }
        else {
          DD = xm;
          EE = DD;
        }
        AA = BB;
        FA = FB;
        if (fabs(DD) > Tol1) 
          BB = BB + DD;
        else {
          if (xm > 0.0) BB = BB + fabs(Tol1);
          else BB = BB - fabs(Tol1);
        }
        FB = AFunction(mode,BB,data);
        i++;
      }
	}  while ((!done) && (i < maxIterations));
    if (i >= maxIterations) *error = 2;
  }
  *niter = i;
  return result;
}


/**
  function to calculate norm of a vector
*/
double norm_vector(double *array ,int n){
	double norm = 0.0;
	for (int i = 0; i < n; i++){
		norm += array[i]*array[i];
	}
	norm = pow(norm,0.5);
	return norm;
}

/**
  same as norm_vector, but each entry is normalized by the corresponding
  bulk oxide abundance before being squared - so a trace oxide's
  contribution reflects its own relative imbalance rather than being
  measured on the same absolute scale as major oxides (see PGE_function.c's
  BR_norm convergence check, gated by gv.BR_rel_norm). Oxides with a
  near-zero bulk abundance (below 1e-8) fall back to the unnormalized
  (absolute) residual, matching norm_vector's behavior for that entry -
  those axes are excluded from n (z_b.nzEl_val) upstream anyway.
*/
double relative_norm_vector(double *array, double *bulk, int n){
	double norm = 0.0;
	for (int i = 0; i < n; i++){
		double b = fabs(bulk[i]);
		double r = (b > 1e-8) ? array[i]/b : array[i];
		norm += r*r;
	}
	norm = pow(norm,0.5);
	return norm;
}

/**
  function to calculate the Euclidean distance between two normalized vectors
  - used to decypher which phase to add during phase update
*/
double euclidean_distance(double *array1 ,double *array2 ,int n){
	double norm = 0.0;
	
	for (int i = 0; i < n; i++){
		norm += (array1[i]-array2[i])*(array1[i]-array2[i]);
	}
	norm = pow(norm,0.5);
	return norm;
}

double partial_euclidean_distance(double *array1 ,double *array2 ,int n){
	double norm = 0.0;
	
	for (int i = 0; i < n; i++){
		norm += (array1[i]-array2[i])*(array1[i]-array2[i]);
	}

	return norm;
}
/**
  inverse a matrix using LAPACKE dgetrf and dgetri

  When precond != 0, the matrix is equilibrated (Ruiz-style iterative
  row/column scaling) before factorization and the true inverse is
  recovered by unscaling afterward, to improve numerical conditioning
  when entries span many orders of magnitude (e.g. a stoichiometric
  matrix with a trace-oxide row/column next to major-oxide ones).

  The scale/unscale round-trip below is written using a single flat-index
  convention (idx = a + b*n) without assuming whether that corresponds to
  row-major or column-major storage - deliberately so, since the two
  branches below (__APPLE__ raw Fortran calls vs LAPACKE_ROW_MAJOR) do not
  agree on that. Scaling entry idx=a+b*n by s1[a]*s2[b] before inversion
  and unscaling the result by s2[a]*s1[b] (roles swapped) after inversion
  recovers the exact true inverse regardless of which physical convention
  LAPACK uses underneath - only self-consistency between the scale and
  unscale steps matters, not which axis is "really" the row.

  precond == 0 leaves this function's behavior completely unchanged
  (the exact pre-existing code path, no scaling applied).
*/
void inverseMatrix(int *ipiv, double *A1, int n, double *work, int lwork, int precond){
	int    info;
	double s1[n], s2[n];

	if (precond){
		for (int i = 0; i < n; i++){ s1[i] = 1.0; s2[i] = 1.0; }

		const int n_ruiz_iter = 2;
		for (int iter = 0; iter < n_ruiz_iter; iter++){
			for (int a = 0; a < n; a++){
				double m = 0.0;
				for (int b = 0; b < n; b++){
					double v = fabs(A1[a + b*n]);
					if (v > m){ m = v; }
				}
				double r = (m > 0.0) ? 1.0/m : 1.0;
				for (int b = 0; b < n; b++){ A1[a + b*n] *= r; }
				s1[a] *= r;
			}
			for (int b = 0; b < n; b++){
				double m = 0.0;
				for (int a = 0; a < n; a++){
					double v = fabs(A1[a + b*n]);
					if (v > m){ m = v; }
				}
				double c = (m > 0.0) ? 1.0/m : 1.0;
				for (int a = 0; a < n; a++){ A1[a + b*n] *= c; }
				s2[b] *= c;
			}
		}
	}

	/* call lapacke to inverse Matrix */
	#if __APPLE__
			dgetrf(&n, &n, A1, &n, ipiv, &info);
			dgetri(&n, A1, &n, ipiv, work, &lwork, &info);

	#else
		info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, n, n, A1, n, ipiv);
		info = LAPACKE_dgetri_work(LAPACK_ROW_MAJOR, n, A1, n, ipiv, work, lwork);
	#endif

	if (precond){
		for (int a = 0; a < n; a++){
			for (int b = 0; b < n; b++){
				A1[a + b*n] *= s2[a] * s1[b];
			}
		}
	}

};

// Function to perform vector-matrix multiplication
void vector_matrix_multiplication(double* v, double** M, double* result, int vector_size, int matrix_cols) {
    for (int j = 0; j < matrix_cols; j++) {
        result[j] = 0.0;
        for (int i = 0; i < vector_size; i++) {
            result[j] += v[i] * M[i][j];
        }
    }
}
// Function to perform matrix-vector multiplication
void matrix_vector_multiplication(double** M, double* v, double* result, int matrix_rows, int matrix_cols) {
    for (int i = 0; i < matrix_rows; i++) {
        result[i] = 0.0;
        for (int j = 0; j < matrix_cols; j++) {
            result[i] += M[i][j] * v[j];
        }
    }
}

/**
  vector vectorT multiplication
*/	
double VecVecMul(double *B0, double *B1, int n){
	double result = 0.0;
	for (int i = 0; i < n; i++){
		result += (B0[i]*B1[i]);
	}
	return result;
};

/**
  vector matrix multiplication
*/	
void VecMatMul(double *B1, double *A1, double *B, int n){
	int i,j,k;
	for (i = 0; i < n; i++){
		B1[i] = 0.0;
		for (j = 0; j < n; j++){
			k = j + i*n;
			B1[i] += B[j]*A1[k];
		}
	}
};

/**
  matrix vector multiplication
*/	
void MatVecMul(double *A1, double *br, double *n_vec, int n){
	
	int i,j,k;
	for (i = 0; i < n; i++){
		n_vec[i] = 0.0;
		for (j = 0; j < n; j++){
			k = j + i*n;
			n_vec[i] += br[j]*A1[k];
		}
		if ( n_vec[i] < 1e-15){
			n_vec[i] = 1e-15; 
		}
	}
};


/**
  get active endmember
*/
int get_active_em(double *array, int n){
	int sum = 0.;
	for (int i = 0; i < n; i++){
		sum += array[i];
	}
	return sum;
};

/** 
  compare last character of a string with a reference character
  - function to find out the Liquid endmembers, and remove them from considerations after levelling
*/
int EndsWithTail(char *name, char* tail) {
    if (strlen(tail) > strlen(name))
        return 0;

    int len = strlen(name);

    if (strcmp(&name[len-strlen(tail)],tail) == 0)
        return 1;
    return 0;
}

/**
  function to calculate the sum of an array
*/
double sum_array(double *array, int size) {
	int i;
	double sum = 0.0;
	for (i = 0; i < size; i++) {
		sum += array[i];
	}
	return sum;
}

/**
  function to compare the sign of two variables
*/
int check_sign(double v1, double v2) {
	return ( (v1/fabs(v1) + v2/fabs(v2) == 0.0) ? (1) : (0));
}

/**
  function to compare the sign of two variables
*/
double sign(double x) {
	//return ( fabs(x)/x );
	return ( 1.0 );
}

/* Auxiliary routine: printing norms of matrix columns */
void print_vector_norm( char* desc, int m, int n, double* a, int lda ) {
        int i, j;
        double norm;
        printf( "\n %s\n", desc );
        for( j = 0; j < n; j++ ) {
                norm = 0.0;
                for( i = 0; i < m; i++ ) norm += a[i*lda+j] * a[i*lda+j];
                printf( " %g", norm );
        }
        printf( "\n" );
}

/*****************************************************************************************/


/**
	function to print out considered phases structure 
*/
void print_cp(		global_variable	 gv,
					csd_phase_set  	*cp
){
	printf("PRINT CONSIDERED PHASES\n");
	printf("------------------------\n\n");
	
	printf(" N_solvi %d: \n",gv.len_cp);
	for (int i = 0; i < gv.len_ss; i++){	
		printf(" %4s %d | ",gv.SS_list[i],gv.n_solvi[i]);
		printf("\n");
	}
	printf("\n");
	
	for (int i = 0; i < gv.len_cp; i++){		
		printf("[ #%d ]\n",i);
		printf(" SS name:  %4s\n",   cp[i].name);
		printf(" SS id:     %d\n",   cp[i].id);
		printf(" SS_nxeos:  %d\n",   cp[i].n_xeos);
		printf(" SS_nem:    %d\n",   cp[i].n_em);
		printf(" SS_df:    %+10f\n", cp[i].df*cp[i].factor);
		printf(" SS_factor:%+10f\n", cp[i].factor);
		printf(" SS_min_time:%+10f\n", cp[i].min_time);
	 	printf(" SS_flags: ");
		for (int ii = 0; ii < gv.n_flags; ii++){
			printf(" %d",cp[i].ss_flags[ii]);
		}
		printf("\n");
		printf(" SS_mode:  %+10f\n", cp[i].ss_n);
		printf("\n");
	 	printf(" SS_p_em:  ");
		for (int ii = 0; ii < cp[i].n_em; ii++){
			printf("%+10f ",cp[i].p_em[ii]);
		}
		printf("\n");
	 	printf(" SS_mu:  ");
		for (int ii = 0; ii < cp[i].n_em; ii++){
			printf("%+10f ",cp[i].mu[ii]);
		}
		printf("\n");		
	 	printf(" SS_xi_em:  ");
		for (int ii = 0; ii < cp[i].n_em; ii++){
			printf("%+10f ",cp[i].xi_em[ii]*cp[i].p_em[ii]);
		}
		printf("\n");
	 	printf(" SS_dgss:  ");
		for (int ii = 0; ii < cp[i].n_xeos; ii++){
			printf("%+10f ",cp[i].dguess[ii]);
		}
		printf("\n");
	 	printf(" SS_xgss:  ");
		for (int ii = 0; ii < cp[i].n_xeos; ii++){
			printf("%+10f ",cp[i].xeos[ii]);
		}
		printf("\n");
		printf("\n");
	}
};


global_variable get_tests_bulks(	global_variable  	 gv		
){

	if ( strcmp(gv.research_group, "tc") 	== 0 ){
		if 		(gv.EM_database == 0){
			gv = get_bulk_metapelite( 		gv );
		}
		else if (gv.EM_database == 1){
			gv = get_bulk_metabasite( 		gv );
		}
		else if (gv.EM_database == 11){
			gv = get_bulk_metabasite( 		gv );
		}
		else if (gv.EM_database == 2){
			gv = get_bulk_igneous( 			gv );
		}
	else if (gv.EM_database == 10){
			gv = get_bulk_igneous_igaw( 	gv );
		}
		else if (gv.EM_database == 22){
			gv = get_bulk_igneous_igd( 		gv );
		}
		else if (gv.EM_database == 3){
			gv = get_bulk_igneous_igad( 	gv );
		}
		else if (gv.EM_database == 4){
			gv = get_bulk_ultramafic( 		gv );
		}
		else if (gv.EM_database == 5){
			gv = get_bulk_ultramafic_ext( 	gv );
		}
		else if (gv.EM_database == 6){
			gv = get_bulk_mantle( 			gv );
		}
		else if (gv.EM_database == 7){
			gv = get_bulk_metapelite_ext( 	gv );
		}
		else if (gv.EM_database == 8){
			gv = get_bulk_all( 			gv );
		}
		else{
			printf(" Wrong database...\n");
		}
	}
	else if ( strcmp(gv.research_group, "sb") 	== 0 ){
		if 		(gv.EM_database == 0){
			gv = get_bulk_stx11( 		gv );
		}
		else if (gv.EM_database == 1){
			gv = get_bulk_stx21( 		gv );
		}
		else if (gv.EM_database == 2){
			gv = get_bulk_stx24( 		gv );
		}
		else{
			printf(" Wrong database...\n");
		}
	}
	else if ( strcmp(gv.research_group, "gh") 	== 0 ){
		if (gv.EM_database == 2){
			/* pMELTS: 12-oxide bulk (CO2 dropped) - see gh_db_pmelts_dataset */
			gv = get_bulk_pmelts_dataset( 	gv );
		}
		else{
			gv = get_bulk_gh( 		gv );
		}
	}
	else if ( strcmp(gv.research_group, "br") 	== 0 ){
		gv = get_bulk_br( 		gv );
	}
	else{
		printf(" Wrong research group...\n");
	}


	return gv;
}

/**
   rotate G-hyperplane using Gamma
*/
void print_SS_informations(		global_variable gv,
								SS_ref 			SS_ref_db,
								int				iss		
){
	printf(" %4s  | %+10f | %2d | %+10f | %+10f | ",gv.SS_list[iss],SS_ref_db.df,SS_ref_db.sf_ok,SS_ref_db.sum_xi,SS_ref_db.LM_time);
	for (int k = 0; k < SS_ref_db.n_xeos; k++) {
		printf(" %+6f",SS_ref_db.xeos[k]);
	}
	printf("\n");
	// for (int k = 0; k < SS_ref_db.n_xeos; k++) {
	// 	printf(" %+10f",SS_ref_db.dfx[k]);
	// }
	// for (int k = SS_ref_db.n_xeos; k < 12; k++){
	// 	printf(" %10s","-");
	// }
	// printf("\n");
}

/**
   rotate G-hyperplane using Gamma
*/
SS_ref rotate_hyperplane(	global_variable gv,
							SS_ref 			SS_ref_db		){
	
	/** rotate gbase with respect to the G-hyperplane (change of base) */
	for (int k = 0; k < SS_ref_db.n_em; k++) {
		SS_ref_db.gb_lvl[k] = SS_ref_db.gbase[k];
		for (int j = 0; j < gv.len_ox; j++) {
			SS_ref_db.gb_lvl[k] -= SS_ref_db.Comp[k][j]*gv.gam_tot[j];
		}
	}	

	return SS_ref_db;
}

/**
   non rotated G-hyperplane
*/
SS_ref non_rot_hyperplane(	global_variable gv,
							SS_ref 			SS_ref_db		){
	
	/** rotate gbase with respect to the G-hyperplane (change of base) */
	for (int k = 0; k < SS_ref_db.n_em; k++) {
		SS_ref_db.gb_lvl[k] = SS_ref_db.gbase[k];
	}	
	
	return SS_ref_db;
}

/**
   raw G-hyperplane using Gamma
*/
SS_ref raw_hyperplane(		global_variable  gv,
							SS_ref 			 SS_ref_db,
							double 			*gb				){
	
	/** rotate gbase with respect to the G-hyperplane (change of base) */
	for (int k = 0; k < SS_ref_db.n_em; k++) {
		SS_ref_db.gb_lvl[k] = gb[k];
	}	
	
	return SS_ref_db;
}


/**
   restrict solution phase hyper volume for local minimization
*/
SS_ref restrict_SS_HyperVolume(		global_variable gv, 
									SS_ref 			SS_ref_db,
									double 			box_size		){
									
	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		SS_ref_db.bounds[j][0] = SS_ref_db.iguess[j] - box_size;
		SS_ref_db.bounds[j][1] = SS_ref_db.iguess[j] + box_size;
		
		if (SS_ref_db.bounds[j][0] < SS_ref_db.bounds_ref[j][0]){
			SS_ref_db.bounds[j][0] = SS_ref_db.bounds_ref[j][0];
		}
		if (SS_ref_db.bounds[j][1] > SS_ref_db.bounds_ref[j][1]){
			SS_ref_db.bounds[j][1] = SS_ref_db.bounds_ref[j][1];
		}
	}
						
	return SS_ref_db;										
}

/**
   check bounds
*/
SS_ref check_SS_bounds(		global_variable gv, 
							SS_ref SS_ref_db					){
									
	for (int j = 0; j < SS_ref_db.n_xeos; j++){
		if (SS_ref_db.iguess[j] < SS_ref_db.bounds_ref[j][0]){
			SS_ref_db.iguess[j] = SS_ref_db.bounds_ref[j][0];
		}
		if (SS_ref_db.iguess[j] > SS_ref_db.bounds_ref[j][1]){
			SS_ref_db.iguess[j] = SS_ref_db.bounds_ref[j][1];
		}
	}
						
	return SS_ref_db;										
}

/**
   retrieve the number of solution phase that are active 
*/
int getActiveSPhaseN(	global_variable gv,
						PP_ref *PP_ref_db,
						SS_ref *SS_ref_db		){
	
	int n = 0;
	for (int i = 0; i < gv.len_ss; i++){
		if (SS_ref_db[i].ss_flags[1] == 1){	n += 1;	}
	}
	
	return n;
}

/**
   retrieve the number of phases that are active 
*/
int getActivePhaseN(	global_variable gv,
						PP_ref *PP_ref_db,
						SS_ref *SS_ref_db		){
	
	int n = 0;
	for (int i = 0; i < gv.len_ss; i++){
		if (SS_ref_db[i].ss_flags[1] == 1){	n += 1;	}
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1){	n += 1;	}
	}	
	return n;
}

int get_act_sf(double *A, int n){
	int n_act_sf = 0;						
	for (int j = 0; j < n; j++){
		if (A[j] < 0.0){
			n_act_sf += 1;
		}
	}
	return n_act_sf;
}

void get_act_sf_id(int *result, double *A, int n){
	int ix = 0;
	for (int i = 0; i < n; i++){
		if (A[i] < 0.0){
			result[ix] = i;
			ix += 1;
		}
	}	
}

/**
	get id of active pure phases
*/
global_variable get_pp_id(	global_variable  	 gv		
){
	/* extact pure phases to take into account */
	int k = 0;
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1){
			//gv.nEntry_sys += 1;
			gv.pp_id[k] = i;
			k       += 1;
		}
	}
	
	if (gv.n_pp_phase != k){
		printf("\n   !WARNING! inconsistent number of active phases (n_pp_phase vs sum(pp_flag[1])\n");
		printf("   !WARNING! n_pp_phase %i; sum(pp_flag[1]) %i;\n\n",gv.n_pp_phase,k);
	}
	
	return gv;
}

/**
	get id of active solution phases
*/
global_variable get_ss_id(	global_variable  	 gv,
							csd_phase_set  		*cp		
){
	/* extact solution phases to take into account */
	int k = 0;
	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			//gv.nEntry_sys += cp[i].n_xeos;
			gv.cp_id[k] = i;
			k += 1;
		}
	}
	
	if (gv.n_cp_phase != k){
		printf("\n   !WARNING! inconsistent number of active phases (n_ss_phase vs sum(ss_flag[1])\n");
		printf("   !WARNING! n_ss_phase %i; sum(ss_flag[1]) %i;\n\n",gv.n_cp_phase,k);
	}
	
	return gv;
}

/**
  Melt-fraction correction for P-wave and S-wave velocities
  The routine uses the reduction formulation of Clark et al., (2017) and is based on the equilibrium geometry model for the solid skeleton of Takei et al., 1997.
  * aspectRatio:  Coefficient defining the geometry of the solid framework (contiguity): 0.0 (layered melt distributed) < 0.1 (grain boundary melt) < 1.0 (melt in separated bubble pockets)
  
	printf(" Vp_Sol      (harm) : %+12.5f\t [km/s]\n",gv.solid_Vp);
	printf(" Vs_Sol      (harm) : %+12.5f\t [km/s]\n",gv.solid_Vs);
	gv.solid_Vs = anelastic_correction( 0,
										gv.solid_Vs,
										z_b.P,
										z_b.T 		);
	printf(" Vs_Sol      (anel) : %+12.5f\t [km/s]\n",gv.solid_Vs);
	if (gv.melt_fraction > 0.0){
		wave_melt_correction(  	gv.melt_bulkModulus,
								gv.solid_bulkModulus,
								gv.solid_shearModulus,
								gv.melt_density,
								gv.solid_density,
								gv.solid_Vp,	
								gv.solid_Vs,
								gv.melt_fraction,
								0.1,
								gv.V_cor				);
		printf("\n Vp_Melt_cor        : %+12.5f\t [km/s]\n",  gv.V_cor[0]);
		printf(" Vs_Melt_cor        : %+12.5f\t [km/s]\n",	gv.V_cor[1]);
		printf(" Vp/Vs_Melt_cor     : %+12.5f\t [km/s]\n",gv.V_cor[0]/gv.V_cor[1]);
	}
	printf("\n");

*/
global_variable wave_melt_correction( 	global_variable     gv,
										bulk_info 			z_b,	
										double  			aspectRatio		)
{

	if (gv.melt_fraction > 0.0 && gv.V_cor[1] > 0.0){
		double sum 	 =  gv.melt_fraction + gv.solid_fraction;
		gv.solid_fraction		/= sum;
		gv.melt_fraction	/= sum;

		double poisson = 0.25;

		double aij[3][4] ={ {0.318, 6.780, 57.560, 0.182},
							{0.164, 4.290, 26.658, 0.464},
							{1.549, 4.814, 8.777, -0.290}   };

		double bij[2][2] ={  {-0.3238, 0.2341},
							{-0.1819, 0.5103}  			};

		double a[3];
		double b[2];

		for (int i = 0; i < 3; i++){
			a[i] = aij[i][0]*exp( aij[i][1]*(poisson-0.25) + aij[i][2]*pow(poisson - 0.25,3.0) ) + aij[i][3];
		}
		for (int i = 0; i < 2; i++){
			b[i] = bij[i][0]*poisson + bij[i][1];
		}
		
		double nk      = a[0]*aspectRatio + a[1]*(1.0 - aspectRatio) + a[2]*aspectRatio*(1.0 - aspectRatio)*(0.5 - aspectRatio);
		double nmu     = b[0]*aspectRatio + b[1]*(1.0 - aspectRatio);

		double ksk_k   = pow(aspectRatio,nk);
		double musk_mu = pow(aspectRatio,nmu);

		double ksk     = ksk_k*gv.solid_bulkModulus;
		double musk    = musk_mu*gv.solid_shearModulus;

		double kb      = (1.0-gv.melt_fraction)*ksk;
		double mu      = (1.0-gv.melt_fraction)*musk;

		double LambdaK = gv.solid_bulkModulus/kb;
		double LambdaG = gv.solid_shearModulus/mu;

		double beta    = gv.solid_bulkModulus/gv.melt_bulkModulus;
		double gamma   = gv.solid_shearModulus/gv.solid_bulkModulus;

		double deltaVp = (((((beta -1.0)*LambdaK) / ((beta-1.0) + LambdaK) + 4.0/3.0*gamma*LambdaG ) / ( 1.0 + 4.0/3.0*gamma)) - (1.0 - gv.melt_density/gv.solid_density) )*(gv.melt_fraction/2.0);
		double deltaVs = ( LambdaG - (1.0 - gv.melt_density/gv.solid_density) )*(gv.melt_fraction/2.0);

		gv.V_cor[0] = gv.solid_Vp - deltaVp*gv.solid_Vp;
		gv.V_cor[1] = gv.solid_Vs - deltaVs*gv.solid_Vs;

		if (gv.V_cor[0] < 0.0){ gv.V_cor[0] = 0.0;}
		if (gv.V_cor[1] < 0.0){ gv.V_cor[1] = 0.0;}

	}


	if (gv.melt_fraction == 0.0){
		//aspect ratio has been choosen by hand to fit Vs = 2.0km/s at surface.
		aspectRatio 				= 0.25;
		double poisson 			 	= 0.25;

		double depth_m 				= z_b.P*1e5/(2600.0*9.81);
		double porosity_fraction 	= 0.474/pow(1.0+0.071*depth_m,5.989);

		double solid_fraction    	= 1.0 - porosity_fraction;
		double porosity_density  	= 1000.0;
		double porosity_bulkModulus = 2.9;
		double aij[3][4] ={ {0.318, 6.780, 57.560, 0.182},
							{0.164, 4.290, 26.658, 0.464},
							{1.549, 4.814, 8.777, -0.290}   };

		double bij[2][2] ={  {-0.3238, 0.2341},
							{-0.1819, 0.5103}  			};

		double a[3];
		double b[2];

		for (int i = 0; i < 3; i++){
			a[i] = aij[i][0]*exp( aij[i][1]*(poisson-0.25) + aij[i][2]*pow(poisson - 0.25,3.0) ) + aij[i][3];
		}
		for (int i = 0; i < 2; i++){
			b[i] = bij[i][0]*poisson + bij[i][1];
		}
	
		double nk      = a[0]*aspectRatio + a[1]*(1.0 - aspectRatio) + a[2]*aspectRatio*(1.0 - aspectRatio)*(0.5 - aspectRatio);
		double nmu     = b[0]*aspectRatio + b[1]*(1.0 - aspectRatio);

		double ksk_k   = pow(aspectRatio,nk);
		double musk_mu = pow(aspectRatio,nmu);

		double ksk     = ksk_k*gv.solid_bulkModulus;
		double musk    = musk_mu*gv.solid_shearModulus;

		double kb      = (1.0-porosity_fraction)*ksk;
		double mu      = (1.0-porosity_fraction)*musk;

		double LambdaK = gv.solid_bulkModulus/kb;
		double LambdaG = gv.solid_shearModulus/mu;

		double beta    = gv.solid_bulkModulus/porosity_bulkModulus;
		double gamma   = gv.solid_shearModulus/gv.solid_bulkModulus;

		// double deltaVp = (((((beta -1.0)*LambdaK) / ((beta-1.0) + LambdaK) + 4.0/3.0*gamma*LambdaG ) / ( 1.0 + 4.0/3.0*gamma)) - (1.0 - porosity_density/gv.solid_density) )*(porosity_fraction/2.0);
		double deltaVs = ( LambdaG - (1.0 - porosity_density/gv.solid_density) )*(porosity_fraction/2.0);

		// gv.V_cor[0] = gv.solid_Vp - deltaVp*gv.solid_Vp;
		gv.V_cor[1] = gv.solid_Vs - deltaVs*gv.solid_Vs;

		// if (gv.V_cor[0] < 0.0){ gv.V_cor[0] = 0.0;}
		if (gv.V_cor[1] < 0.0){ gv.V_cor[1] = 0.0;}	

	}
	return gv;

}	

double anelastic_correction(  	int 	water,
								double 	Vs0,
								double 	P,
								double 	T 		)
{
	double rH = 0.0, COH = 0.0;
    double kbar2pa = 100.0e3;

    double Pref    = P*kbar2pa;            	//pa
    double R       = 8.31446261815324;

    // values based on fitting experimental constraints (Behn et al., 2009)
    double alpha   = 0.27;
    double B0      = 1.28e8;               	//m/s
    double dref    = 1.24e-5;             	//m
    double COHref  = 50.0/1e6;             	//50H/1e6Si

    double Gref    = 1.09;
    double Eref    = 505.0e3;              	//J/mol
    double Vref    = 1.2e-5;               	//m3*mol

    double G       = 1.00;
    double E       = 420.0e3;              	//J/mol (activation energy)
    double V       = 1.2e-5;               	//m3*mol (activation volume)

    // using remaining values from Cobden et al., 2018
    // double omega   = 0.01;                 	//Hz (frequency to match for studied seismic system)
    double omega   = 3.0;                 	//Hz (frequency for Toba)
    double d       = 1e-2;                 	//m (grain size)
    
    if (water == 0){
        COH     = 50.0/1e6;             	//for dry mantle
        rH      = 0.0;                  	//for dry mantle
	}
	else if(water == 1){
        COH     = 1000.0/1e6;          	 	//for damp mantle    
        rH      = 1.0;                	  	//for damp mantle
	}
	else if(water == 2){
        COH     = 3000.0/1e6;           	//for wet mantle (saturated water)
        rH      = 2.0;                  	//for wet mantle
	}
	else{
        printf("WARN: water mode is not implemented. Valid values are 0 (dry),1 (dampened) and 2 (wet)\n");	
	}

    double B       = B0*pow(dref,G-Gref)*pow(COH/COHref,rH) * exp(((E+Pref*V)-(Eref + Pref*Vref))/(R*T));
    double Qinv    = pow( B*pow(d,(-G))*(1.0/omega) * exp(- (E+Pref*V)/(R*T)) ,alpha);
    double Vs_anel = Vs0*(1.0 - (Qinv)/(2.0*tan(3.141592*alpha/2.0) ) );

    return Vs_anel;

}


double calculate_mass_phase(	int 		 	nox,
								bulk_info 	 	z_b,
								double 		   *ph_comp_mol){
	double mass_phase = 0.0;
	for (int i = 0; i < nox; i++){
		mass_phase += z_b.masspo[i] * ph_comp_mol[i];
	}

	return mass_phase / 1e6;
}

/** 
   This routine convert the molar fraction on 1 atom basis to mol fraction 
*/
global_variable compute_phase_mol_fraction(			global_variable 	 gv,
													bulk_info 	 		 z_b,
													PP_ref  			*PP_ref_db,
													SS_ref  			*SS_ref_db,
													csd_phase_set  		*cp					){
														
	int nox  = gv.len_ox;
	double n_at_bulk = 0.0;
	/* number of atom of bulk-rock composition */
	for (int i = 0; i < nox; i++){
		n_at_bulk += z_b.bulk_rock[i] * z_b.apo[i];
	}

	/* solution phases */
	double sum, n_at_ph, sum_mol_tot, sum_wt, sum_wt_tot;
	double sum_mol_buffer, sum_wt_buffer;
	sum_mol_tot = 0.0;

	sum_wt_tot	= 0.0;
	sum_mol_buffer = 0.0;
	sum_wt_buffer  = 0.0;
	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){

			sum 		= 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				sum += cp[i].ss_comp[j];
			}

			n_at_ph 	= 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				n_at_ph += cp[i].ss_comp[j]/sum * z_b.apo[j];
			}

			for (int j = 0; j < gv.len_ox; j++){
				cp[i].ss_comp_mol[j] = cp[i].ss_comp[j]/sum;
			}
			sum_wt  	= 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				cp[i].ss_comp_wt[j] = cp[i].ss_comp_mol[j] * z_b.masspo[j];
				sum_wt += cp[i].ss_comp_wt[j];
			}	
		
			for (int j = 0; j < gv.len_ox; j++){
				cp[i].ss_comp_wt[j] /= sum_wt;
			}	

			cp[i].factor_norm = n_at_bulk/n_at_ph;
			if (strcmp(gv.SS_list[cp[i].id], "DEW") == 0 || strcmp(gv.SS_list[cp[i].id], "DEW_S24") == 0){
				cp[i].factor_norm = cp[i].factor*sum;
			}

			cp[i].ss_n_mol   = cp[i].ss_n * cp[i].factor_norm;
			cp[i].ss_n_wt 	 = cp[i].ss_n_mol * sum_wt;
			sum_mol_tot 	+= cp[i].ss_n_mol;
			sum_wt_tot 		+= cp[i].ss_n_wt;
			sum_mol_buffer 	+= cp[i].ss_n_mol;
			sum_wt_buffer 	+= cp[i].ss_n_wt;
		}
	}

	/* pure phases */
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix){

			sum 		= 0.0;
			for (int j = 0; j < gv.len_ox; j++){ sum += PP_ref_db[i].Comp[j]; }
			if (!(sum > 0.0)){
				sum = 0.0;
				for (int j = 0; j < gv.len_ox; j++){ if (PP_ref_db[i].Comp[j] > 0.0){ sum += PP_ref_db[i].Comp[j]; } }
			}

			n_at_ph 	= 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				n_at_ph += PP_ref_db[i].Comp[j]/sum * z_b.apo[j];
			}

			for (int j = 0; j < gv.len_ox; j++){
				PP_ref_db[i].Comp_mol[j] = PP_ref_db[i].Comp[j]/sum;
			}
			sum_wt  	= 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				PP_ref_db[i].Comp_wt[j] = PP_ref_db[i].Comp_mol[j] * z_b.masspo[j];
				sum_wt += PP_ref_db[i].Comp_wt[j];
			}	
			for (int j = 0; j < gv.len_ox; j++){
				PP_ref_db[i].Comp_wt[j] /= sum_wt;
			}	

			PP_ref_db[i].factor_norm = n_at_bulk/n_at_ph;

			gv.pp_n_mol[i]   = gv.pp_n[i] * PP_ref_db[i].factor_norm;
			gv.pp_n_wt[i] 	 = gv.pp_n_mol[i] * sum_wt;
			sum_mol_tot 	+= gv.pp_n_mol[i];
			sum_wt_tot 		+= gv.pp_n_wt[i];
			sum_mol_buffer 	+= gv.pp_n_mol[i];
			sum_wt_buffer 	+= gv.pp_n_wt[i];
		}
	}

	/* buffer phase (normalized separately, does not contribute to sum_mol_tot/sum_wt_tot) */
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 1){

			sum 		= 0.0;
			for (int j = 0; j < gv.len_ox; j++){ sum += PP_ref_db[i].Comp[j]; }
			if (!(sum > 0.0)){
				sum = 0.0;
				for (int j = 0; j < gv.len_ox; j++){ if (PP_ref_db[i].Comp[j] > 0.0){ sum += PP_ref_db[i].Comp[j]; } }
			}

			n_at_ph 	= 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				n_at_ph += PP_ref_db[i].Comp[j]/sum * z_b.apo[j];
			}

			for (int j = 0; j < gv.len_ox; j++){
				PP_ref_db[i].Comp_mol[j] = PP_ref_db[i].Comp[j]/sum;
			}
			sum_wt  	= 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				PP_ref_db[i].Comp_wt[j] = PP_ref_db[i].Comp_mol[j] * z_b.masspo[j];
				sum_wt += PP_ref_db[i].Comp_wt[j];
			}
			for (int j = 0; j < gv.len_ox; j++){
				PP_ref_db[i].Comp_wt[j] /= sum_wt;
			}

			PP_ref_db[i].factor_norm = n_at_bulk/n_at_ph;

			gv.pp_n_mol[i]   = gv.pp_n[i] * PP_ref_db[i].factor_norm;
			gv.pp_n_wt[i] 	 = gv.pp_n_mol[i] * sum_wt;
			sum_mol_buffer 	+= gv.pp_n_mol[i];
			sum_wt_buffer 	+= gv.pp_n_wt[i];
		}
	}


	// for (int i = 0; i < gv.len_ox; i++){
	// 	z_b.bulk_rock[i] = 0.0;
	// }

	/* normalize mol fractions */
	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			cp[i].ss_n_mol   /= sum_mol_tot;
			cp[i].ss_n_wt    /= sum_wt_tot;

			// for (int j = 0; j < gv.len_ox; j++){
			// 	z_b.bulk_rock[j] += cp[i].ss_comp_mol[j] * cp[i].ss_n_mol;
			// }
		}
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix){
			gv.pp_n_mol[i]   /= sum_mol_tot;
			gv.pp_n_wt[i]    /= sum_wt_tot;

			// for (int j = 0; j < gv.len_ox; j++){
			// 	z_b.bulk_rock[j] += PP_ref_db[i].Comp_mol[j] * gv.pp_n_mol[i];
			// }
		}
	}
	/* normalize buffer phase separately so it never affects, nor is affected by, sum_mol_tot/sum_wt_tot */
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 1 && sum_mol_buffer > 0.0){
			gv.pp_n_mol[i]   /= sum_mol_buffer;
			gv.pp_n_wt[i]    /= sum_wt_buffer;
		}
	}

	return gv;										
}

global_variable remove_zero_amount_phases(	global_variable 	 gv,
											bulk_info 	 		 z_b,
											PP_ref  			*PP_ref_db,
											SS_ref  			*SS_ref_db,
											csd_phase_set  		*cp					){

	const double tol = 1e-10;
	int    n_keep    = 0;
	int    n_removed = 0;

	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1 && fabs(cp[i].ss_n_mol) >= tol){ n_keep += 1; }
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && (gv.pp_flags[i][4] == 1 || i >= gv.len_pp - gv.n_mu_fix || fabs(gv.pp_n_mol[i]) >= tol)){ n_keep += 1; }
	}
	if (n_keep == 0){
		return gv;
	}

	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1 && fabs(cp[i].ss_n_mol) < tol){
			cp[i].ss_flags[1] = 0;
			cp[i].ss_flags[2] = 1;
			cp[i].ss_n        = 0.0;
			cp[i].ss_n_mol    = 0.0;
			cp[i].ss_n_wt     = 0.0;
			gv.n_cp_phase    -= 1;
			gv.n_phase       -= 1;
			n_removed        += 1;
		}
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix && fabs(gv.pp_n_mol[i]) < tol){
			gv.pp_flags[i][1] = 0;
			gv.pp_flags[i][2] = 1;
			gv.pp_n[i]        = 0.0;
			gv.pp_n_mol[i]    = 0.0;
			gv.pp_n_wt[i]     = 0.0;
			gv.n_pp_phase    -= 1;
			gv.n_phase       -= 1;
			n_removed        += 1;
		}
	}

	if (n_removed > 0){
		gv = compute_phase_mol_fraction(	gv,
											z_b,
											PP_ref_db,
											SS_ref_db,
											cp				);
	}

	return gv;
}


double SS_G_zero_p_limit(			SS_ref 			*d					){
	double sum = 0.0;
	for (int j = 0; j < d->n_em; j++){
		if (d->p[j] == 0.0){ continue; }
		if (!isfinite(d->mu[j])){ return NAN; }
		sum += d->p[j]*d->mu[j];
	}
	return sum*d->factor;
}

static double pp_G(						global_variable 	 gv,
									bulk_info 	 		 z_b,
									int 				 i,
									double 				 P,
									double 				 T					){
	PP_ref PP_db = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox, z_b.id, z_b.bulk_rock, z_b.apo, P, T, gv.PP_list[i], "equilibrium");
	return PP_db.gbase;
}

static void pp_derivs(					global_variable 	 gv,
									bulk_info 	 		 z_b,
									int 				 i,
									int 				 sT,
									int 				 sP,
									double 				*d						){
	double eP = gv.gb_P_eps*sP;
	double eT = gv.gb_T_eps;
	double P  = z_b.P, T = z_b.T;
	double G[4], GT[3];
	for (int k = 0; k < 4; k++){ G[k] = pp_G(gv, z_b, i, P + k*eP, T); }
	for (int k = 0; k < 3; k++){
		if (sT == 0){ GT[k] = (pp_G(gv, z_b, i, P + k*eP, T + eT) - pp_G(gv, z_b, i, P + k*eP, T - eT))/(2.0*eT); }
		else{
			double h = eT*sT;
			GT[k] = (-3.0*(k == 0 ? G[0] : pp_G(gv, z_b, i, P + k*eP, T)) + 4.0*pp_G(gv, z_b, i, P + k*eP, T + h) - pp_G(gv, z_b, i, P + k*eP, T + 2.0*h))/(2.0*h);
		}
	}
	double G_TT;
	if (sT == 0){ G_TT = (pp_G(gv, z_b, i, P, T + eT) - 2.0*G[0] + pp_G(gv, z_b, i, P, T - eT))/(eT*eT); }
	else{
		double h = eT*sT;
		G_TT = (2.0*G[0] - 5.0*pp_G(gv, z_b, i, P, T + h) + 4.0*pp_G(gv, z_b, i, P, T + 2.0*h) - pp_G(gv, z_b, i, P, T + 3.0*h))/(h*h);
	}
	d[0] = (-3.0*G[0] + 4.0*G[1] - G[2])/(2.0*eP);
	d[1] = G_TT;
	d[2] = (-3.0*GT[0] + 4.0*GT[1] - GT[2])/(2.0*eP);
	d[3] = (2.0*G[0] - 5.0*G[1] + 4.0*G[2] - G[3])/(eP*eP);
}

static int phase_props_valid(		double 				 Cp,
									double 				 alpha,
									double 				 beta,
									double 				 K_T,
									double 				 K_S					){
	return (isfinite(Cp) && isfinite(alpha) && isfinite(beta) && isfinite(K_T) && isfinite(K_S)
			&& Cp > 0.0 && beta > 0.0 && K_T > 0.0 && K_S > 0.0);
}

static void phase_G_stencil(		global_variable 	 gv,
									PC_type 			 PC_obj,
									SS_ref 				*d,
									double 				*xeos,
									double 				*G					){

	int    n_em = d->n_em;
	int    n_w  = d->W_array != NULL ? d->n_w : 0;
	int    n_v  = d->v_array != NULL ? d->n_v : 0;
	double P0   = d->P;
	double T0   = d->T;
	double gb_save[n_em];
	double W_save[n_w > 0 ? n_w : 1];
	double v_save[n_v > 0 ? n_v : 1];

	for (int j = 0; j < n_em; j++){ gb_save[j] = d->gb_lvl[j]; }
	for (int j = 0; j < n_w;  j++){ W_save[j]  = d->W[j]; }
	for (int j = 0; j < n_v;  j++){ v_save[j]  = d->v[j]; }

	for (int k = 0; k < gv.n_Diff; k++){
		for (int j = 0; j < n_em; j++){ d->gb_lvl[j] = d->mu_array[k][j]; }
		for (int j = 0; j < n_w;  j++){ d->W[j]      = d->W_array[k][j]; }
		for (int j = 0; j < n_v;  j++){ d->v[j]      = d->v_array[k][j]; }
		d->P = P0 + gv.gb_P_eps*gv.pdev[0][k];
		d->T = T0 + gv.gb_T_eps*gv.pdev[1][k];
		G[k] = (*PC_obj)(d->n_xeos, xeos, d->dfx, d);
		if (!isfinite(G[k])){ G[k] = SS_G_zero_p_limit(d); }
	}

	for (int j = 0; j < n_em; j++){ d->gb_lvl[j] = gb_save[j]; }
	for (int j = 0; j < n_w;  j++){ d->W[j]      = W_save[j]; }
	for (int j = 0; j < n_v;  j++){ d->v[j]      = v_save[j]; }
	d->P = P0;
	d->T = T0;
	(*PC_obj)(d->n_xeos, xeos, d->dfx, d);
}

global_variable compute_density_volume_modulus(				int 				 EM_database,
															bulk_info 	 		 z_b,
															global_variable 	 gv,
															PP_ref  			*PP_ref_db,
															SS_ref  			*SS_ref_db,
															csd_phase_set  		*cp					){

							
	PP_ref PP_db;					
								
	double muC, muN, muE, muW, muNN, muNNN, muNE, muNW, G, muN0, muC0;
	
	double P 			  = z_b.P;					/** PC function uses the z_b structure this is why the Pressure is saved here */
	double T 			  = z_b.T;					/** PC function uses the z_b structure this is why the Pressure is saved here */
	double sum_volume     = 0.0;
	double sum_volume_sol = 0.0;
	double sum_solid_n_wt = 0.0;
	double dGdTPP, dGdTMP, dG2dT2, dGdP, dG2dP2, dG2dP2_N, dGdP_N;// dGdP_P0,
	double mut, mut_N;
	double phase_isoTbulkModulus_P1;

	double density[gv.len_ox];
	int not_only_liq = 0;
	int ss;

	PC_type PC_read[gv.len_ss];
	for (int k = 0; k < gv.len_ss; k++){ PC_read[k] = NULL; }
	if      (strcmp(gv.research_group, "tc") == 0){ TC_PC_init(PC_read, gv); }
	else if (strcmp(gv.research_group, "sb") == 0){ SB_PC_init(PC_read, gv); }
	else if (strcmp(gv.research_group, "gh") == 0){ GH_PC_init(PC_read, gv); }
	else if (strcmp(gv.research_group, "br") == 0){ BR_PC_init(PC_read, gv); }

	/** calculate mass, volume and densities */
	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){

			if (strcmp( cp[i].name, "liq") != 0
			 && strcmp( cp[i].name, "liq_W14") != 0 && strcmp( cp[i].name, "liq_G16") != 0 && strcmp( cp[i].name, "liq_G25w") != 0 && strcmp( cp[i].name, "liqmn_R27") != 0 && strcmp( cp[i].name, "liq_S26") != 0 && strcmp( cp[i].name, "liq_W24d") != 0){
				not_only_liq = 1;
			}

			ss = cp[i].id;	
			
			for (int k = 0; k < cp[i].n_xeos; k++) {
				SS_ref_db[ss].iguess[k] = cp[i].xeos[k];
			}
										
			/** calculate Molar Mass of solution phase */
			cp[i].mass = 0.0;
			for (int k = 0; k < gv.len_ox; k++){
				cp[i].mass	+= cp[i].ss_comp[k]*z_b.masspo[k];
			}

			/** calculate cp of solution phase */
			cp[i].phase_cp 	 		 = 0.0;
			cp[i].volume 	 		 = 0.0;
			cp[i].phase_expansivity	 = 0.0;
			cp[i].phase_compressibility = 0.0;
			cp[i].phase_bulkModulus  = 0.0;
			cp[i].phase_shearModulus = 0.0;
			cp[i].phase_entropy  	 = 0.0;
			cp[i].phase_enthalpy 	 = 0.0;
			cp[i].phase_isoTbulkModulus = 0.0;
			// cp[i].volume_P0 		 = 0.0;
			cp[i].thetaExp 			 = 0.0;
			phase_isoTbulkModulus_P1 = 0.0;

			for (int j = 0; j < cp[i].n_em; j++){ 
				if (SS_ref_db[ss].z_em[j] == 1.0){
					dG2dT2 					 = (SS_ref_db[ss].mu_array[0][j]-2.0*SS_ref_db[ss].mu_array[gv.n_Diff-1][j]+SS_ref_db[ss].mu_array[1][j])/(gv.gb_T_eps*gv.gb_T_eps);
					dG2dP2 					 = (SS_ref_db[ss].mu_array[4][j]-2.0*SS_ref_db[ss].mu_array[5][j]+SS_ref_db[ss].mu_array[gv.n_Diff-1][j])/(gv.gb_P_eps*gv.gb_P_eps);
					dG2dP2_N				 = (SS_ref_db[ss].mu_array[6][j]-2.0*SS_ref_db[ss].mu_array[4][j]+SS_ref_db[ss].mu_array[5][j])/(gv.gb_P_eps*gv.gb_P_eps);
					dGdTPP 					 = (SS_ref_db[ss].mu_array[2][j]-SS_ref_db[ss].mu_array[3][j])/(2.0*gv.gb_T_eps);
					dGdTMP 					 = (SS_ref_db[ss].mu_array[0][j]-SS_ref_db[ss].mu_array[1][j])/(2.0*gv.gb_T_eps);
					dGdP					 = (SS_ref_db[ss].mu_array[5][j]-SS_ref_db[ss].mu_array[gv.n_Diff-1][j])/(gv.gb_P_eps);
					dGdP_N 					 = (SS_ref_db[ss].mu_array[4][j]-SS_ref_db[ss].mu_array[5][j])/(gv.gb_P_eps);
					// dGdP_P0 				 = (SS_ref_db[ss].mu_array[8][j]-SS_ref_db[ss].mu_array[9][j])/(gv.gb_P_eps);

					/* volume 			*/
					cp[i].volume    		+= (dGdP)*cp[i].p_em[j];

					/* volume 			*/
					// cp[i].volume_P0    		+= (dGdP_P0)*cp[i].p_em[j];

					/* entropy   		*/
					cp[i].phase_entropy 	+= -(dGdTMP)*cp[i].p_em[j]*cp[i].factor;

					/* Bulk modulus - Expansivity - Heat capacity */
					if ( strcmp(gv.research_group, "sb") 	== 0 ){
						cp[i].phase_expansivity += SS_ref_db[ss].ElExpansivity[j] 	* cp[i].p_em[j];
						cp[i].phase_bulkModulus += SS_ref_db[ss].ElBulkMod[j] 		* cp[i].p_em[j];
						cp[i].phase_cp    		+= SS_ref_db[ss].ElCp[j]*cp[i].p_em[j];
					}
					else{
						/* Some endmembers (e.g. DEW's H+/H2 reference species,
						   whose standard-state G is pinned to exactly 0 at every P,T
						   by convention - see G_DEW_function) have every P,T finite
						   difference here identically zero. Cp's formula is a plain
						   multiplication (0*anything=0, safe), but expansivity/
						   bulkModulus/compressibility/isoTbulkModulus all divide by
						   dGdP/dG2dT2/dG2dP2, hitting inf*0 or 0/0 (both NaN) instead
						   of the physically correct answer: a P,T-invariant reference
						   species has no volumetric/thermal elastic information of its
						   own, so its contribution to these phase-averaged properties
						   should be 0, not NaN (which would otherwise poison the whole
						   phase's reported property via NaN propagation through the sum). */
						if (dGdP != 0.0){
							cp[i].phase_expansivity += ((dGdTPP-dGdTMP)/(gv.gb_P_eps))/dGdP*cp[i].p_em[j];
							cp[i].phase_compressibility += -dG2dP2/dGdP*cp[i].p_em[j];
						}
						if (dG2dT2 != 0.0){
							cp[i].phase_bulkModulus += -dGdP/( dG2dP2 - pow(((dGdTPP-dGdTMP)/(gv.gb_P_eps)),2.0)/dG2dT2 ) * cp[i].p_em[j];
						}
						else if (dG2dP2 != 0.0){
							cp[i].phase_bulkModulus += -dGdP/dG2dP2 * cp[i].p_em[j];
						}
						cp[i].phase_cp    		+= -T*(dG2dT2)*cp[i].p_em[j];
					}


					/* iso bulk modulus	*/
					if (dG2dP2 != 0.0){
						cp[i].phase_isoTbulkModulus += -dGdP/( dG2dP2 ) 	* cp[i].p_em[j];
					}
					if (dG2dP2_N != 0.0){
						phase_isoTbulkModulus_P1	+= -dGdP_N/( dG2dP2_N ) * cp[i].p_em[j];
					}
							
					/* shear modulus	*/
					cp[i].phase_shearModulus += SS_ref_db[ss].ElShearMod[j] * cp[i].p_em[j];
				}
			}	

			int    is_dew 	= (strcmp(gv.SS_list[ss], "DEW") == 0 || strcmp(gv.SS_list[ss], "DEW_S24") == 0);
			double em_prop[8] = {	cp[i].volume, cp[i].phase_entropy, cp[i].phase_cp, cp[i].phase_expansivity,
									cp[i].phase_compressibility, cp[i].phase_isoTbulkModulus, cp[i].phase_bulkModulus, phase_isoTbulkModulus_P1 };

			if (is_dew){
				int jw = -1;
				for (int j = 0; j < cp[i].n_em && SS_ref_db[ss].EM_list != NULL; j++){
					if (strcmp(SS_ref_db[ss].EM_list[j], "H2O") == 0){ jw = j; break; }
				}
				if (jw >= 0){
					double **mu = SS_ref_db[ss].mu_array;
					int    c 	= gv.n_Diff - 1;
					double eT 	= gv.gb_T_eps;
					double eP 	= gv.gb_P_eps;
					double W_P 	= (-3.0*mu[c][jw] + 4.0*mu[5][jw] - mu[4][jw])/(2.0*eP);
					double W_PP = (2.0*mu[c][jw] - 5.0*mu[5][jw] + 4.0*mu[4][jw] - mu[6][jw])/(eP*eP);
					double W_TT = (mu[0][jw] - 2.0*mu[c][jw] + mu[1][jw])/(eT*eT);
					double W_TP = (-3.0*(mu[0][jw] - mu[1][jw]) + 4.0*(mu[2][jw] - mu[3][jw]) - (mu[7][jw] - mu[8][jw]))/(4.0*eT*eP);
					double W_PN = (mu[4][jw] - mu[c][jw])/(2.0*eP);
					double W_PPN= (mu[4][jw] - 2.0*mu[5][jw] + mu[c][jw])/(eP*eP);
					cp[i].phase_expansivity 	= W_TP/W_P;
					cp[i].phase_compressibility = -W_PP/W_P;
					cp[i].phase_isoTbulkModulus = -W_P/W_PP;
					cp[i].phase_bulkModulus 	= -W_P/(W_PP - W_TP*W_TP/W_TT);
					phase_isoTbulkModulus_P1 	= -W_PN/W_PPN;
					if (!(isfinite(cp[i].phase_cp) && cp[i].phase_cp > 0.0)){
						double n_ox_w = 0.0;
						for (int j = 0; j < gv.len_ox; j++){ n_ox_w += cp[i].ss_comp[j]; }
						cp[i].phase_cp 			= -T*W_TT*n_ox_w;
					}
				}
			}

			if (PC_read[ss] != NULL && strcmp(gv.SS_list[ss], "DEW") != 0 && strcmp(gv.SS_list[ss], "DEW_S24") != 0){
				double Gs[gv.n_Diff];
				double eT 	= gv.gb_T_eps;
				double eP 	= gv.gb_P_eps;
				double f 	= cp[i].factor;
				phase_G_stencil(gv, PC_read[ss], &SS_ref_db[ss], cp[i].xeos, Gs);
				int    c 	= gv.n_Diff - 1;
				double G_P 	= (-3.0*Gs[c] + 4.0*Gs[5] - Gs[4])/(2.0*eP)/f;
				double G_PP = (2.0*Gs[c] - 5.0*Gs[5] + 4.0*Gs[4] - Gs[6])/(eP*eP)/f;
				double G_T 	= (Gs[0] - Gs[1])/(2.0*eT)/f;
				double G_TT = (Gs[0] - 2.0*Gs[c] + Gs[1])/(eT*eT)/f;
				double G_TP = ((Gs[2] - Gs[3]) - (Gs[0] - Gs[1]))/(2.0*eT*eP)/f;
				if (gv.n_Diff >= 10){
					G_TP 	= (-3.0*(Gs[0] - Gs[1]) + 4.0*(Gs[2] - Gs[3]) - (Gs[7] - Gs[8]))/(4.0*eT*eP)/f;
				}
				double G_PN = (Gs[4] - Gs[c])/(2.0*eP)/f;
				double G_PPN= (Gs[4] - 2.0*Gs[5] + Gs[c])/(eP*eP)/f;

				if (strcmp(gv.research_group, "sb") == 0){
					SS_ref *d 	= &SS_ref_db[ss];
					double Cp 	= 0.0, dVdT = 0.0, dVdP = 0.0;
					int    ok 	= 1;
					for (int j = 0; j < cp[i].n_em; j++){
						if (d->z_em[j] != 1.0){ continue; }
						double Vj = (-3.0*d->mu_array[gv.n_Diff-1][j] + 4.0*d->mu_array[5][j] - d->mu_array[4][j])/(2.0*eP);
						double Kj = d->ElBulkMod[j];
						double aj = d->ElExpansivity[j];
						if (!(Kj > 0.0) || !(Vj > 0.0)){ ok = 0; break; }
						Cp 	 += cp[i].p_em[j]*(d->ElCp[j] + aj*aj*Kj*Vj*T);
						dVdT += cp[i].p_em[j]*aj*Vj;
						dVdP -= cp[i].p_em[j]*Vj/Kj;
					}
					if (ok){
						G_TT = -Cp/T;
						G_TP = dVdT;
						G_PP = dVdP;
						G_PN = G_P;
						G_PPN = G_PP;
					}
				}

				cp[i].volume 				= G_P;
				cp[i].phase_entropy 		= -G_T*f;
				cp[i].phase_cp 				= -T*G_TT;
				cp[i].phase_expansivity 	= G_TP/G_P;
				cp[i].phase_compressibility = -G_PP/G_P;
				cp[i].phase_isoTbulkModulus = -G_P/G_PP;
				cp[i].phase_bulkModulus 	= -G_P/(G_PP - G_TP*G_TP/G_TT);
				phase_isoTbulkModulus_P1 	= -G_PN/G_PPN;

				if (!(isfinite(cp[i].volume) && cp[i].volume > 0.0 && isfinite(cp[i].phase_entropy))){
					cp[i].volume 				= em_prop[0];
					cp[i].phase_entropy 		= em_prop[1];
				}
				if (!phase_props_valid(cp[i].phase_cp, cp[i].phase_expansivity, cp[i].phase_compressibility, cp[i].phase_isoTbulkModulus, cp[i].phase_bulkModulus)){
					cp[i].phase_cp 				= em_prop[2];
					cp[i].phase_expansivity 	= em_prop[3];
					cp[i].phase_compressibility = em_prop[4];
					cp[i].phase_isoTbulkModulus = em_prop[5];
					cp[i].phase_bulkModulus 	= em_prop[6];
					phase_isoTbulkModulus_P1 	= em_prop[7];
				}
			}
			if (!phase_props_valid(cp[i].phase_cp, cp[i].phase_expansivity, cp[i].phase_compressibility, cp[i].phase_isoTbulkModulus, cp[i].phase_bulkModulus)){
				cp[i].phase_expansivity 	= NAN;
				cp[i].phase_compressibility = NAN;
				cp[i].phase_isoTbulkModulus = NAN;
				cp[i].phase_bulkModulus 	= NAN;
			}

			double n_ox = 0.0;
			G = 0.0;
			for (int j = 0; j < gv.len_ox; j++){
				n_ox += cp[i].ss_comp[j];
				G    += cp[i].ss_comp[j]*gv.gam_tot[j];
			}
			cp[i].phase_entropy /= cp[i].factor*n_ox;

			/* enthalpy   		*/
			cp[i].phase_enthalpy = cp[i].phase_entropy*T + G/n_ox;
	
			/** calculate density from volume */
			cp[i].phase_density  = (cp[i].mass*1000.0)/(cp[i].volume*10.0);

			mut 				 = (3.0*cp[i].phase_isoTbulkModulus - 6.0*cp[i].phase_isoTbulkModulus*gv.poisson_ratio) / (2. + 2.0*gv.poisson_ratio)/10.0;
			mut_N 				 = (3.0*phase_isoTbulkModulus_P1 	- 6.0*phase_isoTbulkModulus_P1*gv.poisson_ratio) 	/ (2. + 2.0*gv.poisson_ratio)/10.0;

			cp[i].thetaExp 		 = (mut_N - mut)/gv.gb_P_eps - (cp[i].phase_bulkModulus*cp[i].phase_expansivity)/(cp[i].phase_cp*cp[i].phase_density);


			if (strcmp( cp[i].name, "liq") == 0
			 || strcmp( cp[i].name, "liq_W14") == 0 || strcmp( cp[i].name, "liq_G16") == 0 || strcmp( cp[i].name, "liq_G25w") == 0 || strcmp( cp[i].name, "liqmn_R27") == 0 || strcmp( cp[i].name, "liq_S26") == 0 || strcmp( cp[i].name, "liq_W24d") == 0){
				gv.melt_density   	= cp[i].phase_density;
				gv.melt_fraction  	= cp[i].ss_n_mol;
				gv.melt_bulkModulus = cp[i].phase_bulkModulus/10.0;
			}

			/** get sum of volume*fraction*factor to calculate vol% from mol% */
			// sum_volume += cp[i].volume*cp[i].ss_n_mol*cp[i].factor;
			sum_volume 		+= cp[i].ss_n_wt/cp[i].phase_density;

			if (strcmp( cp[i].name, "liq") != 0 && strcmp( cp[i].name, "fl") != 0 && strcmp( cp[i].name, "DEW") != 0
			 && strcmp( cp[i].name, "liq_W14") != 0 && strcmp( cp[i].name, "liq_G16") != 0 && strcmp( cp[i].name, "liq_G25w") != 0 && strcmp( cp[i].name, "liqmn_R27") != 0 && strcmp( cp[i].name, "liq_S26") != 0 && strcmp( cp[i].name, "liq_W24d") != 0
			 && strcmp( cp[i].name, "fl_G25") != 0 && strcmp( cp[i].name, "fl_EF21") != 0 && strcmp( cp[i].name, "fl_H03") != 0 && strcmp( cp[i].name, "DEW_S24") != 0){
				// sum_volume_sol 		+= cp[i].volume*cp[i].ss_n_mol*cp[i].factor;
				sum_volume_sol 		+=  cp[i].ss_n_wt/cp[i].phase_density;

				gv.solid_fraction 	+= cp[i].ss_n_mol;
			}

		}
	}

	for (int i = 0; i < gv.len_pp; i++){
		/* if pure phase is active or on hold (PP cannot be removed from consideration */
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix){

			/* calculate phase volume as V = dG/dP */
			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, 1., z_b.T, gv.PP_list[i], "equilibrium");
			muC0	 	 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, 1. + gv.gb_P_eps, z_b.T, gv.PP_list[i], "equilibrium");
			muN0 	 	 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T, gv.PP_list[i], "equilibrium");
			muC	 	 	 = PP_db.gbase;
			double eos_K = PP_db.phase_bulkModulus, eos_a = PP_db.phase_expansivity, eos_cv = PP_db.phase_cp;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P + gv.gb_P_eps, z_b.T, gv.PP_list[i], "equilibrium");
			muN 	 	 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P + gv.gb_P_eps*2.0, z_b.T, gv.PP_list[i], "equilibrium");
			muNN 	 	 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P + gv.gb_P_eps*3.0, z_b.T, gv.PP_list[i], "equilibrium");
			muNNN 	 	 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T + gv.gb_T_eps, gv.PP_list[i], "equilibrium");
			muE	 		 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T - gv.gb_T_eps, gv.PP_list[i], "equilibrium");			
			muW	 		 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P + gv.gb_P_eps, z_b.T + gv.gb_T_eps, gv.PP_list[i], "equilibrium");
			muNE	 	 = PP_db.gbase;

			PP_db    	 = G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P + gv.gb_P_eps, z_b.T - gv.gb_T_eps, gv.PP_list[i], "equilibrium");			
			muNW	 	 = PP_db.gbase;

			/* Calculate mass per pure phase */
			PP_ref_db[i].mass = 0.0;
			for (int j = 0; j< gv.len_ox; j++){
				PP_ref_db[i].mass += PP_ref_db[i].Comp[j]*z_b.masspo[j];
			}

			dG2dT2 		= (muE-2.0*muC+muW)		/(gv.gb_T_eps*gv.gb_T_eps);
			dG2dP2 		= (muNN-2.0*muN+muC)	/(gv.gb_P_eps*gv.gb_P_eps);
			dG2dP2_N	= (muNN-2.0*muN+muC)	/(gv.gb_P_eps*gv.gb_P_eps);
			dGdTPP 		= (muNE-muNW)			/(2.0*gv.gb_T_eps);
			PP_db    	= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P + 2.0*gv.gb_P_eps, z_b.T + gv.gb_T_eps, gv.PP_list[i], "equilibrium");
			double muNNE = PP_db.gbase;
			PP_db    	= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P + 2.0*gv.gb_P_eps, z_b.T - gv.gb_T_eps, gv.PP_list[i], "equilibrium");
			double muNNW = PP_db.gbase;
			double dGdTNN = (muNNE-muNNW)/(2.0*gv.gb_T_eps);
			dGdTMP 		= (muE-muW)				/(2.0*gv.gb_T_eps);
			dGdP		= (muN-muC)				/(gv.gb_P_eps);
			dGdP_N		= (muNN-muC)			/(2.0*gv.gb_P_eps);
			// dGdP_P0 	= (muN0-muC0)			/(gv.gb_P_eps);
			
			/* Calculate volume  per pure phase */
			PP_ref_db[i].volume  	   		= (-3.0*muC + 4.0*muN - muNN)/(2.0*gv.gb_P_eps); 

			/* Calculate volume  per pure phase */
			// PP_ref_db[i].volume_P0  	    = dGdP_P0; 
			
			/* Calculate density per pure phase */
			PP_ref_db[i].phase_density 		= (1000.0*PP_ref_db[i].mass)/(PP_ref_db[i].volume*10.0);
			

			/* entropy 		*/
			double n_ox_pp = 0.0;
			for (int j = 0; j < gv.len_ox; j++){ n_ox_pp += PP_ref_db[i].Comp[j]; }
			if (!(n_ox_pp > 0.0)){
				n_ox_pp = 0.0;
				for (int j = 0; j < gv.len_ox; j++){ if (PP_ref_db[i].Comp[j] > 0.0){ n_ox_pp += PP_ref_db[i].Comp[j]; } }
			}
			PP_ref_db[i].phase_entropy 		= -dGdTMP/n_ox_pp;
			dG2dP2 							= (2.0*muC - 5.0*muN + 4.0*muNN - muNNN)/(gv.gb_P_eps*gv.gb_P_eps);
			
			/* enthalpy   		*/
			PP_ref_db[i].phase_enthalpy 	= PP_ref_db[i].phase_entropy*T + PP_ref_db[i].gbase/n_ox_pp;
	
			/* bulk modulus	- expansivity - calculate cp of pure phase */
			double dG2dTdP = (-3.0*dGdTMP + 4.0*dGdTPP - dGdTNN)/(2.0*gv.gb_P_eps);
			if (strcmp(gv.research_group, "sb") == 0 && eos_K > 0.0 && PP_ref_db[i].volume > 0.0){
				double Vp 	= PP_ref_db[i].volume;
				double Cp 	= eos_cv + eos_a*eos_a*eos_K*Vp*T;
				dG2dT2 		= -Cp/T;
				dG2dTdP 	= eos_a*Vp;
				dG2dP2 		= -Vp/eos_K;
				dG2dP2_N 	= dG2dP2;
				dGdP_N 		= Vp;
			}
			if (strcmp(gv.research_group, "sb") != 0){
				double V0 	= PP_ref_db[i].volume;
				double Cc 	= -T*dG2dT2;
				double KSc 	= -V0/(dG2dP2 - dG2dTdP*dG2dTdP/dG2dT2);
				double KTc 	= -V0/dG2dP2;
				int    okc 	= phase_props_valid(Cc, dG2dTdP/V0, -dG2dP2/V0, KTc, KSc);
				int    st[4][2] = {{-1, 1}, {1, 1}, {-1, -1}, {1, -1}};
				double dd[4][4];
				int    okd[4];
				double KSlo = INFINITY, KShi = -INFINITY, Clo = INFINITY, Chi = -INFINITY;
				int    n_ok = 0;
				for (int c = 0; c < 4; c++){
					pp_derivs(gv, z_b, i, st[c][0], st[c][1], dd[c]);
					double Cd 	= -T*dd[c][1];
					double KSd 	= -dd[c][0]/(dd[c][3] - dd[c][2]*dd[c][2]/dd[c][1]);
					okd[c] 		= phase_props_valid(Cd, dd[c][2]/dd[c][0], -dd[c][3]/dd[c][0], -dd[c][0]/dd[c][3], KSd);
					if (okd[c]){
						n_ok += 1;
						KSlo = fmin(KSlo, KSd); KShi = fmax(KShi, KSd);
						Clo  = fmin(Clo, Cd);   Chi  = fmax(Chi, Cd);
					}
				}
				int inside = okc && (n_ok == 0 || (KSc >= 0.8*KSlo && KSc <= 1.25*KShi && Cc >= 0.8*Clo && Cc <= 1.25*Chi));
				if (!inside){
					for (int c = 0; c < 4; c++){
						if (!okd[c]){ continue; }
						dG2dT2 	= dd[c][1];
						dG2dTdP = dd[c][2];
						dG2dP2 	= dd[c][3];
						dG2dP2_N= dd[c][3];
						dGdP_N 	= V0;
						break;
					}
				}
			}
			PP_ref_db[i].phase_cp 			= -T*(dG2dT2);
			PP_ref_db[i].phase_expansivity 	= dG2dTdP/PP_ref_db[i].volume;
			PP_ref_db[i].phase_compressibility = -dG2dP2/PP_ref_db[i].volume;
			PP_ref_db[i].phase_bulkModulus	= -PP_ref_db[i].volume/( dG2dP2 - dG2dTdP*dG2dTdP/dG2dT2 );

			/* shear modulus	*/
			PP_ref_db[i].phase_isoTbulkModulus	= -PP_ref_db[i].volume/( dG2dP2  );
			phase_isoTbulkModulus_P1			= -dGdP_N/( dG2dP2_N  );
	
			mut 				 = (3.0*PP_ref_db[i].phase_isoTbulkModulus - 6.0*PP_ref_db[i].phase_isoTbulkModulus*gv.poisson_ratio) / (2. + 2.0*gv.poisson_ratio)/10.0;
			mut_N 				 = (3.0*phase_isoTbulkModulus_P1 	- 6.0*phase_isoTbulkModulus_P1*gv.poisson_ratio) 	/ (2. + 2.0*gv.poisson_ratio)/10.0;

			PP_ref_db[i].thetaExp= (mut_N - mut)/gv.gb_P_eps - (PP_ref_db[i].phase_bulkModulus*PP_ref_db[i].phase_expansivity)/(PP_ref_db[i].phase_cp*PP_ref_db[i].phase_density);

			/** get sum of volume*fraction*factor to calculate vol% from mol% */
			// sum_volume 			+= PP_ref_db[i].volume*gv.pp_n_mol[i]*PP_ref_db[i].factor;
			sum_volume 			+= gv.pp_n_wt[i]/PP_ref_db[i].phase_density;

			if (strcmp( gv.PP_list[i], "H2O") != 0 && strcmp( gv.PP_list[i], "O2") != 0){
				// sum_volume_sol 		+= PP_ref_db[i].volume*gv.pp_n_mol[i]*PP_ref_db[i].factor;
				sum_volume_sol 		+= gv.pp_n_wt[i]/PP_ref_db[i].phase_density;
				gv.solid_fraction 	+= gv.pp_n_mol[i];
			}
		}
	}




	/**
	 Elastic averaging following Perple_X convention:
	   gv.seismicScheme:      0 = VRH,  1 = HS
	   gv.seismicWeightFactor (w): positions between soft and stiff bound of the chosen scheme
	     VRH: (1-w)*Reuss + w*Voigt  — w=0.5 gives classic VRH
	     HS:  (1-w)*HS-   + w*HS+   — w=0.5 gives HS average
	 When a fluid phase is present, G_min = 0, so HS- shear bound = 0 (handled by IEEE 754).
	*/
	double w = gv.seismicWeightFactor;

	double s1 = 0.0; double b1 = 0.0;
	double s2 = 0.0; double b2 = 0.0;
	double s1S = 0.0; double b1S = 0.0;
	double s2S = 0.0; double b2S = 0.0;

	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			s1 +=  cp[i].ss_n_wt/cp[i].phase_density/sum_volume *  (cp[i].phase_shearModulus/10.0);
			s2 += (cp[i].ss_n_wt/cp[i].phase_density/sum_volume) / (cp[i].phase_shearModulus/10.0);
			b1 +=  cp[i].ss_n_wt/cp[i].phase_density/sum_volume *  (cp[i].phase_bulkModulus /10.0);
			b2 += (cp[i].ss_n_wt/cp[i].phase_density/sum_volume) / (cp[i].phase_bulkModulus /10.0);
			if (strcmp( cp[i].name, "liq") != 0 && strcmp( cp[i].name, "fl") != 0 && strcmp( cp[i].name, "DEW") != 0
			 && strcmp( cp[i].name, "liq_W14") != 0 && strcmp( cp[i].name, "liq_G16") != 0 && strcmp( cp[i].name, "liq_G25w") != 0 && strcmp( cp[i].name, "liqmn_R27") != 0 && strcmp( cp[i].name, "liq_S26") != 0 && strcmp( cp[i].name, "liq_W24d") != 0
			 && strcmp( cp[i].name, "fl_G25") != 0 && strcmp( cp[i].name, "fl_EF21") != 0 && strcmp( cp[i].name, "fl_H03") != 0 && strcmp( cp[i].name, "DEW_S24") != 0){
				s1S +=  cp[i].ss_n_wt/cp[i].phase_density/sum_volume_sol *  (cp[i].phase_shearModulus/10.0);
				s2S += (cp[i].ss_n_wt/cp[i].phase_density/sum_volume_sol) / (cp[i].phase_shearModulus/10.0);
				b1S +=  cp[i].ss_n_wt/cp[i].phase_density/sum_volume_sol *  (cp[i].phase_bulkModulus /10.0);
				b2S += (cp[i].ss_n_wt/cp[i].phase_density/sum_volume_sol) / (cp[i].phase_bulkModulus /10.0);
			}
		}
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1  && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix){
			s1 +=  gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume *  (PP_ref_db[i].phase_shearModulus/10.0);
			s2 += (gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume) / (PP_ref_db[i].phase_shearModulus/10.0);
			b1 +=  gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume *  (PP_ref_db[i].phase_bulkModulus /10.0);
			b2 += (gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume) / (PP_ref_db[i].phase_bulkModulus /10.0);
			if (strcmp( gv.PP_list[i], "H2O") != 0 && strcmp( gv.PP_list[i], "O2") != 0){
				s1S +=  gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume_sol *  (PP_ref_db[i].phase_shearModulus/10.0);
				s2S += (gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume_sol) / (PP_ref_db[i].phase_shearModulus/10.0);
				b1S +=  gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume_sol *  (PP_ref_db[i].phase_bulkModulus /10.0);
				b2S += (gv.pp_n_wt[i]/PP_ref_db[i].phase_density/sum_volume_sol) / (PP_ref_db[i].phase_bulkModulus /10.0);
			}
		}
	}

	/* VRH: (1-w)*Reuss + w*Voigt */
	double K_VRH_sys = (1.0-w)*(1.0/b2)  + w*b1;
	double G_VRH_sys = (1.0-w)*(1.0/s2)  + w*s1;
	double K_VRH_sol = (1.0-w)*(1.0/b2S) + w*b1S;
	double G_VRH_sol = (1.0-w)*(1.0/s2S) + w*s1S;

	/* Hashin-Shtrikman bounds: find K/G extremes across all phases */
	double K_max = 0.0, K_min = 1e30, G_max = 0.0, G_min = 1e30;
	double K_maxS = 0.0, K_minS = 1e30, G_maxS = 0.0, G_minS = 1e30;

	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			double Ki = cp[i].phase_bulkModulus  / 10.0;
			double Gi = cp[i].phase_shearModulus / 10.0;
			if (Ki > K_max) K_max = Ki;  if (Ki < K_min) K_min = Ki;
			if (Gi > G_max) G_max = Gi;  if (Gi < G_min) G_min = Gi;
			if (strcmp(cp[i].name, "liq") != 0 && strcmp(cp[i].name, "fl") != 0 && strcmp(cp[i].name, "DEW") != 0
			 && strcmp(cp[i].name, "liq_W14") != 0 && strcmp(cp[i].name, "liq_G16") != 0 && strcmp(cp[i].name, "liq_G25w") != 0 && strcmp( cp[i].name, "liqmn_R27") != 0 && strcmp(cp[i].name, "liq_S26") != 0 && strcmp(cp[i].name, "liq_W24d") != 0
			 && strcmp(cp[i].name, "fl_G25") != 0 && strcmp(cp[i].name, "fl_EF21") != 0 && strcmp(cp[i].name, "fl_H03") != 0 && strcmp(cp[i].name, "DEW_S24") != 0){
				if (Ki > K_maxS) K_maxS = Ki;  if (Ki < K_minS) K_minS = Ki;
				if (Gi > G_maxS) G_maxS = Gi;  if (Gi < G_minS) G_minS = Gi;
			}
		}
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix){
			double Ki = PP_ref_db[i].phase_bulkModulus  / 10.0;
			double Gi = PP_ref_db[i].phase_shearModulus / 10.0;
			if (Ki > K_max) K_max = Ki;  if (Ki < K_min) K_min = Ki;
			if (Gi > G_max) G_max = Gi;  if (Gi < G_min) G_min = Gi;
			if (strcmp(gv.PP_list[i], "H2O") != 0 && strcmp(gv.PP_list[i], "O2") != 0){
				if (Ki > K_maxS) K_maxS = Ki;  if (Ki < K_minS) K_minS = Ki;
				if (Gi > G_maxS) G_maxS = Gi;  if (Gi < G_minS) G_minS = Gi;
			}
		}
	}

	/* HS system bounds (fluid-safe: when G_min=0, zeta_m=0, 1/sHS_m->0 via IEEE 754) */
	double zeta_p  = (G_max > 0.0) ? G_max *(9.0*K_max  + 8.0*G_max )/(6.0*(K_max  + 2.0*G_max )) : 0.0;
	double zeta_m  = (G_min > 0.0) ? G_min *(9.0*K_min  + 8.0*G_min )/(6.0*(K_min  + 2.0*G_min )) : 0.0;
	double bHS_p = 0.0, bHS_m = 0.0, sHS_p = 0.0, sHS_m = 0.0;

	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			double fi = cp[i].ss_n_wt / cp[i].phase_density / sum_volume;
			double Ki = cp[i].phase_bulkModulus  / 10.0;
			double Gi = cp[i].phase_shearModulus / 10.0;
			bHS_p += fi / (Ki + 4.0/3.0*G_max);
			bHS_m += fi / (Ki + 4.0/3.0*G_min);
			sHS_p += fi / (Gi + zeta_p);
			sHS_m += fi / (Gi + zeta_m);
		}
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix){
			double fi = gv.pp_n_wt[i] / PP_ref_db[i].phase_density / sum_volume;
			double Ki = PP_ref_db[i].phase_bulkModulus  / 10.0;
			double Gi = PP_ref_db[i].phase_shearModulus / 10.0;
			bHS_p += fi / (Ki + 4.0/3.0*G_max);
			bHS_m += fi / (Ki + 4.0/3.0*G_min);
			sHS_p += fi / (Gi + zeta_p);
			sHS_m += fi / (Gi + zeta_m);
		}
	}

	/* HS: (1-w)*HS- + w*HS+ */
	double K_HS_sys = (1.0-w)*(1.0/bHS_m - 4.0/3.0*G_min) + w*(1.0/bHS_p - 4.0/3.0*G_max);
	double G_HS_sys = (1.0-w)*(1.0/sHS_m - zeta_m)         + w*(1.0/sHS_p - zeta_p);

	/* HS solid bounds */
	double K_HS_sol = K_VRH_sol, G_HS_sol = G_VRH_sol;
	if (sum_volume_sol > 0.0 && K_maxS > 0.0){
		double zeta_pS = (G_maxS > 0.0) ? G_maxS*(9.0*K_maxS + 8.0*G_maxS)/(6.0*(K_maxS + 2.0*G_maxS)) : 0.0;
		double zeta_mS = (G_minS > 0.0) ? G_minS*(9.0*K_minS + 8.0*G_minS)/(6.0*(K_minS + 2.0*G_minS)) : 0.0;
		double bHSS_p = 0.0, bHSS_m = 0.0, sHSS_p = 0.0, sHSS_m = 0.0;
		for (int i = 0; i < gv.len_cp; i++){
			if (cp[i].ss_flags[1] == 1 && strcmp(cp[i].name,"liq") != 0 && strcmp(cp[i].name,"fl") != 0
			 && strcmp(cp[i].name, "liq_W14") != 0 && strcmp(cp[i].name, "liq_G16") != 0 && strcmp(cp[i].name, "liq_G25w") != 0 && strcmp( cp[i].name, "liqmn_R27") != 0 && strcmp(cp[i].name, "liq_S26") != 0 && strcmp(cp[i].name, "liq_W24d") != 0
			 && strcmp(cp[i].name, "fl_G25") != 0 && strcmp(cp[i].name, "fl_EF21") != 0 && strcmp(cp[i].name, "fl_H03") != 0){
				double fi = cp[i].ss_n_wt / cp[i].phase_density / sum_volume_sol;
				double Ki = cp[i].phase_bulkModulus  / 10.0;
				double Gi = cp[i].phase_shearModulus / 10.0;
				bHSS_p += fi / (Ki + 4.0/3.0*G_maxS);
				bHSS_m += fi / (Ki + 4.0/3.0*G_minS);
				sHSS_p += fi / (Gi + zeta_pS);
				sHSS_m += fi / (Gi + zeta_mS);
			}
		}
		for (int i = 0; i < gv.len_pp; i++){
			if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix && strcmp(gv.PP_list[i],"H2O") != 0 && strcmp(gv.PP_list[i],"O2") != 0){
				double fi = gv.pp_n_wt[i] / PP_ref_db[i].phase_density / sum_volume_sol;
				double Ki = PP_ref_db[i].phase_bulkModulus  / 10.0;
				double Gi = PP_ref_db[i].phase_shearModulus / 10.0;
				bHSS_p += fi / (Ki + 4.0/3.0*G_maxS);
				bHSS_m += fi / (Ki + 4.0/3.0*G_minS);
				sHSS_p += fi / (Gi + zeta_pS);
				sHSS_m += fi / (Gi + zeta_mS);
			}
		}
		K_HS_sol = (1.0-w)*(1.0/bHSS_m - 4.0/3.0*G_minS) + w*(1.0/bHSS_p - 4.0/3.0*G_maxS);
		G_HS_sol = (1.0-w)*(1.0/sHSS_m - zeta_mS)         + w*(1.0/sHSS_p - zeta_pS);
	}

	/* select scheme */
	if (gv.seismicScheme == 0){
		gv.system_bulkModulus  = K_VRH_sys;
		gv.system_shearModulus = G_VRH_sys;
		gv.solid_bulkModulus   = K_VRH_sol;
		gv.solid_shearModulus  = G_VRH_sol;
	} else {
		gv.system_bulkModulus  = K_HS_sys;
		gv.system_shearModulus = G_HS_sys;
		gv.solid_bulkModulus   = K_HS_sol;
		gv.solid_shearModulus  = G_HS_sol;
	}

	/* calculate thermodynamic properties of the system */
	double V_sys = 0.0;
	gv.system_entropy 			= 0.0;
	gv.system_cp 				= 0.0;
	gv.system_expansivity 		= 0.0;
	gv.system_compressibility 	= 0.0;
	for (int i = 0; i < gv.len_cp; i++){
		if (cp[i].ss_flags[1] == 1){
			double n_ox_ss = 0.0;
			for (int j = 0; j < gv.len_ox; j++){ n_ox_ss += cp[i].ss_comp[j]; }
			double n_mol 	= cp[i].ss_n*cp[i].factor_norm;
			double V_i 		= cp[i].volume/n_ox_ss*n_mol*10.0;
			gv.system_entropy 	  	  += cp[i].phase_entropy*n_mol;
			gv.system_cp 	  	  	  += cp[i].phase_cp/n_ox_ss*n_mol;
			gv.system_expansivity 	  += cp[i].phase_expansivity*V_i;
			gv.system_compressibility += cp[i].phase_compressibility*V_i;
			V_sys 					  += V_i;
		}
	}
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 0 && i < gv.len_pp - gv.n_mu_fix){
			double n_ox_pp = 0.0;
			for (int j = 0; j < gv.len_ox; j++){ n_ox_pp += PP_ref_db[i].Comp[j]; }
			if (!(n_ox_pp > 0.0)){
				n_ox_pp = 0.0;
				for (int j = 0; j < gv.len_ox; j++){ if (PP_ref_db[i].Comp[j] > 0.0){ n_ox_pp += PP_ref_db[i].Comp[j]; } }
			}
			double n_mol 	= gv.pp_n[i]*PP_ref_db[i].factor_norm;
			double V_i 		= PP_ref_db[i].volume/n_ox_pp*n_mol*10.0;
			gv.system_entropy 	  	  += PP_ref_db[i].phase_entropy*n_mol;
			gv.system_cp 	  	  	  += PP_ref_db[i].phase_cp/n_ox_pp*n_mol;
			gv.system_expansivity 	  += PP_ref_db[i].phase_expansivity*V_i;
			gv.system_compressibility += PP_ref_db[i].phase_compressibility*V_i;
			V_sys 					  += V_i;
		}
	}
	if (V_sys > 0.0){
		gv.system_expansivity 	  /= V_sys;
		gv.system_compressibility /= V_sys;
	}

	/* calculate density from volume using harmonic mean: rho = 1 / sum(wt_frac/rho) */
	gv.system_density 		= 1.0 / sum_volume;
	gv.solid_density  		= 1.0 / sum_volume_sol;
	gv.system_volume 		= sum_volume;
	gv.system_volume_cm3mol = V_sys;
	G = 0.0;
	for (int j = 0; j < gv.len_ox; j++){
		G += z_b.bulk_rock[j]*gv.gam_tot[j];
	}
	gv.system_enthalpy = gv.system_entropy*T + G;

	gv.system_Vp 	= sqrt((gv.system_bulkModulus +4.0/3.0*gv.system_shearModulus)/(gv.system_density/1e3));
	gv.system_Vs 	= sqrt(gv.system_shearModulus/(gv.system_density/1e3));
	gv.solid_Vp 	= sqrt((gv.solid_bulkModulus +4.0/3.0*gv.solid_shearModulus)/(gv.solid_density/1e3));
	gv.solid_Vs 	= sqrt(gv.solid_shearModulus/(gv.solid_density/1e3));

	// gv.V_cor[0] 	= gv.solid_Vp;
	// gv.V_cor[1] 	= gv.solid_Vs;
	// if (gv.calc_seismic_cor == 1){
	// 	gv.solid_Vs 	= anelastic_correction( 0,
	// 											gv.solid_Vs,
	// 											z_b.P,
	// 											z_b.T 		);
	// 	gv.V_cor[0] 	= gv.solid_Vp;
	// 	gv.V_cor[1] 	= gv.solid_Vs;
	// 	gv = wave_melt_correction(  	gv,
	// 									z_b,
	// 									0.1				);
	// }

	return gv;
}


global_variable compute_activities(			int					 EM_database,
											global_variable 	 gv,
											PP_ref  			*PP_ref_db,
											bulk_info 			 z_b			){

	// if (strcmp(gv.research_group, "gh") == 0){
	// 	/* This function probes pure mineral endmembers (q/coe/st, per, fper,
	// 	   cor, ru, fa, mt...) that the Stage-A "gh" (Ghiorso/MELTS liquid-only)
	// 	   database does not have - none of gh's activity outputs are
	// 	   meaningful yet, and calling G_EM_function with those names would
	// 	   fail (they're not in gh's endmember hashtable). Skip until a
	// 	   broader gh database exists. */
	// 	return gv;
	// }

	PP_ref PP_db;

	/** calculate oxygen fugacity: mu_O2 = G0_O2 + RTlog(fO2) */
	/* get O2 Gibbs energy of reference */
	double G0_O = 0.0;
	for (int i = 0; i < gv.len_pp; i++){
		if	(strcmp( gv.PP_list[i], "O2") == 0){
			G0_O = PP_ref_db[i].gbase;//*PP_ref_db[i].factor;
			break;
		}
	}
	/* get chemical potential of Oxygen (index)*/
	int O_ix = -1;
	for (int i = 0; i < gv.len_ox; i++){
		if	(strcmp( gv.ox[i], "O") == 0){
			O_ix = i;
			break;
		}
	}
	int buffer_on = 0;
	for (int i = 0; i < gv.len_pp; i++){
		if (gv.pp_flags[i][1] == 1 && gv.pp_flags[i][4] == 1){ buffer_on = 1; break; }
	}
	int O_active = (O_ix != -1) && (z_b.bulk_rock[O_ix] > 0.0 || buffer_on || gv.n_mu_fix > 0);
	if (!O_active){
		gv.system_fO2      = NAN;
		gv.system_deltaQFM = NAN;
	}
	if (O_active){
		gv.system_fO2 = exp( (gv.gam_tot[O_ix]*2.0 - G0_O) / (z_b.R*z_b.T)) ;
		char qstr[4];
		char mtstr[4];
		if (strcmp(gv.research_group, "sb")==0){
			strcpy(qstr, "qtz");
			strcpy(mtstr, "mag");
		}
		else {
			strcpy(qstr, "q");
			strcpy(mtstr, "mt");
		}

		PP_ref q 	= G_EM_function(	gv.research_group, gv.EM_dataset, 
										gv.len_ox,
										z_b.id,
										z_b.bulk_rock, 
										z_b.apo, 
										z_b.P, 
										z_b.T, 
										qstr, 
										"equilibrium"				);

		PP_ref fa 	= G_EM_function(	gv.research_group, gv.EM_dataset, 
										gv.len_ox,
										z_b.id,
										z_b.bulk_rock, 
										z_b.apo, 
										z_b.P, 
										z_b.T, 
										"fa", 
										"equilibrium"				);

		PP_ref mt 	= G_EM_function(	gv.research_group, gv.EM_dataset, 
										gv.len_ox,
										z_b.id,
										z_b.bulk_rock, 
										z_b.apo, 
										z_b.P, 
										z_b.T, 
										mtstr, 
										"equilibrium"				);

		double gO_qfm   	=  -3.0 * fa.gbase + 3.0*q.gbase + 2.0*mt.gbase;
		if (strcmp(gv.research_group, "gh") == 0){
			gO_qfm 			=  G0_O + 0.0083143*z_b.T*log(10.0)*(-24441.9/z_b.T + 0.110*(z_b.P*1000.0-1.0)/z_b.T + 8.290);
		}
		gv.system_deltaQFM 	= exp( (gv.gam_tot[O_ix]*2.0 - gO_qfm) / (z_b.R*z_b.T));

		// double  QFM  =  42.14743 - 27792.8/z_b.T + 104.59*z_b.P/z_b.T - 4.7113*log(z_b.T) + 0.00180*z_b.T;
		// printf("fO2_Dqfm_an %g\n", log10(gv.system_fO2)-QFM);

	}
	else {
		if (gv.verbose == 1){
			printf(" INFO: no fO2 -> O oxide not part of the database\n");
		}
	}

	/* compute activities for pure component phases */
	/* get chemical potential of pure components (index)*/
	int H2O_ix 		= -1;
	int TiO2_ix 	= -1;
	int SiO2_ix 	= -1;
	int Al2O3_ix 	= -1;
	int MgO_ix 		= -1;
	int FeO_ix 		= -1;
	int Fe_ix 		= -1;
	for (int i = 0; i < gv.len_ox; i++){
		if	(strcmp( gv.ox[i], "H2O") 	   == 0 && z_b.bulk_rock[i] > 0.0){
			H2O_ix = i;
		}
		else if(strcmp( gv.ox[i], "TiO2")  == 0 && z_b.bulk_rock[i] > 0.0){
			TiO2_ix = i;
		}
		else if(strcmp( gv.ox[i], "SiO2")  == 0 && z_b.bulk_rock[i] > 0.0){
			SiO2_ix = i;
		}
		else if(strcmp( gv.ox[i], "Al2O3") == 0 && z_b.bulk_rock[i] > 0.0){
			Al2O3_ix = i;
		}
		else if(strcmp( gv.ox[i], "FeO")  == 0 && z_b.bulk_rock[i] > 0.0){
			FeO_ix = i;
		}
		else if(strcmp( gv.ox[i], "MgO") == 0 && z_b.bulk_rock[i] > 0.0){
			MgO_ix = i;
		}
		else if(strcmp( gv.ox[i], "Fe") == 0 && z_b.bulk_rock[i] > 0.0){
			Fe_ix = i;
		}
	}

	/* if we can compute the activity of MgO (if Gamma MgO exists i.e., if the MgO is taken into account) */
	if (MgO_ix != -1){
		double G0_per = 0.0;
		if (strcmp(gv.research_group, "tc") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "per", "equilibrium");
		}
		else if (strcmp(gv.research_group, "sb") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "pe", "equilibrium");
			G0_per 			= PP_db.gbase;//*PP_db.factor;
			if (gv.EM_database == 1 || gv.EM_database == 2){
				G0_per /= 4.0;
			}
		}
		gv.system_aMgO = exp( (gv.gam_tot[MgO_ix] - G0_per) / (z_b.R*z_b.T));
	}

	/* if we can compute the activity of FeO (if Gamma FeO exists i.e., if the FeO is taken into account) */
	if (FeO_ix != -1){
		double G0_fper  = 0.0;
		if (strcmp(gv.research_group, "tc") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "fper", "equilibrium");
		}
		else if (strcmp(gv.research_group, "sb") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "wu", "equilibrium");
			G0_fper 		= PP_db.gbase;//*PP_db.factor;
			if (gv.EM_database == 1 || gv.EM_database == 2){
				G0_fper /= 4.0;
			}
		}
		G0_fper  		= PP_db.gbase;//*PP_db.factor;
		gv.system_aFeO  = exp( (gv.gam_tot[FeO_ix] - G0_fper) / (z_b.R*z_b.T));
	}

	if (Fe_ix != -1 && O_ix != -1){
		double G0_fper  = 0.0;
		if (strcmp(gv.research_group, "sb") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "wu", "equilibrium");
			G0_fper 		= PP_db.gbase;//*PP_db.factor;
			if (gv.EM_database == 2){
				G0_fper /= 4.0;
			}
		}
		gv.system_aFeO  = exp( ( (gv.gam_tot[Fe_ix] + gv.gam_tot[O_ix]) - G0_fper) / (z_b.R*z_b.T));
	}


	/* if we can compute the activity of Al2O3 (if Gamma Al2O3 exists i.e., if the Al2O3 is taken into account) */
	if (Al2O3_ix != -1){
		double G0_cor = 0.0;
		if (strcmp(gv.research_group, "tc") 	== 0 ){
		PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "cor", "equilibrium");
		}
		else if (strcmp(gv.research_group, "sb") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "co", "equilibrium");
		}
		G0_cor  		= PP_db.gbase;//*PP_db.factor;
		gv.system_aAl2O3 = exp( (gv.gam_tot[Al2O3_ix] - G0_cor) / (z_b.R*z_b.T));
	}

	/* if we can compute the activity of TiO2 (if Gamma TiO2 exists i.e., if the TiO2 is taken into account) */
	if (TiO2_ix != -1){
		double G0_ru = 0.0;
		PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "ru", "equilibrium");
		G0_ru  			= PP_db.gbase;//*PP_db.factor;
		gv.system_aTiO2 = exp( (gv.gam_tot[TiO2_ix] - G0_ru) / (z_b.R*z_b.T));
	}

	/* if we can compute the activity of H2O (if Gamma H2O exists i.e., if the H2O is taken into account) */
	if (H2O_ix != -1){
		double G0_H2O = 0.0;
		PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "H2O", "equilibrium");
		G0_H2O  		= PP_db.gbase;//*PP_db.factor;
		gv.system_aH2O  = exp( (gv.gam_tot[H2O_ix] - G0_H2O) / (z_b.R*z_b.T));
	}

	/* if we can compute the activity of H2O (if Gamma H2O exists i.e., if the H2O is taken into account) */
	if (SiO2_ix != -1){
		double G0_q 	= 0.0;
		double G0_coe 	= 0.0;
		double G0_st 	= 0.0;

		if (strcmp(gv.research_group, "tc") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "q", "equilibrium");
			G0_q  			= PP_db.gbase;//*PP_db.factor;
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "coe", "equilibrium");
			G0_coe  		= PP_db.gbase;//*PP_db.factor;
		}
		else if (strcmp(gv.research_group, "sb") 	== 0 ){
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "qtz", "equilibrium");
			G0_q  			= PP_db.gbase;//*PP_db.factor;
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "coe", "equilibrium");
			G0_coe  		= PP_db.gbase;//*PP_db.factor;
			PP_db  			= G_EM_function(gv.research_group, gv.EM_dataset, gv.len_ox,z_b.id,z_b.bulk_rock, z_b.apo, z_b.P, z_b.T , "st", "equilibrium");
			G0_st  			= PP_db.gbase;//*PP_db.factor;
		}
		double G0_SiO2 	= G0_q;
		if (G0_coe < G0_SiO2){
			G0_SiO2 = G0_coe;
			if (G0_st < G0_coe){
				G0_SiO2 = G0_st;
			}
		}
		gv.system_aSiO2 = exp( (gv.gam_tot[SiO2_ix] - G0_SiO2) / (z_b.R*z_b.T));
	}

	return gv;
}

