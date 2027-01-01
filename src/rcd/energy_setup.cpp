// Energy model loading moved out of main(); see include/energy_setup.h.
#include "energy_setup.h"

double ****load_icosa(const char *file, double icosVertices[NVERT][3])
{
	// Initialize icosahedron data
	init_icos(icosVertices); // Load an icosaedron of size = 1.0

	//	Allocate dynamic array of dimensions: loco[NAAS][NAAS][NDIS][NTRI]
	double ****loco = (double ****) malloc( sizeof(double ***) * NAASloco );
	for(int i=0; i<NAASloco; i++)
	{
		loco[i] = (double ***) malloc( sizeof(double **) * NAASloco );
		for(int j=0; j<NAASloco; j++)
		{
			loco[i][j] = (double **) malloc( sizeof(double *) * NDIS );
			for(int k=0; k<NDIS; k++)
				loco[i][j][k] = (double *) malloc( sizeof(double) * NTRI );
		}
	}
	read_loco(loco, (char *) file); // Load loco energy
	return loco;
}

korp *load_korp(const char *file, float bonding_factor)
{
	korp *korpmap = readKORP((char *) file); // Wrapper to read a whole KORP energy map (3/4/6D)

	// Overwrite map's bonding_factor with user-defined bonding_factor if parser's bonding_factor has been provided
	if(bonding_factor >= 0.0)
	{
		fprintf(stderr,"rcd> Overwrite map's bonding_factor (%f) with user's: %f\n",korpmap->bonding_factor,bonding_factor);
		korpmap->bonding_factor = bonding_factor; // Use parser's bonding_factor
	}
	return korpmap;
}
