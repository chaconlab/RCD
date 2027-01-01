// The PD2 bump filter moved out of main(); see include/bump_filter.h.
#include "bump_filter.h"

#include "libga/include/rcd_stuff.h"	// Macromolecule, Conditions, pd2.h (pd2_type, pd2_res, resindex, pd2_extrabump)
#include "rcd_globals.h"				// output_debug

void BumpFilter::prepare(Macromolecule *protein, int sel_Ch, int start, int end, int pid)
{
	Conditions *myconds = new Conditions();
	Condition *condWithAnchors= new Condition(-1,-1,-1,-1,sel_Ch,sel_Ch,start+1,end-1,-1,-1);
	myconds->add(condWithAnchors);
	Macromolecule *noloop=protein->select_cpy(myconds, false);  // full coordinates with anchors (except mobile loop)
	Macromolecule *pocket = noloop; // Pocket and anchors (whole protein)

	Conditions *myconds2= new Conditions();
	Condition *mycond2= new Condition(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1);
	mycond2->add(" N  ");
	mycond2->add(" CA ");
	mycond2->add(" C  ");
	mycond2->add(" O  ");
	mycond2->add(" CB ");
	myconds2->add(mycond2);

	Macromolecule *pocket2 = pocket->select_cpy(myconds2); // N, CA, C, O, CB selection
	if(pid==0 && output_debug)
		pocket2->writePDB("pocket2.pdb");
	npocket = pocket2->get_num_atoms();

	pd2_type(pocket2, &boxtype); // Creates array of atomic types (N,CA,etc...) for the loop pocket
	if(pid==0 && output_debug)
	{
		for(int i=0; i<pocket2->get_num_atoms(); i++)
			fprintf(stderr,"%d ",boxtype[i]);
		fprintf(stderr,"\n");
	}
	pd2_res(pocket2, &boxres); // Creates array with the residue index of the loop pocket
	if(pid==0 && output_debug)
	{
		for(int i=0; i<pocket2->get_num_atoms(); i++)
			fprintf(stderr,"%3d ",boxres[i]);
		fprintf(stderr,"\n");
	}

	pocket2->coordMatrix(&boxcoord); // Get coordinates

	loopindex = 1 + resindex(noloop, start); // index of the first moving residue of the loop (in iterator numeration scheme)
	if(pid==0 && output_debug)
		fprintf(stderr,"Residue number %d corresponds to %d \n",start+1,loopindex);

	delete pocket2;
}

double BumpFilter::extra_bump(double **co, double **pco, int nloop, int cg, int *residuemarker)
{
	return pd2_extrabump(boxcoord, boxtype, boxres, npocket, co, pco, nloop, loopindex, cg, residuemarker);
}
