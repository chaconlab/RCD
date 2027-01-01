// The PD2 bump-filter data main() builds once per PDB and then reads on every energy
// evaluation.  Moved out of main(); see bump_filter.cpp.
#ifndef RCD_BUMP_FILTER_H
#define RCD_BUMP_FILTER_H

#include <cstddef>	// NULL

class Macromolecule;

// The pocket is the protein with the mobile loop removed but the anchors kept.  Its
// coordinates, atomic types and residue indices are three parallel per-atom arrays,
// and they never travel alone: all three call sites of pd2_extrabump passed them
// together with the atom count and the index of the first moving residue.  Holding
// them here is what turns those five arguments into the receiver.
//
// Every member is only meaningful after prepare() has run, which main() guards with
// the --bump_filter option exactly as it did before.
class BumpFilter
{
public:
	BumpFilter(): boxcoord(NULL), boxtype(NULL), boxres(NULL), npocket(0), loopindex(-1) {}

	// Select the pocket, write pocket2.pdb when debugging, and fill the arrays.
	// The Macromolecule and Condition objects it allocates are deliberately left
	// allocated, because that is what the code in main() did. See ISSUES.md.
	void prepare(Macromolecule *protein, int sel_Ch, int start, int end, int pid);

	// The extra-bump (loop against pocket) term for one candidate conformation.
	// `co`/`pco` are the conformation and its pseudo-orientation, `nloop` the number
	// of loop atoms, `cg` the coarse-graining mode, `residuemarker` the per-atom
	// residue table.  Everything else is the pocket.
	double extra_bump(double **co, double **pco, int nloop, int cg, int *residuemarker);

private:
	float *boxcoord;	// pocket coordinates as a flat matrix
	char *boxtype;		// atomic type (N, CA, C, O, CB) per pocket atom
	int *boxres;		// residue index per pocket atom
	int npocket;		// number of pocket atoms
	int loopindex;		// first moving loop residue, in the pocket's numeration
};

#endif
