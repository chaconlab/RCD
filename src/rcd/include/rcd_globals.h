// rcd program globals formerly defined at file scope in rcd.cpp.
// Definitions, with their initial values, are in src/rcd/rcd_globals.cpp.
// rg, unitsx..z, limitx..z, stepy and stepz are declared in libga/include/rcd_stuff.h
// (libga uses them); rcd_globals.cpp defines them.
#ifndef RCD_GLOBALS_H
#define RCD_GLOBALS_H

#include "libga/include/rcd_stuff.h"

#define LENGTH_LINE 500
#define LENGTH_SEQ 100
#define LENGTH_FILE 100

extern int counter;
extern char ramafile[LENGTH_LINE]; // Input MAP file
extern char h3file[LENGTH_LINE]; // Input MAP file

extern char file_energy[LENGTH_LINE]; // Input Energy file (ICOSA or KORP)
extern char file_pdb[LENGTH_LINE]; // Input PDB file
extern char file_name[LENGTH_LINE]; // dummy text
extern bool load_ramap; // = true, Loads Ramachandran maps (Dunbrack), sequences, and related stuff...
extern float rama_thr;     // rama cutoff not anchors or interkink
extern float rama_thrA;     // rama cutoff anchors
extern float rama_thrK;     // rama cutoff kink residues

extern float kink_mergeA;
extern float kink_merge;
extern float nokink_merge;

extern float postcheck;
extern int size2D; // 2D PDF side length
extern float step; // increment --> Depends on Dunbrack PDFs data set
extern float *****pdfs; // Pointer to pointer array
extern float *acc;
extern int cen,sid,lef,rig;
extern float constant;
extern float ratio; // Ratio to verify the Dunbrack inside checking. Reinitialize in each PDB.
extern float native_energy; // Native loop energy (Dunbrack-derived energy)
extern float native_loco; // Native loop energy (LOCO-ICOS)
extern bool opt_condition;
extern int ramachandran_inside_aux;
extern int ramachandran_check_aux;
extern bool changed_thr;
extern bool output_debug;
extern bool output_dihedrals; // Output dihedral angles for PyRosetta...
extern bool bench_rmsd; // true= Considers non-native workflow but just using native-coordinates for rmsd benchmarking
extern bool mutate; // true= Uses input file sequence
extern bool self_clash;
extern bool flat_switch; // true= Uses a flat distribution [-1:1] for random number generator ("normRand")
extern bool exact_rama; // Enables/Disables exact Ramachandran maps instead of a binarized version
extern bool save_closed; // true= save all Closed loops
extern bool save_initial; // true= save all Initial loops
extern bool inside_rand; // Random Phi or Psi selection (according to given PDF distribution) after non-allowed Rama in inside RCD
extern int sidechain; // 2= Include Side-chain (CB, H, HA, CG, SG) in the clash map of environment.
extern float pass_factor; // Factor to adjust which structures will be accepted after each RCD trial.
extern bool server; // Enables some server-related output
extern float omega; // Omega dihedral angle (average value from Fig.1 in Dunbrack's paper: Berkholz PNAS 2012 http://www.ncbi.nlm.nih.gov/pmc/articles/PMC3258596/)
extern bool delHydrogens_switch; // Delete hydrogens
extern bool delHeteros_switch; // Delete heteroatoms
extern bool delWaters_switch; // Delete waters
extern bool logbootstrap_switch; // Experimental log-min_rmsd representation
// Linear closure stuff
extern bool debug_linear;
extern bool linear_closure; // Enables/Disables the Analytic Linear Closure method
extern int linear_iters; // Maximum number of linear closure iterations
extern double linear_cutoff; // Below this threshold the loop is considered closed in the Analytic Linear Closure method
extern double linear_delta; // Increment (ratio) to apply the linear displacement "X" to the dihedrals.
extern double linear_maxang; // 0.087266465; // Maximum angular displacement [rad]. Amplitude will be reduced to match this value if any angle wants to surpass this maximum.
// EM-maps stuff
extern bool em_switch; // Enable/Disable EM-map loops scoring (by cross-correlation)
extern float em_thr; // EM-map threshold (only voxel values ABOVE this threshold will be considered)

// rg, unitsx..z, limitx..z, stepy, stepz: declared in libga/include/rcd_stuff.h

#endif
