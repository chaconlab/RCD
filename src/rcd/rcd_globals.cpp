// Definitions of the rcd program globals declared in include/rcd_globals.h,
// moved verbatim from rcd.cpp. Keep the order: `constant` is initialised
// from `step`, which must be defined first in this translation unit.
#include "rcd_globals.h"

int counter;
char ramafile[LENGTH_LINE]; // Input MAP file
char h3file[LENGTH_LINE]; // Input MAP file

char file_energy[LENGTH_LINE]; // Input Energy file (ICOSA or KORP)
char file_pdb[LENGTH_LINE]; // Input PDB file
char file_name[LENGTH_LINE]; // dummy text
bool load_ramap = false; // = true, Loads Ramachandran maps (Dunbrack), sequences, and related stuff...
float rama_thr =  0.9;     // rama cutoff not anchors or interkink
float rama_thrA = 0.9;     // rama cutoff anchors
float rama_thrK = 0.9;     // rama cutoff kink residues

float kink_mergeA = 0.99;
float kink_merge = 0.7;
float nokink_merge = 0.9;

float postcheck = -1.0;
int size2D=72; // 2D PDF side length
float step=5; // increment --> Depends on Dunbrack PDFs data set
float *****pdfs; // Pointer to pointer array
float *acc=NULL;
int cen,sid,lef,rig;
float constant = ((180.0/M_PI)/step);
float ratio = 0.0; // Ratio to verify the Dunbrack inside checking. Reinitialize in each PDB.
float native_energy = 0.0; // Native loop energy (Dunbrack-derived energy)
float native_loco = 0.0; // Native loop energy (LOCO-ICOS)
bool opt_condition = false;
int ramachandran_inside_aux = 0;
int ramachandran_check_aux = 0;
bool changed_thr = false;
bool output_debug = false;
bool output_dihedrals = true; // Output dihedral angles for PyRosetta...
bool bench_rmsd = false; // true= Considers non-native workflow but just using native-coordinates for rmsd benchmarking
bool mutate = false; // true= Uses input file sequence
bool self_clash = true;
bool flat_switch = false; // true= Uses a flat distribution [-1:1] for random number generator ("normRand")
bool exact_rama = true; // Enables/Disables exact Ramachandran maps instead of a binarized version
bool save_closed = true; // true= save all Closed loops
bool save_initial = false; // true= save all Initial loops
bool inside_rand = true; // Random Phi or Psi selection (according to given PDF distribution) after non-allowed Rama in inside RCD
int sidechain = 1; // 2= Include Side-chain (CB, H, HA, CG, SG) in the clash map of environment.
float pass_factor = 10000; // Factor to adjust which structures will be accepted after each RCD trial.
bool server = false; // Enables some server-related output
float omega = 179.10; // Omega dihedral angle (average value from Fig.1 in Dunbrack's paper: Berkholz PNAS 2012 http://www.ncbi.nlm.nih.gov/pmc/articles/PMC3258596/)
bool delHydrogens_switch = true; // Delete hydrogens
bool delHeteros_switch = false; // Delete heteroatoms
bool delWaters_switch = true; // Delete waters
bool logbootstrap_switch = false; // Experimental log-min_rmsd representation
// Linear closure stuff
bool debug_linear = false;
bool linear_closure = false; // Enables/Disables the Analytic Linear Closure method
int linear_iters = 10; // Maximum number of linear closure iterations
double linear_cutoff = 0.001; // Below this threshold the loop is considered closed in the Analytic Linear Closure method
double linear_delta = 1.0; // Increment (ratio) to apply the linear displacement "X" to the dihedrals.
double linear_maxang = 0.017453293; // 0.087266465; // Maximum angular displacement [rad]. Amplitude will be reduced to match this value if any angle wants to surpass this maximum.
// EM-maps stuff
bool em_switch = false; // Enable/Disable EM-map loops scoring (by cross-correlation)
float em_thr = 0.0; // EM-map threshold (only voxel values ABOVE this threshold will be considered)

CRandomMersenne *rg; // Mersenne Twister global object
float unitsx;
float unitsy;
float unitsz;
int limitx;
int limity;
int limitz;
int stepy;
int stepz;
