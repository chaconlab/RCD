// Loading of the energy model data used by main(): ICOSA tables and KORP maps.
#ifndef RCD_ENERGY_SETUP_H
#define RCD_ENERGY_SETUP_H

#include "libga/include/rcd_stuff.h" // icosa.h (NVERT, NAASloco, NDIS, NTRI), korpe.h (korp)

// Fill `icosVertices` with a unit icosahedron, allocate loco[NAASloco][NAASloco][NDIS][NTRI]
// and read the ICOSA energy table from `file` into it. Returns the table.
double ****load_icosa(const char *file, double icosVertices[NVERT][3]);

// Read a KORP energy map (3/4/6D) from `file`. A non-negative `bonding_factor` (the --bf option)
// replaces the map's own value, with a note on stderr.
korp *load_korp(const char *file, float bonding_factor);

#endif
