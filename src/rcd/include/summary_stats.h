#ifndef RCD_SUMMARY_STATS_H
#define RCD_SUMMARY_STATS_H

#include <stdio.h>

class Stat;

// The per-PDB columns of results.txt.
//
// Nineteen Stat arrays lived as loose locals in main(), and their names were repeated
// in the same order in five places: the declarations, the per-PDB fill, the row line,
// the compute() sweep, and the two summary lines. Adding or reordering a column meant
// editing all five and keeping the order identical by eye, which is the change
// amplification that made them worth collecting. Here the column list, the format
// string and the column order each exist once.
//
// The values are still computed in main(), where the quantities they come from live;
// this owns the arrays and how they are printed, nothing else.
class SummaryStats {
public:
	// Declaration order is results.txt column order. Keep them adjacent.
	Stat *rmsd_avg, *rmsd_sig, *rmsd_min;
	Stat *rmsd_05, *rmsd_10, *rmsd_15, *rmsd_20, *rmsd_25, *rmsd_30;
	Stat *counter, *time, *con;
	Stat *trialF, *trialB, *sucF, *sucB;
	Stat *anchor_rmsd;
	Stat *intra_clashes, *extra_clashes;

	// One Stat array per column, each sized for n PDBs.
	void allocate(int n);
	// Deletes what allocate() created.
	void release();

	// One row of the table. name is the first field: the PDB name for a per-PDB row,
	// then "Average" and "Sigma" for the two summary rows. sequence is printed only
	// for per-PDB rows; the inline code expressed that with two different format
	// strings, which is what the NULL means here.
	//
	// lead_blank reproduces an inconsistency in the inline code: the Average line's
	// format string began with \n and the Sigma line's did not, so the blank line
	// before the two summary rows appears once, not twice. Pass true for Average and
	// false for Sigma.
	void write_row(FILE *f, const char *name, int i, const char *sequence);
	void write_summary(FILE *f, const char *name, bool sigma, bool lead_blank);

	// compute() over every column, in column order.
	void compute();

private:
	enum Kind { PerPdb, Mean, Sigma };
	void gather(double *out, Kind kind, int i);
	void write_values(FILE *f, const char *name, const double *v, const char *sequence,
				  bool lead_blank);
};

#endif
