#include "summary_stats.h"

#include "stat.h"

// Column count of results.txt. gather() and write_values() both index by it, and the
// two must agree; a mismatch would print a column of uninitialised doubles.
static const int SUMMARY_COLUMNS = 19;

void SummaryStats::allocate(int n)
{
	rmsd_avg		= new Stat(n); // averages of all PDB's
	rmsd_sig		= new Stat(n); // sigmas of all PDB's
	rmsd_min		= new Stat(n); // minima of all PDB's
	rmsd_05			= new Stat(n); // <0.5A of all PDB's
	rmsd_10			= new Stat(n); // <1.0A of all PDB's
	rmsd_15			= new Stat(n); // <1.5A of all PDB's
	rmsd_20			= new Stat(n); // <2.0A of all PDB's
	rmsd_25			= new Stat(n); // <2.5A of all PDB's
	rmsd_30			= new Stat(n); // <3.0A of all PDB's
	counter			= new Stat(n); // total counters of all PDB's
	time			= new Stat(n); // total times of all PDB's
	con				= new Stat(n); // convergence rates of all PDB's
	trialF			= new Stat(n); // trial forward rates of all PDB's
	trialB			= new Stat(n); // trial backward rates of all PDB's
	sucF			= new Stat(n); // success forward rates of all PDB's
	sucB			= new Stat(n); // success backward rates of all PDB's
	anchor_rmsd		= new Stat(n); // final RMSD between target and closed anchor
	intra_clashes	= new Stat(n); // number of times there was an intra-clash
	extra_clashes	= new Stat(n); // number of times there was an extra-clash (clashes with map)
}

void SummaryStats::release()
{
	Stat *cols[SUMMARY_COLUMNS] = {
		rmsd_avg, rmsd_sig, rmsd_min,
		rmsd_05, rmsd_10, rmsd_15, rmsd_20, rmsd_25, rmsd_30,
		counter, time, con,
		trialF, trialB, sucF, sucB,
		anchor_rmsd,
		intra_clashes, extra_clashes
	};
	for(int c = 0; c < SUMMARY_COLUMNS; c++)
		delete cols[c];
}

void SummaryStats::gather(double *out, Kind kind, int i)
{
	Stat *cols[SUMMARY_COLUMNS] = {
		rmsd_avg, rmsd_sig, rmsd_min,
		rmsd_05, rmsd_10, rmsd_15, rmsd_20, rmsd_25, rmsd_30,
		counter, time, con,
		trialF, trialB, sucF, sucB,
		anchor_rmsd,
		intra_clashes, extra_clashes
	};

	for (int c = 0; c < SUMMARY_COLUMNS; ++c) {
		switch (kind) {
		case PerPdb: out[c] = cols[c]->array[i]; break;
		case Mean:   out[c] = cols[c]->average;  break;
		case Sigma:  out[c] = cols[c]->deviation; break;
		}
	}
}

// The column layout, exactly as the inline code had it. It is written once here and
// pasted onto three prefixes/suffixes, because the three call sites differed:
//
//   per-PDB row   no leading newline, ends with the sequence
//   Average       leading newline
//   Sigma         no leading newline
//
// That asymmetry is not a style choice, it is what results.txt contains, and the
// golden reference has a byte for each of those newlines.
#define SUMMARY_BODY "%-12s %6.3lf %5.3lf %6.3lf %6.2lf %6.2lf %6.2lf %6.2lf %6.2lf %6.2lf %5.0f %7.2lf %3.0f %3.0f/%-3.0f %3.0f/%-3.0f %5.3f %3.0f %3.0f"

#define SUMMARY_ARGS \
	name, \
	v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], \
	v[9], v[10], v[11], v[12], v[13], v[14], v[15], v[16], \
	v[17], v[18]

void SummaryStats::write_values(FILE *f, const char *name, const double *v,
                               const char *sequence, bool lead_blank)
{
	if (sequence)
		fprintf(f, SUMMARY_BODY " %s\n", SUMMARY_ARGS, sequence);
	else if (lead_blank)
		fprintf(f, "\n" SUMMARY_BODY "\n", SUMMARY_ARGS);
	else
		fprintf(f, SUMMARY_BODY "\n", SUMMARY_ARGS);
}

void SummaryStats::write_row(FILE *f, const char *name, int i, const char *sequence)
{
	double v[SUMMARY_COLUMNS];
	gather(v, PerPdb, i);
	write_values(f, name, v, sequence, false);
}

void SummaryStats::write_summary(FILE *f, const char *name, bool sigma, bool lead_blank)
{
	double v[SUMMARY_COLUMNS];
	gather(v, sigma ? Sigma : Mean, 0);
	write_values(f, name, v, NULL, lead_blank);
}

void SummaryStats::compute()
{
	Stat *cols[SUMMARY_COLUMNS] = {
		rmsd_avg, rmsd_sig, rmsd_min,
		rmsd_05, rmsd_10, rmsd_15, rmsd_20, rmsd_25, rmsd_30,
		counter, time, con,
		trialF, trialB, sucF, sucB,
		anchor_rmsd,
		intra_clashes, extra_clashes
	};

	for (int c = 0; c < SUMMARY_COLUMNS; ++c)
		cols[c]->compute();
}
