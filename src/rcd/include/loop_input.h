// Run input: the loop list file, the output directory and the results.txt header.
#ifndef RCD_LOOP_INPUT_H
#define RCD_LOOP_INPUT_H

#include "rcd_globals.h" // LENGTH_FILE, LENGTH_SEQ

typedef struct
{									/*Struct to save data for loop closure each PDB entry				*/
	char string[LENGTH_FILE];				/*string for reading in the filename								*/
	int start_number;				/*the start residue number of the loop								*/
	int end_number;				/*the end residue number of the loop								*/
	char chainnr;				/*char array for containing the chain number (A,B,C,D...  )			*/				//:TODO: use strings instead?
	char sequence[LENGTH_SEQ];				/*char array for containing the sequence in single letter code		*/
} filedata;

// Read the loop list ("<PDB_file> <Start> <End> <Chain> [Sequence]" per line, '#' lines
// skipped). Returns a malloc'd array and stores its length in *n_cases. Prints the cases
// when pid == 0; exits on an unreadable file or a malformed line.
filedata *read_loop_list(const char *path, int pid, int *n_cases);

// Name `folder` after the current time unless the user named it, then create it when
// output files are enabled (switch_file == 1). `folder` holds LENGTH_LINE chars.
void make_output_dir(char *folder, bool user_named);

// Create results.txt at `path` with its two header lines; exits if it cannot be written.
void write_results_header(const char *path);

#endif
