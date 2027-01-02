//============================================================================
// Name        : rang.cpp
// Author      : Alex & Mon
// Version     :
// Copyright   : Your copyright notice
// Description : Hello World in C++, Ansi-style
//============================================================================

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <cli/CmdLine.h>
#include "libtools/include/Mersenne.h"
#include "libpdb/include/ResIni.h"
#include "libtools/include/checked_io.h" // chacon::read_exact

#define NAAS 21 // Number of aminoacids (20 + Cis-PRO)

// using namespace std;

CRandomMersenne *aleator;

/*==============================================================================================*/
using namespace TCLAP;
void parseOptions(int argc, char** argv);
/*==============================================================================================*/

void write_array(const char *file, float *array, int size);
void rang_index2D(float *pdf_accum, int size, int step, float *phi, float *psi);
void rang_index2D_dun(float *pdf_accum, int size, int step, float *phi, float *psi);
float **read_warwick(char *file, int size, int step);
float *****read_dunbrack(char *file, int size, int step);
float *****read_dunbrack(char *file, int *p_size, float *p_step);
float **MatrixProduct(float **M1, float **M2, int size);
float **MatrixDivision(float **M1, float **M2, int size);
void write_dunbrack(const char *file, float *****pdfs, int size, float step);
float *accunorm(float **pdf, int size);

char file_pdb[300]; // Input PDB file
char file_map[300]; // Input MAP file
char file_lib[300]; // Case 2 or 3
char f_chain[300]; // Case 4
char center[50];
char left[50]="ALL";
char right[50]="ALL";
char side[50];
bool text_switch = true;
bool prueba_CLR = false;
int mid = 1; // Right-side by default
int mode = 1; // Default mode of function

int main(int argc, char *argv[])
{
	// Parsing Input
	parseOptions(argc,argv);

	// Initialize random number generator
	FILE *fp;
	unsigned int seed;
	unsigned char b[4];
	int l=0;
	if ((fp = fopen("/dev/urandom", "r")) == NULL)
	{
		fprintf(stderr, "Error! Could not open /dev/urandom for read\n");
		exit(2);
	}
	chacon::read_exact(b,1,4,fp,"/dev/urandom");
	l |= b[0] & 0xFF;
	l <<= 8;
	l |= b[1] & 0xFF;
	l <<= 8;
	l |= b[2] & 0xFF;
	l <<= 8;
	l |= b[3] & 0xFF;
	seed = (unsigned int) l;
	fclose(fp);
	aleator = new CRandomMersenne( seed );

	// Initialize aminoacids and nucleotids
	init_aminoacids();


	// LOAD PROBABILITY DENSITY MAP: Dunbrack(TCB)
	int size=72; // 2D pdb side length
	float step=5; // increment --> Depends on data set
	float *****pdfs; // Pointer to pointer array
	float *acc = NULL;
	int cen = 0,sid,lef,rig;

	// Mode CLR, CL, or CR
	if(mode != 1)
		pdfs = read_dunbrack(file_map,&size,&step); // Reads binary

	if(mode == 2 || mode == 3)
	{
		// Get "Center" aminoacid
		if(strcmp(center,"CPR")==0)
			cen=20;
		else
			cen = resnum_from_resname(center);
	}

	switch(mode)
	{
	case 1:
		// Mode Text->Binary
		fprintf(stderr,"Reading Dunbrack's text file with Neighbor-dependent Ramachandran Distributions...\n");
		// Neighbor-dependent Ramachandran Distributions  (TCB)
		// Version 1: released April 29, 2010
		// D. Ting, M. Shapovalov, G. Guoli, R. Mitra, Michael I. Jordan, and R.L.Dunbrack, Jr.
		// http://dunbrack.fccc.edu/ndrd
		// Roland.Dunbrack@fccc.edu
		//	There are four distribution files:
		//	NDRD_TCBIG.txt = data from Turn, Coil, Bridge, PiHelix, and 310 Helix
		//	NDRD_TCB.txt = data from Turn, Coil and Bridge
		//	NDRD_Conly.txt = Coil only
		//	NDRD_Tonly.txt = Turn only
		pdfs = read_dunbrack(file_map,size,(int)step); // Reads text
		fprintf(stderr,"Writing Dunbrack file (library.bin)...");
		write_dunbrack("library.bin",pdfs,size,step);
		fprintf(stderr,"OK\n");
		break;
	case 2:
		if(strcmp(side,"ALL")==0)
			sid=21;
		else
			sid=resnum_from_resname(side);

		acc = accunorm(pdfs[cen][mid][sid],size);
		fprintf(stderr,"cen= %d  mid= %d  sid= %d \n",cen,mid,sid);

		break;
	case 3:
		if(strcmp(left,"ALL")==0)
			lef=21;
		else
			lef=resnum_from_resname(left);

		if(strcmp(right,"ALL")==0)
			rig=21;
		else
			rig=resnum_from_resname(right);

		// Product (CR * CL) Matrix
		float **prodRL;
		prodRL = MatrixProduct(pdfs[cen][0][lef],pdfs[cen][1][rig],size);

		// Division G(C,RL) / C
		float **divGC;
		divGC = MatrixDivision(prodRL,pdfs[cen][1][21],size); // ALL-R [21][1]

		// ACCUMULATIVE PDF
		acc = accunorm(divGC,size);

		// PARAMETERS
		fprintf(stderr,"cen= %d  lef= %d  rig= %d \n",cen,lef,rig);

		break;
	case 4: // Input PDB

		FILE *f_pdb; // File handler
		if( !(f_pdb = fopen(file_pdb,"r")) )
		{
			printf("Reading input error! file %s\n",file_pdb);
			exit(1);
		}
		char line[101]; // Aminoacid
		char *seq;
		seq = (char *) malloc(sizeof(char));
		int n=0;
		int j;
		char num[5];
		num[4]='\0';
		int *res;
		res = (int *) malloc(sizeof(int));
		while( fgets(line,100,f_pdb) != NULL ) // Reads the whole file (line by line)
		{
			seq = (char *) realloc(seq,sizeof(char)*4*(n+1));
			snprintf(seq+4*n,4,"%.3s",line+17); // the residue name (strncpy with the same bound)
			seq[4*n+3]='\0';
			res = (int *) realloc(res,sizeof(int)*(n+1));
			snprintf(num,5,"%.4s",line+22); // the residue number (strncpy with the same bound)
			res[n]=atoi(num); // Convert string into integer
			fprintf(stderr,"%d %s \n",*(res+n),seq+4*n);
			n++;
		}
		fclose(f_pdb);
		FILE *f_chain;
		f_chain = fopen("inputchain.txt","w");
		float phi,psi;
		fprintf(f_chain,"This is the output file from case 4: Input Sequence PDB \n");
		for(j=0;j<n;j++) // n-1 (max number aa's)
		{
			if(j == 0)
			{
				cen = resnum_from_resname(seq+4*j);
				rig = resnum_from_resname(seq+(4*(j+1)));
				acc = accunorm(pdfs[cen][1][rig],size); // N-term CR: Right:1
				rang_index2D_dun(acc,size,step,&phi,&psi);
				fprintf(f_chain,"cen= %2.1d rig= %2.1d         phi= %3.1f  psi= %3.1f\n", j, j+1, phi, psi);
			}
			else if(j == (n-1))
			{
				cen = resnum_from_resname(seq+4*j);
				lef = resnum_from_resname(seq+4*(j-1));
				acc = accunorm(pdfs[cen][0][lef],size); // C-term CL: Left:0
				rang_index2D_dun(acc,size,step,&phi,&psi);
				fprintf(f_chain,"cen= %2.1d lef= %2.1d         phi= %3.1f  psi= %3.1f\n", j, j-1, phi, psi);
			}
			else
			{
				cen = resnum_from_resname(seq+4*j);
				lef= resnum_from_resname(seq+4*(j-1));
				rig= resnum_from_resname(seq+(4*(j+1)));
				float **prodRL;
				float **divGC;
				prodRL = MatrixProduct(pdfs[cen][0][lef],pdfs[cen][1][rig],size);
				divGC = MatrixDivision(prodRL,pdfs[cen][1][21],size); // ALL-R [21][1]
				acc = accunorm(divGC,size);
				rang_index2D_dun(acc,size,step,&phi,&psi);
				fprintf(f_chain,"cen= %2.1d lef= %2.1d rig= %2.1d phi= %3.1f  psi= %3.1f\n", j, j-1, j+1, phi, psi);
			}
			free(acc);
		}
		printf("Written inputchain.txt \n");
		fclose(f_chain);
		break;
	}

	if(mode == 2 || mode == 3)
	{
		fprintf(stderr,"center= %s  left= %s  right= %s  side= %s\n",center,left,right,side);
		write_array("acc.txt",acc,size*size);

		FILE *f_dummy;
		f_dummy = fopen(file_lib,"w");
		fprintf(f_dummy,"#          phi        psi\n");
		float phi,psi;
		for(int i=0; i<5000; i++)
		{
			rang_index2D_dun(acc,size,step,&phi,&psi);
			fprintf(f_dummy,"%4d  %8.1f  %8.1f\n", i, phi, psi);
		}
		printf("Written: map.txt \n");
		fclose(f_dummy);
	}

	fprintf(stderr,"\nFinished successfully!\n");
	return 0;
}
// END MAIN ------------------------------------------------------------------

void write_array(const char *file, float *array, int size )
{
	FILE *f_fich; // File handler
	if( !(f_fich = fopen(file,"w")) )
	{
		printf("File writing error! file %s\n",file);
		exit(1);
	}

	for ( int i=0; i<size; i++)
	{
		fprintf(f_fich,"%f\n",array[i]);
	}

	fclose(f_fich);
}

void rang_index2D(float *pdf_accum, int size, int step, float *phi, float *psi)
{
	float random = (float) aleator->Random(); // Output random float number in the interval 0 <= x < 1
	int i=0;
	while(pdf_accum[i] < random && i<size*size)
	{
		i++;
	}

	*phi = (i/size)*step-size+step/2;
	*psi = (i%size)*step-size+step/2;
}

void rang_index2D_dun(float *pdf_accum, int size, int step, float *phi, float *psi)
{
	float random = (float) aleator->Random(); // Output random float number in the interval 0 <= x < 1
	int i=0;
	while(pdf_accum[i] < random && i<size*size)
	{
		i++;
	}


	*phi = (i/size)*step-180+((float) step)/2;
	*psi = (i%size)*step-180+((float) step)/2;
}

// LOAD PROBABILITY DENSITY MAP....................
float **read_warwick(char *file, int size, int step)
{
	float **pdf; // Pointer to pointer array
	pdf = (float **) malloc( sizeof(float *) * size); // Pointer array
	for( int i=0; i<size; i++)
	{
		pdf[i] = (float *) malloc( sizeof(float) * size); // data
		for( int j=0; j<size; j++)
			pdf[i][j] = 0.0; // initialize pdb
	}

	// Building of 2D (Phi-Psi) array
	FILE *f_map; // File handler
	if( !(f_map = fopen(file,"r")) )
	{
		printf("Reading input error! file %s\n",file);
		exit(1);
	}

	int x,y;
	float fx,fy;
	float value;
	char line[101]; // Aminoacid
	int n=0; // Re-initialize
	while( fgets(line,100,f_map) != NULL ) // Reads the whole file (line by line)
	{
		if( line[0] != '#' )
		{
			sscanf(line,"%f %f %f",&fx,&fy,&value);
			x = (((int) fx) + size) / step;
			y = (((int) fy) + size) / step;

			pdf[x][y] = value;
			n++;
		}
	}
	fclose(f_map);

	return pdf; // output map
}


float *****read_dunbrack(char *file, int size, int step)
{
	// Memory allocation
	float *****pdfs; // 5*pointer containing all pdfs
	int mem=0;
	pdfs = (float *****) malloc( sizeof(float ****) * NAAS); // Central aminoacid level
	mem += sizeof(float ****) * NAAS;
	for( int c=0; c<NAAS; c++)
	{
		pdfs[c] = (float ****) malloc( sizeof(float ***) * 2); // Whether it is a Left-side (0) or Right-side (1) aminoacid
		mem += sizeof(float ***) * 2;
		for( int lr=0; lr<2; lr++)
		{
			pdfs[c][lr] = (float ***) malloc( sizeof(float **) * NAAS+1); // Left/Right-side aminoacid (20aas + 1cis-pro +1 "ALL")
			mem += sizeof(float **) * NAAS+1;
			for( int s=0; s<NAAS+1; s++)
			{
				pdfs[c][lr][s] = (float **) malloc( sizeof(float *) * size); // Pointer array
				mem += sizeof(float *) * size;
				for( int i=0; i<size; i++)
				{
					pdfs[c][lr][s][i] = (float *) malloc( sizeof(float) * size); // data
					mem += sizeof(float) * size;
					for( int j=0; j<size; j++)
						pdfs[c][lr][s][i][j] = 0.0; // initialize pdb
				}
			}
		}
	}
	fprintf(stdout,"Msg(read_dunbrack): Allocated %d bytes!\n",mem);

	// Reading text file with all PDFS:
	//
	//# Neighbor-dependent Ramachandran Distributions  (TCB)
	//# Version 1: released April 29, 2010
	//# D. Ting, M. Shapovalov, G. Guoli, R. Mitra, Michael I. Jordan, and R.L.Dunbrack, Jr.
	//# http://dunbrack.fccc.edu/ndrd
	//# Roland.Dunbrack@fccc.edu

	FILE *f_map; // File handler
	if( !(f_map = fopen(file,"r")) )
	{
		printf("Reading input error! file %s\n",file);
		exit(1);
	}

	// [central] [mid] [side] [x] [y] [pdf] ..........................
	// ALA left  ALL  -180    20  4.202469e-07   14.68242  1.072227e-04
	char central[4],mid[6],side[4];
	float fx,fy;
	float value;
	int x,y,c,lr,s;
	int n=0; // Re-initialize
	char line[201];

	while( fgets(line,200,f_map) != NULL ) // Reads the whole file (line by line)
	{
		if( !(line[0] == '#' || line[0] == ' ' || line[0] == '\n') )
		{
			sscanf(line,"%s %s %s %f %f %f",central,mid,side,&fx,&fy,&value);
			x = (int) (fx/step + size/2);
			y = (int) (fy/step + size/2);

			// Central aminoacid
			if( strcmp(central,"CPR") == 0 ) // Check if Cis-PRO
				c = 20; // Cis-PRO index
			else
				c = resnum_from_resname( central );

			// Is Left or Right?
			if( strcmp(mid,"left") == 0 ) // is left?
				lr = 0; // left
			else
				lr = 1; // right

			// Side aminoacid (Left or Right)
			if( strcmp(side,"CPR") == 0 ) // Check if Cis-PRO
				s = 20; // Cis-PRO index
			else if (strcmp(side,"ALL") == 0 )
				s = 21; // ALL index
			else
				s = resnum_from_resname( side );


			pdfs[c][lr][s][x][y] = value; // initialize pdb

			if(n%100000 == 0)
				fprintf(stderr,"\rMsg(read_dunbrack): Read %d lines so far...",n);

			n++;
		}
	}
	fclose(f_map);
	fprintf(stdout,"Msg(read_dunbrack): Finished reading!\n");

	return pdfs;
}

void write_dunbrack(const char *file, float *****pdfs, int size, float step)
{
	FILE *f_map; // File handler
	if( !(f_map = fopen(file,"wb")) ) // Write binary file
	{
		printf("Reading input error! file %s\n",file);
		exit(1);
	}

	// Write header with "size" and "step"
	fwrite(&size,sizeof(int),1,f_map);
	fwrite(&step,sizeof(float),1,f_map);

	for( int c=0; c<NAAS; c++)
		for( int lr=0; lr<2; lr++)
			for( int s=0; s<NAAS+1; s++)
				for( int i=0; i<size; i++)
					fwrite(pdfs[c][lr][s][i], sizeof(float), size, f_map); // write data

	fclose(f_map);
}

float *****read_dunbrack(char *file, int *p_size, float *p_step)
{
	FILE *f_map; // File handler
	if( !(f_map = fopen(file,"rb")) ) // Read binary file
	{
		printf("Reading input error! file %s\n",file);
		exit(1);
	}

	// Write header with "size" and "step"
	chacon::read_exact(p_size,sizeof(int),1,f_map,"the Dunbrack map header");
	chacon::read_exact(p_step,sizeof(float),1,f_map,"the Dunbrack map header");

	// Memory allocation
	float *****pdfs; // 5*pointer containing all pdfs
	int mem=0;
	pdfs = (float *****) malloc( sizeof(float ****) * NAAS); // Central aminoacid level
	mem += sizeof(float ****) * NAAS;
	for( int c=0; c<NAAS; c++)
	{
		pdfs[c] = (float ****) malloc( sizeof(float ***) * 2); // Whether it is a Left-side (0) or Right-side (1) aminoacid
		mem += sizeof(float ***) * 2;
		for( int lr=0; lr<2; lr++)
		{
			pdfs[c][lr] = (float ***) malloc( sizeof(float **) * NAAS+1); // Left/Right-side aminoacid (+1 includes "ALL")
			mem += sizeof(float **) * NAAS+1;
			for( int s=0; s<NAAS+1; s++)
			{
				pdfs[c][lr][s] = (float **) malloc( sizeof(float *) * (*p_size)); // Pointer array
				mem += sizeof(float *) * (*p_size);
				for( int i=0; i<*p_size; i++)
				{
					pdfs[c][lr][s][i] = (float *) malloc( sizeof(float) * (*p_size)); // data
					mem += sizeof(float) * (*p_size);
					for( int j=0; j<*p_size; j++)
						pdfs[c][lr][s][i][j] = 0.0; // initialize pdb
				}
			}
		}
	}
	fprintf(stdout,"Msg(read_dunbrack): Allocated %d bytes!\n",mem);

	for( int c=0; c<NAAS; c++)
		for( int lr=0; lr<2; lr++)
			for( int s=0; s<NAAS+1; s++)
				for( int i=0; i<*p_size; i++)
					chacon::read_exact(pdfs[c][lr][s][i], sizeof(float), *p_size, f_map, "the Dunbrack map"); // read data

	fclose(f_map);
	return pdfs;
}


float *accunorm(float **pdf, int size)
{
	float *acc;
	acc = (float *) malloc( sizeof(float) * size * size);
	double sum=0.0;
	for( int i=0; i<size; i++) // rows
		for( int j=0; j<size; j++) // cols
		{
			sum += pdf[i][j];
			acc[i*size + j] = sum;
		}

	// Normalize
	for ( int i=0; i<size*size; i++)
		acc[i] /= sum;
	return acc;
}

float **MatrixProduct(float **M1, float **M2, int size)
{
	float **prod;
	prod = (float **) malloc( sizeof(float *) * size);
	for( int i=0; i<size; i++)
	{
		prod[i] = (float *) malloc( sizeof(float) * size);
		for( int j=0; j<size; j++)
			prod[i][j] = 0.0; // initialize
	}

	for( int i=0; i<size; i++)
		{
			for( int j=0; j<size; j++)
				prod[i][j] = M1[i][j]*M2[i][j];
		}
	return prod;
}

float **MatrixDivision(float **M1, float **M2, int size)
{
	float **divgc;
	divgc = (float **) malloc( sizeof(float *) * size);
	for( int i=0; i<size; i++)
	{
		divgc[i] = (float *) malloc( sizeof(float) * size);
		for( int j=0; j<size; j++)
			divgc[i][j] = 0.0; // initialize
	}

	for( int i=0; i<size; i++)
	{
		for( int j=0; j<size; j++)
			divgc[i][j] = M1[i][j]/M2[i][j];
	}
	return divgc;
}
/*==============================================================================================*/
void parseOptions(int argc, char** argv)
{
	std::string temp;
	chacon::CmdLine cmd("rang","Random Angles generation", "1.02" );

	try {
		// Define required arguments (not labeled)
		UnlabeledValueArg<std::string> Map("pdfs","Input Probability Density FunctionS for Phi and Psi angles.\n"
				"To convert the Dunbrack's plain-text format of Neighbor-dependent Ramachandran Distributions "
				"into our binary format file (library.bin), please use only this option with any of the four "
				"possible files: \n"
				"	NDRD_TCBIG.txt = Turn, Coil, Bridge, PiHelix, and 310 Helix \n"
				"	NDRD_TCB.txt = Turn, Coil and Bridge \n"
				"	NDRD_Conly.txt = Coil only \n"
				"	NDRD_Tonly.txt = Turn only \n"
				"They can be found here: http://dunbrack.fccc.edu/ndrd \n"
				"Dunbrack's paper: D Ting, M Shapovalov, G Guoli, R Mitra, Michael I Jordan, and RL Dunbrack Jr. \n"
				"Tested version:  Version 1: released April 29, 2010\n"
				, true, "default","text/bin");
		cmd.add( Map );
		// Define labeled arguments
		ValueArg<std::string> Right("r","right", "Right Aminoacid",false,"Right","string");
		cmd.add( Right );
		ValueArg<std::string> Left("l","left", "Left Aminoacid",false,"Left","string");
		cmd.add( Left );
		ValueArg<std::string> Center("c","center", "Aminoacid at Center (3-letter code, e.g.: ALA, GLY, PRO...)",false,"Center","string");
		cmd.add( Center );
		ValueArg<std::string> Name("n","name", "Output map name (map.txt)",false,"map.txt","string");
		cmd.add( Name );
		ValueArg<std::string> Pdb("p","pdb", "PDB input file (to generate a list of phi/psi angles according to PDB sequence)",false,"pdb","string");
		cmd.add( Pdb );


		// Parse the command line.
		cmd.parse(argc,argv);

		// Getting the command line arguments.
		strcpy(file_map,((temp=Map.getValue()).c_str())); // Gets PDB file name
		strcpy(file_pdb,((temp=Pdb.getValue()).c_str())); // Gets PDB file name
		strcpy(file_lib,((temp=Name.getValue()).c_str())); // Gets PDB file name
		// Optional

		if(Center.isSet())
		{
			strcpy(center,((temp=Center.getValue()).c_str())); // Gets PDB file name
			if(Left.isSet())
				strcpy(left,((temp=Left.getValue()).c_str())); // Gets PDB file name
			if(Right.isSet())
				strcpy(right,((temp=Right.getValue()).c_str())); // Gets PDB file name

			// Mode CLR
			if(Left.isSet() && Right.isSet())
				mode = 3;
			else
			{
				mode = 2;
				// Mode CL or CR
				if (Left.isSet() && !(Right.isSet()))
				{
					mid = 0;
					strcpy(side,left); // Copy string
				}
				else if (!(Left.isSet()) && Right.isSet())
				{
					mid = 1;
					strcpy(side,right); // Copy string
				}
				else
				{
					mid = 1;
				}
			}
		}
		else
			if(Pdb.isSet())
				mode=4;


			} catch ( ArgException& e )
	{ std::cout << "  Error->" << e.error() << " " << e.argId() << std::endl; }
}
