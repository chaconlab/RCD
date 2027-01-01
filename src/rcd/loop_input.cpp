// Run input helpers moved out of main(); see include/loop_input.h.
#include "loop_input.h"
#include "parameters.h" // switch_file

filedata *read_loop_list(const char *path, int pid, int *n_cases)
{
	//-------------- READING INPUT TEXT FILE FOR MULTI-LOOP ---------------//
	// (Reads the text file with the input PDB files and loop sequence definition)
	//
	FILE* p_file1;
	int ind 	= 0;					/*count number of pdb files	*/
	char myline[1024];

	p_file1	= fopen(path,"r");		/*Read input file*/
	if(p_file1 == NULL)					/*If problem with opening file...*/
	{
		fprintf(stdout,"rcd> Input file %s could not be opened...\nrcd>\n",path);
		exit(1);
	}									/*File opening check passed...*/
	while( fgets(myline,1024,p_file1) )
	{
		if(myline[0] != '#')
			ind++;
	}

	fclose(p_file1);

	//DEBUGGING PROTOCOL
	if(pid==0)
		printf("rcd> Reading input file ---> %d pdb cases\n", ind);


	filedata *pdbfile;
	if( !(pdbfile = (filedata*) malloc( sizeof(filedata)*ind )))	/*initial size*/
	{
		printf("Sorry, unable to allocate memory!!!\n");
		exit(1);
	}
	for(int i=0; i<ind; i++)
		pdbfile[i].sequence[0] = '\0'; // Initialize sequence

	p_file1	= fopen(path,"r");		/*Read input file*/
	if(p_file1 == NULL)					/*If problem with opening file...*/
	{
		fprintf(stdout,"rcd> Input file %s could not be opened...\nrcd>\n",path);
		exit(1);
	}									/*File opening check passed...*/



	// Mon: Simplify this!!!
	ind 	= 0;					/*count number of pdb files																*/
	char mystring[2];

	int nscan = 0;
	while( fgets(myline,1024,p_file1) )
	{
		if(myline[0] != '#')
		{
			nscan = sscanf(myline,"%s %d %d %s %s\n",pdbfile[ind].string,&pdbfile[ind].start_number,&pdbfile[ind].end_number,
					mystring, pdbfile[ind].sequence);
			if(nscan == 4 )
			{
				nscan = sscanf(myline,"%s %d %d %s\n",pdbfile[ind].string,&pdbfile[ind].start_number,&pdbfile[ind].end_number,mystring);
				pdbfile[ind].sequence[0] = '\0';
			}
			if( !(nscan == 4 || nscan == 5) )
			{
				fprintf(stderr,"rcd> Please, check input text file... nscan=%d \nForcing exit!\n",nscan);
				exit(1);
			}
			pdbfile[ind].chainnr = mystring[0]; // with %c this does not work...
			if(pid==0)
				printf("rcd> %2d %8s %8d %8d %c %s (%ld)\n",ind+1, pdbfile[ind].string,pdbfile[ind].start_number,
						pdbfile[ind].end_number, pdbfile[ind].chainnr,pdbfile[ind].sequence, (long int) strlen(pdbfile[ind].sequence));
			ind++;
		}


	}

	fclose(p_file1);

	*n_cases = ind;
	return pdbfile;
}

void make_output_dir(char *folder, bool user_named)
{
	time_t rawtime_folder;				/*Retrieve current time*/
	struct tm * timeinfo_f_folder;

	if(!user_named)
	{
		time ( &rawtime_folder );
		timeinfo_f_folder = localtime ( &rawtime_folder );
		strftime(folder,80,"run__%d_%b_%Y__%Hh_%M_%S",timeinfo_f_folder);	//:INFO: 	%S (seconds) field to prevent bugs of overwriting folders
	}

	if (switch_file == 1)
		mkdir(folder, 0777);
}

void write_results_header(const char *path)
{
	FILE *summary_file;
	if( !(summary_file = fopen(path,"w")) )
	{
		fprintf(stderr,"Sorry, unable to write file: %s --> Forcing exit!!!\n",path);
		exit(1);
	}

	fprintf(summary_file,"%-12s %-6s %-5s %-6s %6s %6s %6s %6s %6s %6s %5s %7s %3s %7s %7s %5s %3s %3s %-8s\n","PDB","RMSD","Sigma","RMSD","<0.5A","<1.0A","<1.5A","<2.0A","<2.5A","<3.0A","Iter","Time","Con","Trial","Success","RMSD","Int","Ext","Sequence(+Anchors)");
	fprintf(summary_file,"%-12s %6s %5s %6s %6s %6s %6s %6s %6s %6s %5s %7s %3s %7s %7s %5s %3s %3s %-8s\n\n","ID","Avg[A]","+-[A]","Min[A]","[%]","[%]","[%]","[%]","[%]","[%]","[#]","[s]","[%]","F/B [%]","F/B [%]","Anch","[%]","[%]"," ");
	fclose(summary_file);
}
