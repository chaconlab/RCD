				/**********************************************************
				Copyright(c)2011, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME: 	rasp.cpp
				ABSTRACT: 	Main usage of Rapid Side-chain Prediction
				VERSION: 	1.70
				AUTHOR: 	Miao Zhichao
				DATE:		2011.03.25 Fri
				CONTACT: 	chichaumiau@hotmail.com
				
				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **
				***********************************************************/
#include "include/cld.h"

#define COPYRIGHT
//~ #define DCLASH

int main(int argc,char** argv)
{
clock_t start,finish;float duration;start = clock();srand((unsigned) time(NULL));

#ifdef COPYRIGHT
	bool copyright=true;
	if(copyright)
	{
		cout<<"REMARK\t\tRApid Side-chain Predictor v1.90\nREMARK\t\tAuthor: Miao Zhichao\n";
		cout<<"REMARK\t\tcopyright(c)2016\nREMARK\t\tContact: chichaumiau AT gmail DOT com\n";
	}
	if(argc<2)
	{
USE:		cout<<"\nUsage: RASP -i <input_pdb> -o <output_pdb>\n";                 
		cout<<"-s <sequence_file> loads a sequence file\n";
		cout<<"-f <ligand_file> loads a ligand frame file for constraint\n";
		cout<<"-d output chi angles\n\n";
		return 0;
	}
	char *InPDB=(char*)"void",*OutPDB=(char*)"void",*Subfile=(char*)"void",*Frmfile=(char*)"void";
	bool sflag=false,dflag=false,fflag=false;
	int i;
	for(i=1;i<argc-1;i++)
	if(argv[i][0]=='-')
	{
		if(argv[i][1]=='i')
		{
			i++;
			InPDB=argv[i];
		}
		else if(argv[i][1]=='o')
		{
			i++;
			OutPDB=argv[i];
		}
		else if(argv[i][1]=='s')
		{
			i++;
			Subfile=argv[i];
			sflag=true;
		}
		else if(argv[i][1]=='f')
		{
			i++;
			Frmfile=argv[i];
			fflag=true;
		}
	}
	for(i=1;i<argc;i++)
	if(argv[i][0]=='-')
	{
		if(argv[i][1]=='d')
			dflag=true;
	}
	string stmp = InPDB;
	if(stmp=="void")
		goto USE;
#endif	
	CLD aaa;
#ifdef COPYRIGHT
	aaa.PDBin(InPDB);
	if(sflag)
		aaa.GetSub(Subfile);
	else
		aaa.GetSub();
	aaa.Build();
	if(fflag)
		aaa.FRMin(Frmfile);
	aaa.SelfEnergy();
	aaa.PairEnergy();
	aaa.Search();
#ifdef DCLASH
	aaa.AlevClash();
#endif
	aaa.PDBout(OutPDB);
	if(dflag)
		aaa.ChiOut(OutPDB);
#else
	aaa.PDBin(argv[1]);
	if(argc>3)aaa.GetSub(argv[3]);
	else aaa.GetSub();
	aaa.Build();
	aaa.SelfEnergy();
	aaa.PairEnergy();
	aaa.Search();
#ifdef DCLASH
	aaa.AlevClash();
#endif	
	aaa.PDBout(argv[2]);
#endif		

finish = clock();
duration = (float)(finish - start) / CLOCKS_PER_SEC;
cout<<"REMARK Time: "<<duration<<endl;
	return 0;
}
