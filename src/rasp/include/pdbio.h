				/**********************************************************
				Copyright(c)2009, IBP, CHINESE ACADEMY OF SCIENCE
				All rights reserved.
				NAME:		pdbio.h
				ABSTRACT:	PDB FILE INPUT AND OUTPUT
				VERSION:	1.03
				AUTHOR:	Miao Zhichao
				DATE:		2010.09.04 Sat
				CONTACT:	chichaumiau@hotmail.com

				NOTICE: This is free software and the source code is freely
				available. You are free to redistribute or modify under the
				conditions that (1) this notice is not removed or modified
				in any way and (2) any modified versions of the program are
				also available for free.
						** Absolutely no Warranty **
				***********************************************************/
#ifndef PDBIOH
#define PDBIOH

#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <vector>
#include <string>
#include <cstdio>

typedef float REAL;
typedef std::vector<REAL> FV1;
typedef std::vector<FV1> FV2;
typedef std::vector<FV2> FV3;
typedef std::vector<FV3> FV4;
typedef std::vector<int> IV1;
typedef std::vector<IV1> IV2;
typedef std::vector<IV2> IV3;
typedef std::vector<IV3> IV4;
typedef std::vector<std::string> SV1;
typedef std::vector<SV1> SV2;

//::::::CONSTANT DECLARATION:::::://
const REAL MAXR=1.0e15;					//MAX REFERENCE
const REAL EXTRA=1.0e-15;					//MIN REFERENCE
const REAL BREAKDIST=2.0;					//DISTANCE FOR BREAKING A BOND
const REAL PI=3.1415926535897932384626433832795028841971693993751;//PI
const REAL deg2rad=PI/180.0e0;				//CONVERT DEGREE TO RAD
const REAL rad2deg=57.29577951308232087721;		//CONVERT RAD TO DEGREE

REAL Distance(FV1 &p1,FV1 &p2)
{
	return sqrt((p1[0]-p2[0])*(p1[0]-p2[0])+(p1[1]-p2[1])*(p1[1]-p2[1])+(p1[2]-p2[2])*(p1[2]-p2[2]));
}

REAL dot(FV1 &v1,FV1 &v2)
{
	return v1[0]*v2[0]+v1[1]*v2[1]+v1[2]*v2[2];
}
REAL Vangle(FV1 &v1,FV1 &v2)
{
	REAL x=dot(v1,v1)*dot(v2,v2);
	if(x>0.0)x=dot(v1,v2)/sqrt(x);
	else x=0.0;
	if(x>1.)x=1.0;
	if(x<-1.)x=-1.0;
	return acos(x)*rad2deg;
}
void Vsubtract(FV1 &v1,FV1 &v2,FV1 &v3)
{
	v3.clear();
	v3.push_back(v1[0]-v2[0]);
	v3.push_back(v1[1]-v2[1]);
	v3.push_back(v1[2]-v2[2]);
}
REAL Angle(FV1 &p1,FV1 &p2,FV1 &p3)
{
	FV1 c1,c2;
	Vsubtract(p1,p2,c1);
	Vsubtract(p3,p2,c2);	
	return Vangle(c1,c2);
}
void cross(FV1 &v1,FV1 &v2,FV1 &v3)
{
	v3.clear();
	v3.push_back(v1[1]*v2[2]-v1[2]*v2[1]);
	v3.push_back(v1[2]*v2[0]-v1[0]*v2[2]);
	v3.push_back(v1[0]*v2[1]-v2[0]*v1[1]);
}
void Vadd(FV1 &v1,FV1 &v2,FV1 &v3)
{
	v3.clear();
	v3.push_back(v1[0]+v2[0]);
	v3.push_back(v1[1]+v2[1]);
	v3.push_back(v1[2]+v2[2]);
}
//(*)The vector may be 0 vector
REAL Vmod(FV1 &v)
{
	REAL x=v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
	return x>0.0?sqrt(x):0.0;
}
bool Vnorm(FV1 &v)
{
	REAL x=Vmod(v);
	if(x==1.00)return true;
	if(x<EXTRA)
	{
		printf("CAUTION: THE VECTOR IS 0! \n");
		return false;
	}
	v[0]/=x;
	v[1]/=x;
	v[2]/=x;
	return true;
}
REAL Sign(REAL val)
{
	if(val>0.0)return 1.;
	else if(val<0.0)return -1.;
	else return 0.0;
}
REAL Dihedral(FV1 &p1,FV1 &p2,FV1 &p3,FV1 &p4)
{
	FV1 c1,c2,c3;
	Vsubtract(p1,p2,c1);
	Vsubtract(p2,p3,c2);
	Vsubtract(p3,p4,c3);
	FV1 v1,v2,v3;
	cross(c2,c1,v1);
	cross(c3,c2,v2);
	cross(v2,v1,v3);
	return Sign(dot(v3,c2))*Vangle(v1,v2);
}
//(*)Three points may be in a line
void MatrixVector(FV2 &mtr,FV1 &vec,FV1 &cc)
{
	cc.clear();
	cc.push_back(dot(mtr[0],vec));
	cc.push_back(dot(mtr[1],vec));
	cc.push_back(dot(mtr[2],vec));
}
bool Int2cart(FV1 &p1,FV1 &p2,FV1 &p3,FV1 &p,FV1 &p4)
{
	FV1 d2(3,0);
	FV2 mtr(3,d2);
	d2[0]=p[0]*cos(deg2rad*p[1]);
	d2[1]=p[0]*cos(deg2rad*p[2])*sin(deg2rad*p[1]);
	d2[2]=p[0]*sin(deg2rad*p[2])*sin(deg2rad*p[1]);
	FV1 ab,bc,n;
	Vsubtract(p2,p1,ab);
	Vsubtract(p3,p2,bc);
	Vnorm(bc);cross(ab,bc,n);Vnorm(n);
	cross(n,bc,ab);
	for(int i=0;i<3;i++)
	{
		mtr[i][0]=-bc[i];
		mtr[i][1]=ab[i];
		mtr[i][2]=n[i];
	}
	MatrixVector(mtr,d2,bc);
	Vadd(p3,bc,p4);

	return true;
}
REAL Cosangle(FV1& p1,FV1& p2,FV1& p3,FV1& p4)
{
	FV1 u,v;
	Vsubtract(p1,p2,u);
	Vsubtract(p3,p4,v);
	REAL x=dot(u,u)*dot(v,v);
	return x>0.0?dot(u,v)/sqrt(x):0.0;
}

using namespace std;

char three21(std::string aa3)
{
	if(aa3=="ALA")return 'A';
	if(aa3=="CYS")return 'C';
	if(aa3=="ASP")return 'D';
	if(aa3=="GLU")return 'E';
	if(aa3=="PHE")return 'F';
	if(aa3=="GLY")return 'G';
	if(aa3=="HIS")return 'H';
	if(aa3=="ILE")return 'I';
	if(aa3=="LYS")return 'K';
	if(aa3=="LEU")return 'L';
	if(aa3=="MET")return 'M';
	if(aa3=="ASN")return 'N';
	if(aa3=="PRO")return 'P';
	if(aa3=="GLN")return 'Q';
	if(aa3=="ARG")return 'R';
	if(aa3=="SER")return 'S';
	if(aa3=="THR")return 'T';
	if(aa3=="VAL")return 'V';
	if(aa3=="TRP")return 'W';
	if(aa3=="TYR")return 'Y';
	if(aa3=="ASX")return 'N';
	if(aa3=="GLX")return 'Q';
	if(aa3=="UNK")return 'X';
	if(aa3=="HSD")return 'H';
	if(aa3=="HSE")return 'H';
	if(aa3=="HSP")return 'H';
	if(aa3=="INI")return 'K';
	if(aa3=="AAR")return 'R';
	if(aa3=="ACE")return 'X';
	if(aa3=="ACY")return 'G';
	if(aa3=="AEI")return 'T';
	if(aa3=="AGM")return 'R';
	if(aa3=="ASQ")return 'D';
	if(aa3=="AYA")return 'A';
	if(aa3=="BHD")return 'D';
	if(aa3=="CAS")return 'C';
	if(aa3=="CAY")return 'C';
	if(aa3=="CEA")return 'C';
	if(aa3=="CGU")return 'E';
	if(aa3=="CME")return 'C';
	if(aa3=="CMT")return 'C';
	if(aa3=="CSB")return 'C';
	if(aa3=="CSD")return 'C';
	if(aa3=="CSE")return 'C';
	if(aa3=="CSO")return 'C';
	if(aa3=="CSP")return 'C';
	if(aa3=="CSS")return 'C';
	if(aa3=="CSW")return 'C';
	if(aa3=="CSX")return 'C';
	if(aa3=="CXM")return 'M';
	if(aa3=="CYG")return 'C';
	if(aa3=="CYM")return 'C';
	if(aa3=="DOH")return 'D';
	if(aa3=="EHP")return 'F';
	if(aa3=="FME")return 'M';
	if(aa3=="FTR")return 'W';
	if(aa3=="GL3")return 'G';
	if(aa3=="H2P")return 'H';
	if(aa3=="HIC")return 'H';
	if(aa3=="HIP")return 'H';
	if(aa3=="HTR")return 'W';
	if(aa3=="HYP")return 'P';
	if(aa3=="KCX")return 'K';
	if(aa3=="LLP")return 'K';
	if(aa3=="LLY")return 'K';
	if(aa3=="LYZ")return 'K';
	if(aa3=="M3L")return 'K';
	if(aa3=="MEN")return 'N';
	if(aa3=="MGN")return 'Q';
	if(aa3=="MHO")return 'M';
	if(aa3=="MHS")return 'H';
	if(aa3=="MIS")return 'S';
	if(aa3=="MLY")return 'K';
	if(aa3=="MLZ")return 'K';
	if(aa3=="MSE")return 'M';
	if(aa3=="NEP")return 'H';
	if(aa3=="NPH")return 'C';
	if(aa3=="OCS")return 'C';
	if(aa3=="OCY")return 'C';
	if(aa3=="OMT")return 'M';
	if(aa3=="OPR")return 'R';
	if(aa3=="PAQ")return 'Y';
	if(aa3=="PCA")return 'Q';
	if(aa3=="PHD")return 'D';
	if(aa3=="PRS")return 'P';
	if(aa3=="PTH")return 'Y';
	if(aa3=="PYX")return 'C';
	if(aa3=="SEP")return 'S';
	if(aa3=="SMC")return 'C';
	if(aa3=="SME")return 'M';
	if(aa3=="SNC")return 'C';
	if(aa3=="SNN")return 'D';
	if(aa3=="SVA")return 'S';
	if(aa3=="TPO")return 'T';
	if(aa3=="TPQ")return 'Y';
	if(aa3=="TRF")return 'W';
	if(aa3=="TRN")return 'W';
	if(aa3=="TRO")return 'W';
	if(aa3=="TYI")return 'Y';
	if(aa3=="TYN")return 'Y';
	if(aa3=="TYQ")return 'Y';
	if(aa3=="TYS")return 'Y';
	if(aa3=="TYY")return 'Y';
	if(aa3=="YOF")return 'Y';
	if(aa3=="FOR")return 'X';
	return 'X';
}
void one23(char aa1,std::string &aa3)
{
	switch(aa1)
	{
	case'A':aa3="ALA";break;case'C':aa3="CYS";break;case'D':aa3="ASP";break;case'E':aa3="GLU";break;
	case'F':aa3="PHE";break;case'G':aa3="GLY";break;case'H':aa3="HIS";break;case'I':aa3="ILE";break;
	case'K':aa3="LYS";break;case'L':aa3="LEU";break;case'M':aa3="MET";break;case'N':aa3="ASN";break;
	case'P':aa3="PRO";break;case'Q':aa3="GLN";break;case'R':aa3="ARG";break;case'S':aa3="SER";break;
	case'T':aa3="THR";break;case'V':aa3="VAL";break;case'W':aa3="TRP";break;case'Y':aa3="TYR";break;
	default:break;
	}
}

struct PDBresidue
{
	string Rn;		//RESIDUE NAME 18-20
	char Ci;		//CHAIN IDENTIFIER 22
	int Rsn;		//RESIDUE SEQ. NO. 23-26
	char Ins;		//CODE FOR INSERTION 27
	SV1 An;			//ATOM NAME 13-16
	FV2 xyz;		//ORTHOGONAL A COORDINATES 31-38;39-46;47-54
	string At;		//ATOM TYPE
};

typedef vector<PDBresidue> PV1;
typedef vector<vector<PDBresidue> > PV2;

class PDBIO
{
public:
	void PDBin(char* PDBfile);	//READ IN PDB STRUCTURE
	void PDBout(char* PDBfile){OutPDB(Pdb,PDBfile);};	//OUTPUT A PDB FILE
	~PDBIO();			//DESTRUCTOR
protected:
	void GetSeq();		//GET SEQUENCE FROM A PDB
	string seq;	//SEQUENCE OF A PDB
	PV1 Pdb;	//THE ORIGINAL PDB INFORMATION
	int Nor;	//NUMBER OF RESIDUE
private:
	void OutPDB(PV1 &pdb,char* PDBfile);//OUTPUT PDB TO A FILE
};
//(1)THE ATOM " OXT" IS NEVER THERE
//(2)ALTERNATE LOCATION ATOMS LARGER THAN 'A' ARE OMITTED
//(3)HYDROGEN ATOMS ARE DELETED
void PDBIO::PDBin(char* PDBfile)
{
	int i;
	PDBresidue rtmp;
	string buf,stmp1,stmp2;
	FV1 xyz;

	ifstream infile;
	infile.open(PDBfile);
	if(!infile){cerr<<"\nCan not open: "<<PDBfile<<endl;exit(0);}
	while(!infile.eof())
	{
		buf.clear();
		getline(infile,buf);
		if(buf.empty())
			break;
		if(buf.substr(0,4)=="END ")
			break;
		if(buf.substr(0,4)=="ATOM")
		{
			if(buf[16]>'A') // Mon: Discard non "A" alternate locations (he should have used a "!=" instead a ">"...)
				continue;
			//if(buf[13]=='H')continue;
			if(buf.substr(12,4)==" OXT") // Mon: OXT's are not considered...
				continue;
			stmp1=buf.substr(22,5); // Mon: Different residue number?
			if(stmp1!=stmp2)
			{
				if(!stmp2.empty()) // Mon: Skip the first time (because stmp2 is empty)
				{
					Pdb.push_back(rtmp); // Mon: Store current residue once a new one has been detected
					rtmp.An.clear();
					rtmp.At.clear();
					rtmp.xyz.clear();
				}
				rtmp.Rn=buf.substr(17,3); // Mon: Store the residue name
				rtmp.Ci=buf[21]; // Mon: Store chain ID
				rtmp.Rsn=atoi(buf.substr(22,4).c_str()); // Mon: Store the residue number (PDB numeration)
				rtmp.Ins=buf[26]; // Mon: Some insertion code ????
				stmp2=stmp1; // Mon: string "=" operator must be overloaded for copy, otherwise memory leakage...
			}			
			rtmp.An.push_back(buf.substr(12,4)); // Mon: Store atom name
			rtmp.At.push_back(buf[13]); // Mon: Store atom type (C,N,O,etc...)
			for(i=30;i<47;i+=8)
				xyz.push_back(atof(buf.substr(i,8).c_str())); // Mon: Read coordinates into "xyz" vector
			rtmp.xyz.push_back(xyz); // Mon: Store "xyz" vector into residue's array of atoms
			xyz.clear();
		}
	};
	infile.close();
	Pdb.push_back(rtmp); // Mon: Store current residue once a new one has been detected
	rtmp.An.clear();
	rtmp.At.clear();
	rtmp.xyz.clear();
	
	Nor=Pdb.size();
	//cout<<"REMARK TotalNoOfResidues  "<<Nor<<endl;
}
void PDBIO::OutPDB(PV1 &pdb,char* PDBfile)
{
	ofstream ofile;
	ofile.open(PDBfile);
	if(!ofile){cerr<<"\nCan not open: "<<PDBfile<<endl;exit(0);}
	ofile<<setiosflags(ios::fixed)<<setprecision(3);
	int i,j,k,n=1;
	ofile<<"MODEL                                                                           \n";
	for(i=0;i<Nor;i++)
	{
		for(j=0;j<(int)pdb[i].An.size();j++)
		{
		ofile<<"ATOM  "<<setw(5)<<n<<" ";
		ofile<<pdb[i].An[j]<<" "<<pdb[i].Rn<<" "<<pdb[i].Ci<<setw(4)<<pdb[i].Rsn<<pdb[i].Ins<<"   ";
		for(k=0;k<3;k++)ofile<<setw(8)<<pdb[i].xyz[j][k];
		ofile<<"  1.00  0.00           "<<pdb[i].At[j]<<"  "<<endl;
		n++;
		}
		if(i==Nor-1) goto TER;
		else
		{
			if(Pdb[i].Ci!=Pdb[i+1].Ci)
			{
TER:		ofile<<"TER   "<<setw(5)<<n<<"      "<<pdb[i].Rn<<" "<<pdb[i].Ci<<setw(4)<<pdb[i].Rsn;
		ofile<<"                                                      \n";
			}
		}
	}
	ofile<<"ENDMDL                                                                          \n";
	ofile.close();
}
void PDBIO::GetSeq()
{
	seq.clear();
	for(int i=0;i<Nor;i++)
	seq.push_back(three21(Pdb[i].Rn));
}
PDBIO::~PDBIO()
{
	Nor=0;
	Pdb.clear();
	seq.clear();
}
#endif
