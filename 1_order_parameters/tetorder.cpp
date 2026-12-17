/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */

/* 
 * File:   main.cpp
 * Author: ashwin
 *
 * Created on 2 May, 2017, 3:29 PM
 */

#include <iostream>
#include <string>
#include <math.h>
#include <cmath>
#include <fstream>
#include <unistd.h>
#include <sstream>
#include <cstdlib>
#include <bits/ios_base.h>

using namespace std;

/************************function prototypes**************************
 * ******************************************************************/
float factorial(int); //Computes the factorial of an integer
float magnitude(float[3]); //computes the magnitude of a vector
string tostring(int i); //converts an integer to string
float tetparameter(float[5][3]);

int main()
{  //===========paths and files====================================
    char *directory = "/home/ashwin/work/pmfcalc/prism/afp3/surface_analysis/mutant/out/";
    //char *directory = "/home/ashwin/work/pmfcalc/prism/afp3/ice/";
    int number_of_files=199;
    int protein_atoms=1002;
    float rcut=0.53;
    //=============Variables==========
    int atnum,atomsCount=1;
    float box[3];
    
    struct Atom
    {
        string id;
        string res;
        string type;
        int    num;
        double x,y,z;
    };
      
    
//==============Reading the file and oxygens of water==========================================

    for(int fnum=0;fnum<=number_of_files;fnum++)
    {
    string trouble="no";
    string numtostring=tostring(fnum);
    string basename="mut";
    string filename= basename+numtostring+".gro";
    cout<<filename<<endl;
    //string filename="waterout.gro";protein_atoms=0;
    int ret;
    ret =chdir(directory);
    ifstream infile(filename.c_str(),ios::in);
    if(infile.is_open())
        {
        cout<<filename<<" file is open!"<<endl;
        }
    else{
        cout<<"error"<<endl;
        }
    int i=0;
    string line;
    int atms;
    getline(infile,line);
    infile>>atms;    
    cout<<"atoms= "<<atms<<endl;
    struct Atom atoms[atms+1];
    string s,temp;
    for (atomsCount=0;atomsCount<=atms;atomsCount++)
        {
        getline(infile,s);
        if (atomsCount!=0)
        {   atoms[atomsCount].id=s.substr(0,5);
            atoms[atomsCount].res=s.substr(5,5);
            atoms[atomsCount].type=s.substr(10,5);
            temp=(s.substr(15,5));
            atoms[atomsCount].num=::atoi(temp.c_str());
            temp=s.substr(20,8);
            atoms[atomsCount].x=::atof(temp.c_str());
            temp=s.substr(28,8);
            atoms[atomsCount].y=::atof(temp.c_str());
            temp=s.substr(36,8);
            atoms[atomsCount].z=::atof(temp.c_str());
            //cout<<atoms[atomsCount].num<<endl;
        }
        }
    infile>>box[0]>>box[1]>>box[2];
    cout<<box[0]<<" "<<box[1]<<" "<<box[2]<<endl;
    /**********************************************************************
     ************Extracting oxygens of water*******************************
     **********************************************************************/
    int n_oxy=(atms-protein_atoms)/5,k=1,nwrong=0;
    float tetparam[n_oxy+1];
    cout<<"oxygens="<<n_oxy<<endl;
    struct Atom oxygens[n_oxy+1];
    for (int atomscount=protein_atoms+1;atomscount<=atms;atomscount++)
        {   int check;            
            if (atomscount>protein_atoms)
            {
                check=(atomscount-protein_atoms)%5;
                if (check==1)
                {
                oxygens[k].id=atoms[atomscount].id;
                oxygens[k].type =atoms[atomscount].type;
                oxygens[k].res=atoms[atomscount].res;
                oxygens[k].num=atoms[atomscount].num;
                oxygens[k].x=atoms[atomscount].x;
                oxygens[k].y=atoms[atomscount].y;
                oxygens[k].z=atoms[atomscount].z;
                }
                else if (check==4)
                {k=k+1;
                }  
            }
        
        }
    float swap,ct,st,cp,q6b[n_oxy+1];
    float d,d1;
    int numneigh=40;
    float vector[n_oxy+1][3];
    float nvec[numneigh][3], cnvec[5][3], distance[numneigh];
    int cneigh[n_oxy+1][5];
    int n_neigh[n_oxy+1];
    int neigh[n_oxy+1][numneigh];
    for (int i=1;i<=n_oxy;i++)
        { n_neigh[i]=0;
        for (int j=1;j<=n_oxy;j++)            
            {   if (i!=j)
                {
                vector[j][0]=oxygens[i].x-oxygens[j].x;
                vector[j][1]=oxygens[i].y-oxygens[j].y;
                vector[j][2]=oxygens[i].z-oxygens[j].z;
                d1=magnitude(vector[j]);
                vector[j][0]=vector[j][0]-nearbyint(vector[j][0]/box[0])*box[0];
                vector[j][1]=vector[j][1]-nearbyint(vector[j][1]/box[1])*box[1];
                vector[j][2]=vector[j][2]-nearbyint(vector[j][2]/box[2])*box[2];
                d=magnitude(vector[j]);
                if (d<=rcut)
                    {   n_neigh[i]++;
                        neigh[i][n_neigh[i]]=j;
                        nvec[n_neigh[i]][0]=vector[j][0];
                        nvec[n_neigh[i]][1]=vector[j][1];
                        nvec[n_neigh[i]][2]=vector[j][2];
                        distance[n_neigh[i]]=d;
                        //cout<<i<<" "<<distance[n_neigh[i]]<<endl;
                    } //end of if d<=rcut                  
                } //end of i!=j if statement
            } //end of j loop
        //cout<<i<<" "<<n_neigh[i]<<endl;

        if (n_neigh[i]>numneigh-1)
        {
            cout<<i<<" "<<"fatal problem! increase size of neighbor array"<<endl;
            trouble="yes";
        }
        for(int nnum=1;nnum<=n_neigh[i];nnum++)
            {
            for (int nnum2=nnum;nnum2<=n_neigh[i];nnum2++)
                {
                if (distance[nnum]>=distance[nnum2])
                    {
                    //cout<<i<<" "<<nnum<<" "<<nnum2<<" "<<n_neigh[i]<<endl;
                    swap=distance[nnum];
                    distance[nnum]=distance[nnum2];
                    distance[nnum2]=swap; 
                    swap=nvec[nnum][0];nvec[nnum][0]=nvec[nnum2][0];nvec[nnum2][0]=swap;
                    swap=nvec[nnum][1];nvec[nnum][1]=nvec[nnum2][1];nvec[nnum2][1]=swap;
                    swap=nvec[nnum][2];nvec[nnum][2]=nvec[nnum2][2];nvec[nnum2][2]=swap;
                    swap=neigh[i][nnum];neigh[i][nnum]=neigh[i][nnum2];neigh[i][nnum2]=swap;
                    }//end of if loop to swap                 
                }//end of inner neighbor loop
            }//end of neighbor loop
        
        
        if (n_neigh[i]>=4)
        {
            for (int nnum=1;nnum<=4;nnum++)
            {
            cnvec[nnum][0]=nvec[nnum][0];
            cnvec[nnum][1]=nvec[nnum][1];
            cnvec[nnum][2]=nvec[nnum][2];
            cneigh[i][nnum]=neigh[i][nnum];
            //cout<<i<<" "<<cneigh[i][nnum]<<endl;                
            }

        tetparam[i]=tetparameter(cnvec);
        }
        if (n_neigh[i]<4)
        {
            cout<<"Increase r-cut value. Neighbors  of "<<i<<"="<<n_neigh[i]<<endl;
            nwrong++;
        }
        //cout<<i<<" "<<tetparam[i]<<endl;
    }//end of oxy loop

    float tetb[n_oxy+1], sumt;
    for (int i=1;i<=n_oxy;i++)
    { 
        sumt=tetparam[i];
        for(int j=1;j<=4;j++)
        {
            sumt=sumt+tetparam[cneigh[i][j]];
        }
        tetb[i]=sumt/5;       
    } 
    ofstream outfile;
    //int sec=fnum+5001;
    //numtostring=tostring(sec);
    string ofilename ="li_1ns_"+numtostring;
    //ofilename="tetparam_water_c++.avg";
    outfile.open(ofilename.c_str(),ios::out);
    if(outfile.is_open())
        {
        cout<<" outfile "<<numtostring<<" is being written!"<<endl;
        }
    else{
        cout<<"error_output"<<endl;
        }
    outfile<<"Sl no>residue_num>atomnum>>li"<<endl;
  for(int i=1;i<=n_oxy;i++)
  {
    outfile<<i<<" "<<" "<<oxygens[i].id<<" "<<oxygens[i].num<<" "<<tetb[i]<<endl;    
  }
  outfile<<nwrong<<" "<<trouble<<endl;  
  outfile.close();
  cout<<"fnum "<<fnum<<"."<<nwrong<<" molecules may have wrong li values."<<endl;  
  }//end of loop over files  
  return 0;
} //end of main function

 /**********************************************************************
  *=================Functions To be Called==============================
  **********************************************************************/

// Magnitude of e vector
float magnitude(float vector[3])
{
    float mag;
    mag=pow(vector[0],2.0)+pow(vector[1],2.0)+pow(vector[2],2.0);
    mag=sqrt(mag);
    return mag;
}

string tostring(int count)
{
    ostringstream s;
    s << count;
    return s.str();
}

float factorial(int n)
{
  return (n == 1 || n == 0) ? 1 : factorial(n - 1) * n;
}

/***************************************************************
 ************tetp function**********************************
 ***************************************************************/


float tetparameter(float vec[5][3])
{
    float l1[3], l2[3], l3[3],l4[3],l5[3],l6[3],l[6], tetp=0.0,denom,numer;
    l1[0]=vec[1][0]-vec[2][0];l1[1]=vec[1][1]-vec[2][1];l1[2]=vec[1][2]-vec[2][2];
    l2[0]=vec[2][0]-vec[3][0];l2[1]=vec[2][1]-vec[3][1];l2[2]=vec[2][2]-vec[3][2];
    l3[0]=vec[3][0]-vec[4][0];l3[1]=vec[3][1]-vec[4][1];l3[2]=vec[3][2]-vec[4][2];
    l4[0]=vec[1][0]-vec[3][0];l4[1]=vec[1][1]-vec[3][1];l4[2]=vec[1][2]-vec[3][2];
    l5[0]=vec[1][0]-vec[4][0];l5[1]=vec[1][1]-vec[4][1];l5[2]=vec[1][2]-vec[4][2];
    l6[0]=vec[2][0]-vec[4][0];l6[1]=vec[2][1]-vec[4][1];l6[2]=vec[2][2]-vec[4][2];
    l[0]=magnitude(l1);l[1]=magnitude(l2);l[2]=magnitude(l3);l[3]=magnitude(l4);
    l[4]=magnitude(l5);l[5]=magnitude(l6);
    denom=0;numer=0;
    for (int i=0;i<6;i++)
    {
        denom=denom+pow(l[i],2.0);
        for(int j=0;j<6;j++)
        {
            if (i!=j)
            {
                numer=numer+pow((l[i]-l[j]),2.0);
            }
        }
    }
    numer=numer*6.0;
    denom=denom*15.0;
    tetp=numer/denom;      
    return tetp;
}