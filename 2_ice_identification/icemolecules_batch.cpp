#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <math.h>
#include <cmath>
#include <unistd.h>
#include <cstdlib>
#include <bits/ios_base.h>

using namespace std;

int main()
{
    int number_of_files=10;
    float srno[10075],residue[10075],atomno[10075],q6bar[10075],n1[10075],n2[10075];
    float cutoff = 0.4;
    int pointer = 0;
    for(int fnum=0;fnum<=number_of_files;fnum++)
    {
        stringstream numtostring;
        numtostring<<pointer;
        string middlename = numtostring.str();
        string basename="q6b_ncon_1ns_";
        string filename= basename + middlename;
        ifstream infile(filename.c_str());
        if(infile.is_open())
        {
          cout<<filename<<" is open!"<<endl;
        }
        else
        {
            cout<<"error"<<endl;
        }
        string line;
        for(int i=0;i<10075;i++)
        {
            srno[i] = residue[i] = atomno[i] = q6bar[i] = n1[i] = n2[i] = 0;
        }
        for(int i=1;i<2;i++)
        {
            getline(infile,line);
        }
        string dataxfilename1 = "icemolecules_" + middlename + ".dat";
        ofstream q1(dataxfilename1.c_str());
        string dataxfilename2 = "watermolecules_" + middlename + ".dat";
        ofstream q2(dataxfilename2.c_str());
        for(int i=0;i<10075;i++)
        {
            getline(infile,line);
            istringstream is(line);
            is>>srno[i]>>residue[i]>>atomno[i]>>q6bar[i]>>n1[i]>>n2[i];
            if ( q6bar[i] < 0.4)
            {
             q2<<atomno[i]<<"   "<<atomno[i]+1<<"   "<<atomno[i]+2<<"   "<<atomno[i]+3<<"   "<<atomno[i]+4<<endl;                          
            }
            else
            {
             q1<<atomno[i]<<"   "<<atomno[i]+1<<"   "<<atomno[i]+2<<"   "<<atomno[i]+3<<"   "<<atomno[i]+4<<endl;                          
            }
        }
        pointer += 1;
     }
     
return 0;
}
