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
    //cout<<"san"<<endl;
    int number_of_files=1;
    float srno[10075],atomno[10075],q6bar[10075],n1[10075],n2[10075];
    int residue[10075];
    string srno2[10075],type[10075];
    float atomno2[10075],x[10075],y[10075],z[10075];
    int residue2[10075];
    float cutoff = 0.4;
    int pointer = 0;

    for(int fnum=0;fnum<number_of_files;fnum++)
    {
        stringstream numtostring;
        numtostring<<pointer;
        //string middlename = numtostring.str();
        //string basename="q6b_";
        //string basename1="conf_";
        string filename = "q6b_0";
        string filename1 = "conf_0.gro";
        ifstream infile(filename.c_str());
        ifstream infile1(filename1.c_str());
        if(infile1.is_open())
        {
          cout<<filename1<<" is open!"<<endl;
        }
        else
        {
            cout<<"error"<<endl;
        }
        string line;
        for(int i=0;i<10075;i++)
        {
            srno[i] = residue[i] = atomno[i] = q6bar[i] = n1[i] = n2[i] = 0;
            residue2[i] = atomno2[i] = x[i] = y[i] = z[i] =  0;
        }
        for(int i=1;i<2;i++)
        {
            getline(infile,line);
        }
        for(int i=1;i<1005;i++)
        {
            getline(infile1,line);
            //cout<<line<<endl;
        }

        for(int j=0;j<50370;j++)
        {
            int k = j/5;
            getline(infile1,line);
            istringstream is1(line);
            if(k > 1799 )
            {
                is1>>srno2[k]>>type[k]>>x[k]>>y[k]>>z[k];
                //cout<<x[k]<<endl;
            }
            else
            {
                is1>>srno2[k]>>type[k]>>atomno2[k]>>x[k]>>y[k]>>z[k];
                //cout<<x[k]<<endl;
            }
            string p = srno2[k];
            string sr = p.substr(0,p.length()-3);
            stringstream geek(sr);
            geek>>residue2[k];
            //cout<<residue2[k]<<"  "<<atomno2[k]<<"     "<<x[k]<<"    "<<y[k]<<"    "<<z[k]<<endl;
            /*if ( q6bar[i] < 0.4)
            {
             //q2<<atomno[i]<<"   "<<atomno[i]+1<<"   "<<atomno[i]+2<<endl;
            }
            else
            {
             q1<<atomno[i]<<"   "<<atomno[i]+1<<"   "<<atomno[i]+2<<endl;
            }*/
         //cout<<j<<endl;
         getline(infile1,line);
         getline(infile1,line);
         getline(infile1,line);
         getline(infile1,line);
         j +=4;
        }
        string dataxfilename1 = "icemolecules_0.dat";
        ofstream q1(dataxfilename1.c_str());
        //string dataxfilename2 = "watermolecules_" + middlename + ".dat";
        //ofstream q2(dataxfilename2.c_str());
        for(int i=0;i<10074;i++)
        {
            getline(infile,line);
            istringstream is(line);
            is>>srno[i]>>residue[i]>>atomno[i]>>q6bar[i]>>n1[i]>>n2[i];
            //cout<<srno[i]<<residue[i]<<atomno[i]<<endl;
            if ( q6bar[i] < 0.4)
            {
             //q2<<atomno[i]<<"   "<<atomno[i]+1<<"   "<<atomno[i]+2<<endl;
            }
            else
            {
             for(int k=0;k<10074;k++)
             {
                 if(residue2[k] == residue[i])
                 {
                     if(x[k] < (6.76 + 0.5))
                     {
                       q1<<atomno[i]<<"   "<<atomno[i]+1<<"   "<<atomno[i]+2<<endl;
                       //cout<<atomno[i]<<"   "<<atomno[i]+1<<"   "<<atomno[i]+2<<endl;
                     }
                 }
             }

             //cout<<residue[i]<<endl;
            }
            //cout<<i<<endl;
        }
        pointer += 1;
     }

return 0;
}
