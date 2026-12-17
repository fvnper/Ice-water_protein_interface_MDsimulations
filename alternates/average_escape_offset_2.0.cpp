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
    int number_of_files=40;
    float time[5001],x[5001],y[5001],z[5001],sumx[5001],avgdis[5001];
    int pointer = 1;
    for(int i=0;i<5001;i++)
    {
        sumx[i] = 0;
    }

    for(int fnum=1;fnum<=number_of_files;fnum++)
    {

        stringstream numtostring;
        numtostring<<pointer;
        string name = numtostring.str();
        string filename = name + ".xvg";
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
        for(int i=1;i<18;i++)
        {
            getline(infile,line);
            //cout<<line<<endl;;
        }
        for(int i=0;i<5001;i++)
        {
            time[i] = x[i] = y[i] = z[i] = 0.0;
        }

        for(int i=0;i<5001;i++)
        {
            getline(infile,line);
            istringstream is(line);
            is>>time[i]>>x[i]>>y[i]>>z[i];
            //cout<< time[i]<<"    "<<x[i]<<"   "<<y[i]<<"   "<<z[i]<<endl;
            sumx[i] += x[i];
        }
        pointer += 1;
    }

    string dataxfilename = "avg_displacement.txt";
    ofstream q(dataxfilename.c_str());
    for(int i=0; i<5001; i++)
    {
        cout<<sumx[0]<<endl;
        avgdis[i] = (sumx[i]/40) - 2.0;
        q<<avgdis[i]<<endl;
    }
return 0;
}
