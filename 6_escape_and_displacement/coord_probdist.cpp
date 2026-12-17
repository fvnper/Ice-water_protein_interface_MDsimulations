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
    int number_of_files=1;
    float srno[100002],comy[100002],comx[100002],comz[100002];
    for(int fnum=1;fnum<=number_of_files;fnum++)
    {
        string basename="coord_lj";
        string filename= basename + ".xvg";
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
        for(int i=0;i<100001;i++)
        {
            srno[i] = comx[i] = comy[i] = comz[i] = 0;
        }
        string dataxfilename1 = "xdata.xvg";
        ofstream q1(dataxfilename1.c_str());
        for(int i=0;i<100001;i++)
        {
            getline(infile,line);
            istringstream is(line);
            is>>srno[i]>>comx[i]>>comy[i]>>comz[i];
            q1<<srno[i]<<"    "<<comx[i]<<endl;
            
        }
     }
return 0;
}
