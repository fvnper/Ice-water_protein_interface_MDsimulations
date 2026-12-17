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
    int number_of_files=40;
    float time[50002],theta[50002];
    float pointer = 0.7;
    int itime = 10000;
    int ftime = 50000;
    for(int fnum=1;fnum<=number_of_files;fnum++)
    {
        stringstream numtostring;
        numtostring<<pointer;
        string middlename = numtostring.str();
        string basename="angledist";
        string filename= basename + middlename + ".50.xvg";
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
        for(int i=0;i<50001;i++)
        {
            time[i] = theta[i] = 0;
        }
        string dataxfilename = "timecorrelation" + middlename + ".50.xvg";
        ofstream q(dataxfilename.c_str());
        for(int i=0;i<50001;i++)
        {
            getline(infile,line);
            istringstream is(line);
            is>>time[i]>>theta[i];            
        }
	 
        //autocorrelation of the data
	int tdiffmax = ( ftime - itime ) / 2;
	float *autocorrelation = new float[tdiffmax + 1];
	for(int i=0;i<tdiffmax;i++)
	{
	   autocorrelation[i] = 0;  
        }	
	for(int i=0;i<=tdiffmax;i++)
        {
	   int count = 0;
           for(int j=0;j<50001;j++)
	   {
	     for(int k=0;k<50001;k++)
	     {
                if((k - j) == i)
		{
		   autocorrelation[i] += theta[j] * theta[k];
		   count += 1;
                } 
             }
           }         
	   q<<"    "<< i <<"       "<<autocorrelation[i]<<endl;
	   cout<< autocorrelation[i]/count <<endl; 
	}
        pointer += 0.025;
    }
    return 0;
}
