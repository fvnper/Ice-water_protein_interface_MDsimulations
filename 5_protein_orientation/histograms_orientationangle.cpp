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
    int ltime = 30000;
    int htime = 50001;
    int nbins = 20;
    int diff  = htime - ltime; 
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
        string dataxfilename = "angle" + middlename + ".50.xvg";
        ofstream q(dataxfilename.c_str());
        for(int i=0;i<50001;i++)
        {
            getline(infile,line);
            istringstream is(line);
            is>>time[i]>>theta[i];
            if( i > ltime && i < htime)
            {
                q<<"   "<<time[i] <<"        "<<theta[i]<<endl;
            }
        }
	float *timenew = new float[diff];
        float *thetanew = new float[diff];
        ifstream o(dataxfilename.c_str());
        for(int i=0;i<diff - 1;i++)
        {
            getline(o,line);
            istringstream is(line);
            is>>timenew[i]>>thetanew[i];
            //cout<<timenew[i]<<"   "<<distxnew[i]<<endl;
        }
        float min = thetanew[0];
        float max = thetanew[0];
        cout<<min<<"   "<<max<<endl;
        for(int i=0;i<diff - 1;i++)
        {
            if(thetanew[i] > max)
            {
                max = thetanew[i];
            }
            if(thetanew[i] < min)
            {
                min = thetanew[i];
            }
        }
        cout<<min<<"  "<<max<<endl;
        float lb = min - 3;
        float ub = max + 3;
        float binsize = (ub - lb)/nbins;
        cout<<binsize<<endl;
        int *bins = new int[nbins];
        float midbin;
        string binfilename = "bin" + middlename + ".50.xvg";
        ofstream t(binfilename.c_str());
        for(int i=0;i<nbins;i++)
        {
            bins[i] = 0;
        }
	int count = 0;
        for(int k=0;k<nbins;k++)
        {
            midbin = (binsize * (k + 0.5)) + lb;
            for(int i=0;i<diff - 1;i++)
            {
                if(thetanew[i] <= lb + (binsize*(k+1)) && thetanew[i] > lb + (binsize * k))
                {
                    bins[k] += 1;
	            count += 1;
                }
            }
            t<<"  "<<midbin<<"   "<<bins[k]<<endl;
        }
	if(count != diff-1)
        {
              cout<<count<<"  total counts wrong!!!"<<endl<<endl<<endl;
        }
	else
        {
	      cout<<count<<"  count ohk!!!"<<endl<<endl<<endl;
        }
        pointer += 0.025;
    }
    return 0;
}
