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
    int number_of_files=20;
    float time[5002],distx[5002],disty[5002],distz[5002];
    float pointer = 1;
    float ldistance = 0.825;
    float hdistance = 3.500;
    int nbins = 20;
    float diff  = (hdistance - ldistance) / nbins; 
    int** time_count = new int*[number_of_files + 1];
    for(int i=0; i< (number_of_files + 1); i++)
    {
        time_count[i] = new int[nbins + 1];
    }
    int* count = new int[nbins + 1];
    for(int i=0;i<nbins + 1;i++)
    {
      count[i] = 0;
    }
    for(int j=1;j<=number_of_files;j++)
    {
    	for(int i=0;i<nbins + 1;i++)
    	{
     	   time_count[j][i] = 0;
    	}
    }
    for(int fnum=1;fnum<=number_of_files;fnum++)
    {
        stringstream numtostring;
        numtostring<<pointer;
        string middlename = numtostring.str();
        string basename="distall_";
        string filename= basename + middlename + ".xvg";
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
        for(int i=0;i<5002;i++)
        {
            time[i] = distx[i] = disty[i] = distz[i] = 0;
        }
        for(int i=1;i<16;i++)
        {
            getline(infile,line);
        }
        string dataxfilename = "x_coord_" + middlename + ".xvg";
        ofstream q(dataxfilename.c_str());
        for(int i=0;i<5002;i++)
        {
            getline(infile,line);
            istringstream is(line);
            is>>time[i]>>distx[i]>>disty[i]>>distz[i];
            q<<"   "<<time[i] <<"        "<<distx[i]<<endl;
        }
        
        for(int j=0;j<=nbins;j++)
        {
          int k = 0;
          for(int i=0;i<5002;i++)
          {   
            if(k == 0)
            {   
              	if(distx[i] < (ldistance + (j*diff) + 0.001 ) && distx[i] > (ldistance + (j*diff) - 0.001))
            	{
                    cout<<time[i]<<"   "<<j<<"   "<<(ldistance + (j*diff))<<endl;
                    time_count[fnum][j] += time[i];
                    count[j] += 1;
                    k = k + 1;                
                }
            }
          }
        }       
    pointer += 1;
    }
    int* time_sum = new int[nbins + 1];
    for(int j = 0;j <=nbins;j++)
    {
        time_sum[j] = 0;
    }
    for(int j=0;j<=nbins;j++)
    {
      for(int i=1;i<=number_of_files;i++)
      {
        time_sum[j] += time_count[i][j];        
      }
      time_sum[j] /= count[j];
      cout<<time_sum[j]<<endl;
    } 
    return 0;
}
