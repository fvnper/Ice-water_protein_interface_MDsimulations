#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <math.h>
#include <cstdlib>
#include <bits/ios_base.h>
#include <unistd.h>
#include <cmath>
//#include "libxl.h"

//using namespace libxl;
using namespace std;

int main()
{
  int number_of_files=5000;
  float** theta = new float*[number_of_files + 1];
  for(int i=0; i<=number_of_files; i++)
  {
       theta[i] = new float[1000];
  }
  float totatbindata[50];
  for(int i =0;i<50;i++)
  {
      totatbindata[i] = 0;
  }
  float** bindata = new float*[number_of_files + 1];
  for(int i=0; i< (number_of_files + 1); i++)
  {
       bindata[i] = new float[50];
  }
  for(int i=0;i<=number_of_files;i++)
  {
      for(int j=0;j<50;j++)
      {
          bindata[i][j] = 0;
      }
  }
  int bins = 50;
  float mintheta = 0;
  float maxtheta = 180;
  float binsize = (maxtheta - mintheta)/bins;
  float midbin;
  for(int fnum=0;fnum<=number_of_files;fnum++)
  {
      string numtostring;
      stringstream convert;
      convert<<fnum;
      numtostring = convert.str();
      string basename="IBS_";
      string filename_in= basename + numtostring+".xvg";
      ifstream infile(filename_in.c_str(),ios::in);
      if(infile.is_open())
      {
          cout<<filename_in<<" file is open!"<<endl;
      }
      else
      {
          cout<<"error"<<endl;
      }
      string line,angle;
      double thetavalue[1000];
      int* totnum = new int [number_of_files];
      for(int i=0;i<=number_of_files;i++)
      {
           totnum[i] = 0;
      }
      for(int i=0;i<1000;i++)
      {
          getline(infile,line);
          if(line.empty())
          {
              break;
          }
          istringstream is(line);
          is>>angle;
          thetavalue[i] = (double)atof(angle.c_str());
          //cout<<value<<endl;
          totnum[fnum] += 1;
          //cout<< totnum <<endl;
      }
      cout << totnum[fnum] << endl;

      //cout<<binsize<<endl;
      for(int k=1;k<=bins;k++)
      {
         midbin = ((binsize * k) + (binsize *(k-1))) / 2 + mintheta;
         for(int i=0;i<totnum[fnum];i++)
         {
           if(thetavalue[i] <= mintheta + (binsize*k) && thetavalue[i] > mintheta + (binsize * (k-1)))
           {
              bindata[fnum][k-1] = bindata[fnum][k-1] + 1;
           }
         }
         totatbindata[k-1] += bindata[fnum][k-1];
         //cout<<"  "<<midbin<<"   "<<bindata[fnum][k-1]<<endl;
      }
  }

  ofstream o;
  o.open("OOO_IBS.xvg");
  for(int i=0;i<50;i++)
  {
      midbin = ((binsize * (i+1)) + (binsize *(i))) / 2 + mintheta;
      o<<"  "<<midbin<<"   "<<totatbindata[i] / ( number_of_files + 1) <<endl;
  }
  o.close();
  return 0;
  }
