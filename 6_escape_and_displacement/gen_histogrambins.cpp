#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
//#include "libxl.h"   // unused Excel library, disabled so the file compiles

//using namespace libxl;
using namespace std;

int main()
{
  ifstream o;
  o.open("1.7(2).xvg");
  ofstream q;
  q.open("bin1.7(2).data");
  string line;
  int nbins = 20;
  float time[3001],distx[3001];
  for(int i=0;i<3000;i++)
  {
    getline(o,line);
    istringstream is(line);
    is>>time[i]>>distx[i];
    //cout<<time[i]<<"   "<<distx[i]<<endl;
  }
  //cout<<time[2999]<<"  "<<distx[2999]<<endl;
  float min = distx[0];
  float max = distx[0];
  cout<<min<<"   "<<max<<endl;
  for(int i=0;i<3000;i++)
  {
     if(distx[i] > max)
     {
       max = distx[i];
     }
     if(distx[i] < min)
     {
       min = distx[i];
     }
  }
  cout<<min<<"  "<<max<<endl;
  float lb = min - 0.05;
  float ub = max + 0.05;
  float binsize = (ub - lb)/nbins;
  cout<<binsize<<endl;
  int bins[20];
  float midbin;
  for(int i=0;i<nbins;i++)
  {
    bins[i] = 0;
  }
  for(int k=1;k<=nbins;k++)
  {
    midbin = ((binsize * k) + (binsize *(k-1))) / 2 + lb;
    for(int i=0;i<3000;i++)
    {
      if(distx[i] <= lb + (binsize*k) && distx[i] > lb + (binsize * (k-1)))
      {
         bins[k-1] = bins[k-1] + 1;
      }
    }
    q<<"  "<<midbin<<"   "<<bins[k-1]<<endl;
  }
  o.close();
  q.close();
  return 0;
  }
