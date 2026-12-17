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

using namespace std;

int main()
{
  int number_of_files=1;
  int liqwater = 4000;
  float** surface_water = new float*[number_of_files + 1];
  for(int i=0; i< (number_of_files + 1); i++)
  {
     surface_water[i] = new float[1000];
  }
  for(int fnum=1;fnum<=number_of_files;fnum++)
  {
      string numtostring;
      stringstream convert;
      convert<<fnum;
      numtostring = convert.str();
      string basename_in="conf";
      string filename_in = "conf_100.gro";
      //string filename_in= basename_in + numtostring + ".gro";
      ifstream infile(filename_in.c_str(),ios::in);
      if(infile.is_open())
      {
          cout<<filename_in<<" file is open!"<<endl;
      }
      else
      {
          cout<<"error"<<endl;
      }
      string line,type[20000],atomno[20000];
      string atomtype[20000];
      string p;
      float rx[20000],ry[20000],rz[20000];
      float rxij,ryij,rzij,dist;
      getline(infile,line);
      getline(infile,line);
      for(int i=0;i<(5 * liqwater);i++)
      {
          getline(infile,line);
          istringstream is(line);
          if(i<10000)
          {
            is>>type[i]>>atomtype[i]>>atomno[i]>>rx[i]>>ry[i]>>rz[i];
            //cout<<type[i]<<" "<<atomtype[i]<<" "<<atomno[i]<<" "<<rx[i]<<" "<<ry[i]<<" "<<rz[i]<<endl;
          }
          else
          {
            is>>type[i]>>atomtype[i]>>rx[i]>>ry[i]>>rz[i];
            p = atomtype[i];
            atomno[i] = p.substr(p.size() - 5);
            //cout<<type[i]<<" "<<atomtype[i]<<" "<<atomno[i]<<" "<<rx[i]<<" "<<ry[i]<<" "<<rz[i]<<endl;
          }
      }

       //finding the water molecules near the interface
       int surface_water = 0;
       float rxsurf[2000],rysurf[2000],rzsurf[2000];
       //int surface_water = 0;
       for(int i=0;i<liqwater;i++)
       {
          //cout<<atomtype[i]<<" "<<i<<endl;
          if(rx[i] < 3.6 || rx[i] > 5.67 )
	  {
	       //cout<< rx[i]<< endl;
	       rxsurf[surface_water] = rx[i];
	       rysurf[surface_water] = ry[i];
	       rzsurf[surface_water] = rz[i];
               surface_water += 1;
	  }
          i += 4;
       }
       //cout<< surface_water <<endl;

       ofstream outfile_liqwater;
       string basename_out = "surface_water_";
       string filename_out = basename_out + numtostring + ".xvg";
       outfile_liqwater.open(filename_out.c_str(),ios::out);
       if(outfile_liqwater.is_open())
       {
        cout<<"outfile "<<numtostring<<" is being written!"<<endl;
       }
       else
       {
         cout<<"error_output"<<endl;
       }

       //Calculating the triple O-O-O angle between the water molecules on the IBS-plane
       float** vecx = new float*[surface_water];
       for(int i=0; i<surface_water; i++)
       {
          vecx[i] = new float[50];
       }
       float** vecy = new float*[surface_water];
       for(int i=0; i<surface_water; i++)
       {
          vecy[i] = new float[50];
       }
       float** vecz = new float*[surface_water];
       for(int i=0; i<surface_water; i++)
       {
          vecz[i] = new float[50];
       }
       float rx12,ry12,rz12,rx32,ry32,rz32,mag12,mag32,dotpro;
       double theta;
       int* neighbour = new int[surface_water];
       for (int i=0; i<surface_water; i++)
       {
	  //cout<< i <<endl;
          int k = 0;
          for (int j=0;j<surface_water; j++)
          {
             //cout<<j<<endl;
             if (j != i)
             {
                 rxij = rxsurf[i] - rxsurf[j];
           	 ryij = rysurf[i] - rysurf[j];
           	 rzij = rzsurf[i] - rzsurf[j];
           	 dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
          	 if(i == 0)
		 {
		 //cout<<dist<<endl;
		 }
           	if(dist < 0.35)
                {
                    vecx[i][k] = rxsurf[j];
                    vecy[i][k] = rysurf[j];
                    vecz[i][k] = rzsurf[j];
                    k += 1;
		   // cout<<k<<endl;
                }
             }
          }
          neighbour[i] = k;
          //cout<< neighbour[i] <<endl;
       }

       for(int i=0; i< surface_water; i++)
       {
           //cout<< i<< endl;
           for(int j=0;j < neighbour[i]; j++)
           {
               for(int s=j+1;s < neighbour[i]; s++)
               {
                    rx12 = vecx[i][j] - rxsurf[i];
                    ry12 = vecy[i][j] - rysurf[i];
		    rz12 = vecz[i][j] - rzsurf[i];
                    mag12 = sqrt(pow(rx12,2)+pow(ry12,2)+pow(rz12,2));
                    rx32 = vecx[i][s] - rxsurf[i];
		    ry32 = vecy[i][s] - rysurf[i];
		    rz32 = vecz[i][s] - rzsurf[i];
                    mag32 = sqrt(pow(rx32,2)+pow(ry32,2)+pow(rz32,2));
                    dotpro = (rx12 * rx32) + (ry12 * ry32) + (rz12 * rz32);
                    theta = acos(dotpro / (mag12 * mag32)) * (180/(4 * atan(1)));
                    //cout<< theta <<endl;
                    outfile_liqwater<< theta<< endl;
               }
           }
       }
    }
  return 0;
}

