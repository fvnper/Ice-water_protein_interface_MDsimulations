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
  int number_of_files=10000;
  float** IBS = new float*[number_of_files + 1];
  for(int i=0; i< (number_of_files + 1); i++)
  {
     IBS[i] = new float[500];
  }
  float** nonIBS = new float*[number_of_files + 1];
  for(int i=0; i<number_of_files + 1; i++)
  {
     nonIBS[i] = new float[500];
  }
  for(int fnum=0;fnum<=number_of_files;fnum++)
  {
      string numtostring;
      stringstream convert;
      convert<<fnum;
      numtostring = convert.str();
      string basename="conf_";
      string filename_in= basename + numtostring + ".gro";
      ifstream infile(filename_in.c_str(),ios::in);
      if(infile.is_open())
      {
          cout<<filename_in<<" file is open!"<<endl;
      }
      else
      {
          cout<<"error"<<endl;
      }
      int n = 31002;
      string line,type[31002],atomno[31002];
      //atomno[30998];
      string atomtype[31002];
      string p;
      float rx[31002],ry[31002],rz[31002];
      float rxij,ryij,rzij,dist;
      getline(infile,line);
      getline(infile,line);
      for(int i=0;i<n;i++)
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

       //finding the water molecules on the IBS and non-IBS surface of AFP
       int k_IBS = 0;
       int k_nonIBS = 0;
       for(int i=1002;i<30998;i++)
       {
          //cout<<atomtype[i]<<" "<<i<<endl;
          for(int j=0;j<1002;j++)
          {
    	      if(type[j] == "19LEU" || type[j] == "20VAL" || type[j] == "18ASN" || type[j] == "42SER" ||
     	      type[j] == "41VAL" || type[j] == "9GLN" || type[j] == "12PRO" || type[j] == "16ALA" || type[j] == "21MET" ||
     	      type[j] == "15THR" || type[j] == "44GLN" || type[j] == "13ILE" || type[j] == "14ASN" || type[j] == "61LYS")
    	      {
                  if(atomtype[j].substr(0) != "H")
                  {
      	   		rxij = rx[i] - rx[j];
           		ryij = ry[i] - ry[j];
           		rzij = rz[i] - rz[j];
           		dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           		//cout<<dist<<endl;
           		if(dist < 0.45)
           		{
                   	   if(k_IBS > 0)
                   	   {
                      		if(i != IBS[fnum][k_IBS - 1])
                                {
                                     IBS[fnum][k_IBS] = i;
                   	             //cout<<IBS[fnum][k_IBS]<<"   "<<dist<<"   "<<rx[i]<<endl;
                   	             k_IBS += 1;
                                }
                           }
                           else
                           {
                                IBS[fnum][k_IBS] = i;
                                //cout<<IBS[fnum][k_IBS]<<"   "<<dist<<"   "<<rx[i]<<endl;
                                k_IBS += 1;
                           }
                        }
                  }
    	      }
              else
              {
                  if(atomtype[j].substr(0) != "H")
                  {
      	   	        rxij = rx[i] - rx[j];
           	        ryij = ry[i] - ry[j];
           	        rzij = rz[i] - rz[j];
           	        dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           	        //cout<<dist<<endl;
           	        if(dist < 0.3)
           	        {
             	              if(k_nonIBS > 0)
                              {
                                    if(i != nonIBS[fnum][k_nonIBS - 1])
                                    {
                         		nonIBS[fnum][k_nonIBS] = i;
                   	 		//cout<<nonIBS[fnum][k_nonIBS]<<endl;
                   	 		k_nonIBS += 1;
                      		    }
                   	      }
                              else
                              {
                      		    nonIBS[fnum][k_nonIBS] = i;
                      		    //cout<<nonIBS[fnum][k_nonIBS]<<endl;
                      		    k_nonIBS += 1;
                              }
           	        }
                  }
              }
          }
          i += 4;
       }
       //cout<<fnum<<"    "<<k_IBS<<"    "<<k_nonIBS<<endl;
       ofstream outfile_IBS;
       string oIBSfilename ="IBS_" + numtostring + ".xvg";
       outfile_IBS.open(oIBSfilename.c_str(),ios::out);
       if(outfile_IBS.is_open())
       {
        cout<<"outfile "<<numtostring<<" is being written!"<<endl;
       }
       else
       {
         cout<<"error_output"<<endl;
       }
       ofstream outfile_nonIBS;
       string ononIBSfilename ="nonIBS_" + numtostring + ".xvg";
       outfile_nonIBS.open(ononIBSfilename.c_str(),ios::out);
       if(outfile_nonIBS.is_open())
       {
        cout<<"outfile "<<numtostring<<" is being written!"<<endl;
       }
       else
       {
         cout<<"error_output"<<endl;
       }



       //Calculating the triple O-O-O angle between the water molecules on the IBS-plane
       float** vecx_IBS = new float*[k_IBS];
       for(int i=0; i<k_IBS; i++)
       {
          vecx_IBS[i] = new float[100];
       }
       float** vecy_IBS = new float*[k_IBS];
       for(int i=0; i<k_IBS; i++)
       {
          vecy_IBS[i] = new float[100];
       }
       float** vecz_IBS = new float*[k_IBS];
       for(int i=0; i<k_IBS; i++)
       {
          vecz_IBS[i] = new float[100];
       }
       float rx12,ry12,rz12,rx32,ry32,rz32,mag12,mag32,dotpro;
       double theta;
       int countIBS[k_IBS];
       for (int i=0; i< k_IBS; i++)
       {
          int p = IBS[fnum][i];
          int k = 0;
          for (int j=0; j< k_IBS; j++)
          {
             if (j != i)
             {
                int q = IBS[fnum][j];
                rxij = rx[p] - rx[q];
           		ryij = ry[p] - ry[q];
           		rzij = rz[p] - rz[q];
           		dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           		//cout<<dist<<endl;
           		if(dist < 0.35)
                {
                    vecx_IBS[i][k] = rx[q];
                    vecy_IBS[i][k] = ry[q];
                    vecz_IBS[i][k] = rz[q];
                    k += 1;
                }
             }
          }
           countIBS[i] = k;
           //cout<<count[i]<<endl;
       }
       for(int i=0; i< k_IBS; i++)
       {
           int p = IBS[fnum][i];
           for(int j=0;j < countIBS[i]; j++)
           {
               for(int s=j+1;s < countIBS[i]; s++)
               {
                    rx12 = vecx_IBS[i][j] - rx[p];
                    ry12 = vecy_IBS[i][j] - ry[p];
                    rz12 = vecz_IBS[i][j] - rz[p];
                    mag12 = sqrt(pow(rx12,2)+pow(ry12,2)+pow(rz12,2));
                    rx32 = vecx_IBS[i][s] - rx[p];
                    ry32 = vecy_IBS[i][s] - ry[p];
                    rz32 = vecz_IBS[i][s] - rz[p];
                    mag32 = sqrt(pow(rx32,2)+pow(ry32,2)+pow(rz32,2));
                    dotpro = (rx12 * rx32) + (ry12 * ry32) + (rz12 * rz32);
                    theta = acos(dotpro / (mag12 * mag32)) * (180/(4 * atan(1)));
                    outfile_IBS<< theta<< endl;
               }
           }
       }

       //Calculating the triple O-O-O angle between the water molecules on the nonIBS-plane
       float** vecx_nonIBS = new float*[k_nonIBS];
       for(int i=0; i<k_nonIBS; i++)
       {
          vecx_nonIBS[i] = new float[100];
       }
       float** vecy_nonIBS = new float*[k_nonIBS];
       for(int i=0; i<k_nonIBS; i++)
       {
          vecy_nonIBS[i] = new float[100];
       }
       float** vecz_nonIBS = new float*[k_nonIBS];
       for(int i=0; i<k_nonIBS; i++)
       {
          vecz_nonIBS[i] = new float[100];
       }
       //float rx12,ry12,rz12,rx32,ry32,rz32,mag12,mag32,dotpro;
       //double theta;
       int countnonIBS[k_nonIBS];
       for (int i=0; i< k_nonIBS; i++)
       {
          int p = nonIBS[fnum][i];
          int k = 0;
          for (int j=0; j< k_nonIBS; j++)
          {
             if (j != i)
             {
                int q = nonIBS[fnum][j];
                rxij = rx[p] - rx[q];
           		ryij = ry[p] - ry[q];
           		rzij = rz[p] - rz[q];
           		dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           		//cout<<dist<<endl;
           		if(dist < 0.35)
                {
                    vecx_nonIBS[i][k] = rx[q];
                    vecy_nonIBS[i][k] = ry[q];
                    vecz_nonIBS[i][k] = rz[q];
                    k += 1;
                }
             }
          }
           countnonIBS[i] = k;
           //cout<<count[i]<<endl;
       }
       for(int i=0; i< k_nonIBS; i++)
       {
           int p = nonIBS[fnum][i];
           for(int j=0;j < countnonIBS[i]; j++)
           {
               for(int s=j+1;s < countnonIBS[i]; s++)
               {
                    rx12 = vecx_nonIBS[i][j] - rx[p];
                    ry12 = vecy_nonIBS[i][j] - ry[p];
                    rz12 = vecz_nonIBS[i][j] - rz[p];
                    mag12 = sqrt(pow(rx12,2)+pow(ry12,2)+pow(rz12,2));
                    rx32 = vecx_nonIBS[i][s] - rx[p];
                    ry32 = vecy_nonIBS[i][s] - ry[p];
                    rz32 = vecz_nonIBS[i][s] - rz[p];
                    mag32 = sqrt(pow(rx32,2)+pow(ry32,2)+pow(rz32,2));
                    dotpro = (rx12 * rx32) + (ry12 * ry32) + (rz12 * rz32);
                    theta = acos(dotpro / (mag12 * mag32)) * (180/(4 * atan(1)));
                    outfile_nonIBS<< theta<< endl;
               }
           }
       }

       }

  return 0;
}

