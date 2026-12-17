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
  int number_of_files=10;
  int donor_IBS[50],acceptor_IBS[50],hydrogen_IBS[50];
  int hbonds_IBS;
  int donor_nonIBS[100],acceptor_nonIBS[100],hydrogen_nonIBS[100];
  int hbonds_nonIBS;
  for(int fnum=0;fnum<=number_of_files;fnum++)
  {
      string numtostring;
      stringstream convert;
      convert<<fnum;
      numtostring = convert.str();
      string basename1="conf_272_";
      string filename1= basename1+numtostring+".gro";
      ifstream infile1(filename1.c_str(),ios::in);
      if(infile1.is_open())
      {
          cout<<filename1<<" file is open!"<<endl;
      }
      else
      {
          cout<<"error"<<endl;
      }
      string basename2="icemolecules_";
      string filename2= basename2+numtostring+".dat";
      ifstream infile2(filename2.c_str(),ios::in);
      if(infile2.is_open())
      {
          cout<<filename2<<" file is open!"<<endl;
      }
      else
      {
          cout<<"error"<<endl;
      }
      string basename3="watermolecules_";
      string filename3= basename3+numtostring+".dat";
      ifstream infile3(filename3.c_str(),ios::in);
      if(infile3.is_open())
      {
          cout<<filename3<<" file is open!"<<endl;
      }
      else
      {
          cout<<"error"<<endl;
      }
       int n = 51373;
       string line,type[51373],atomtype[51373];
       string atomno[51373],p;
       float rx[51373],ry[51373],rz[51373],vx[51373],vy[51373],vz[51373];
       getline(infile1,line);
       getline(infile1,line);
       for(int i=1;i<n;i++)
       {
          getline(infile1,line);
          istringstream is(line);
          if(i<10000)
          {
              is>>type[i]>>atomtype[i]>>atomno[i]>>rx[i]>>ry[i]>>rz[i]>>vx[i]>>vy[i]>>vz[i];
              //cout<<type[i]<<" "<<atomtype[i]<<" "<<atomno[i]<<" "<<rx[i]<<" "<<ry[i]<<" "<<rz[i]<<" "<<vx      			[i]<<"  "<<vy[i]<<" "<<vz[i]<<endl;
          }
          else
          {
               is>>type[i]>>atomtype[i]>>rx[i]>>ry[i]>>rz[i]>>vx[i]>>vy[i]>>vz[i];
  	           p = atomtype[i];
               atomno[i] = p.substr(p.size() - 5);
               //cout<<type[i]<<" "<<atomtype[i]<<" "<<atomno[i]<<" "<<rx[i]<<" "<<ry[i]<<" "<<rz[i]<<" "<<vx	  			[i]<<" "<<vy[i]<<" "<<vz[i]<<endl;
          }
       }

       int n_ice = 3500;
       string atomno_ice[3500];
       for(int i=0;i<n_ice;i++)
       {
         getline(infile2,line);
         istringstream is(line);
         is>>atomno_ice[i];
         //cout<<atomno_ice[i]<<endl;
       }

       int n_water = 8000;
       string atomno_water[8000];
       for(int i=0;i<n;i++)
       {
         getline(infile3,line);
         istringstream is(line);
         is>>atomno_water[i];
         //cout<<atomno_water[i]<<endl;
       }
       //finding the water molecules within the donor-acceptor distance range i.e. 0.35nm
       float rxij,ryij,rzij,dist;
       float dhx1,dhy1,dhz1,ahx1,ahy1,ahz1;
       float dhx2,dhy2,dhz2,ahx2,ahy2,ahz2;
       float costheta1,theta1;
       float costheta2,theta2;

       string dataxfilename1 = "hbond_iceIBS_" + numtostring + ".dat";
       ofstream z1(dataxfilename1.c_str());
       string dataxfilename2 = "hbond_icenonIBS_" + numtostring + ".dat";
       ofstream z2(dataxfilename2.c_str());
       string dataxfilename3 = "hbond_waterIBS_" + numtostring + ".dat";
       ofstream z3(dataxfilename3.c_str());
       string dataxfilename4 = "hbond_waternonIBS_" + numtostring + ".dat";
       ofstream z4(dataxfilename4.c_str());

       //hydrogen bonding between ice and protein
       int k_IBS =0;
       int k_nonIBS =0;
       for(int i=1003;i<51369;i++)
       {
        for(int k=0;k<3500;k++)
        {
         if(atomno[i] == atomno_ice[k])
         {
          //cout<<atomno[i]<<endl;
          for(int j=1;j<1003;j++)
          {

            if(type[j] == "19LEU" || type[j] == "20VAL" || type[j] == "18ASN" || type[j] == "42SER" ||
     	    type[j] == "41VAL" || type[j] == "9GLN" || type[j] == "12PRO" || type[j] == "16ALA" || type[j] == "21MET" || type[j] == "15THR" || type[j] == "44GLN" || type[j] == "13ILE" || type[j] == "14ASN" || type[j] == "61LYS")
    	    {
    	      string s1 = atomtype[j];
              char c1;
              c1 = s1[0];
              //cout<<&c<<endl;
              if(c1 == 'O' || c1 == 'N')
              {
                //cout<<j<<endl;
      	   		rxij = rx[i] - rx[j];
           		ryij = ry[i] - ry[j];
           		rzij = rz[i] - rz[j];
           		dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           		//cout<<dist<<endl;
           		if(dist <= 0.35)
           		{
           		    //cout<<dist<<endl;

                    //check for angle between water OH and protein acceptor to be < 30 degrees
                    dhx1 = (rx[i] - rx[i+1]);
                    dhy1 = (ry[i] - ry[i+1]);
                    dhz1 = (rz[i] - rz[i+1]);
                    ahx1 = (rx[j] - rx[i+1]);
                    ahy1 = (ry[j] - ry[i+1]);
                    ahz1 = (rz[j] - rz[i+1]);
                    costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                    theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                    //cout<<theta1<<endl;
                    if(theta1 >= 150)
                    {
                       if(k_IBS == 0)
                       {
                         donor_IBS[k_IBS] = i;
                         hydrogen_IBS[k_IBS] = i+1;
                         acceptor_IBS[k_IBS] = j;
                         z1<<donor_IBS[k_IBS]<<"   "<<hydrogen_IBS[k_IBS]<<"   "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                         k_IBS += 1;
                       }
                       else
                       {
                         int chk_repeat = 0;
                         for(int s=0;s<k_IBS;s++)
                         {
                           if(donor_IBS[s] == i && hydrogen_IBS[s] == i+1)
                           {
                              chk_repeat += 1;
                              cout<<"pair repetition cancelled!!"<<endl;
                           }
                         }
                         if(chk_repeat == 0)
                         {
                           donor_IBS[k_IBS] = i;
                           hydrogen_IBS[k_IBS] = i+1;
                           acceptor_IBS[k_IBS] = j;
                           z1<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                           k_IBS += 1;
                         }
                       }
                    }
                    else
                    {
                       dhx1 = (rx[i] - rx[i+2]);
                       dhy1 = (ry[i] - ry[i+2]);
                       dhz1 = (rz[i] - rz[i+2]);
                       ahx1 = (rx[j] - rx[i+2]);
                       ahy1 = (ry[j] - ry[i+2]);
                       ahz1 = (rz[j] - rz[i+2]);
                       costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                       theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                       //cout<<theta1<<endl;
                       if(theta1 >= 150)
                       {
                          if(k_IBS == 0)
                          {
                            donor_IBS[k_IBS] = i;
                            hydrogen_IBS[k_IBS] = i+2;
                            acceptor_IBS[k_IBS] = j;
                            z1<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                            k_IBS += 1;
                          }
                          else
                          {
                            int chk_repeat = 0;
                            for(int s=0;s<k_IBS;s++)
                            {
                              if(donor_IBS[s] == i && hydrogen_IBS[s] == i+2)
                              {
                                chk_repeat += 1;
                                cout<<"pair repetition cancelled!!"<<endl;
                              }
                            }
                            if(chk_repeat == 0)
                            {
                              donor_IBS[k_IBS] = i;
                              hydrogen_IBS[k_IBS] = i+2;
                              acceptor_IBS[k_IBS] = j;
                              z1<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                              k_IBS += 1;
                            }
                          }
                       }
                    }

                    //check for angle between water O and protein donorH to be greater than 150 degrees
                    string s2 = atomtype[j+1];
                    char c2;
                    c2 = s2[0];
                    string s3 = atomtype[j+2];
                    char c3;
                    c3 = s3[0];
                    if(c2 == 'H')
                    {
                       dhx2 = (rx[j] - rx[j+1]);
                       dhy2 = (ry[j] - ry[j+1]);
                       dhz2 = (rz[j] - rz[j+1]);
                       ahx2 = (rx[i] - rx[j+1]);
                       ahy2 = (ry[i] - ry[j+1]);
                       ahz2 = (rz[i] - rz[j+1]);
                       costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                       theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                       //cout<<theta2<<endl;
                       if(theta2 >= 150)
                       {
                           if(k_IBS == 0)
                           {
                             donor_IBS[k_IBS] = j;
                             hydrogen_IBS[k_IBS] = j+1;
                             acceptor_IBS[k_IBS] = i;
                             z1<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                             k_IBS += 1;
                           }
                           else
                           {
                             int chk_repeat = 0;
                             for(int s=0;s<k_IBS;s++)
                             {
                               if(donor_IBS[s] == j && hydrogen_IBS[s] == j+1)
                               {
                                 chk_repeat += 1;
                                 cout<<"pair repetition cancelled!!"<<endl;
                               }
                             }
                             if(chk_repeat == 0)
                             {
                               donor_IBS[k_IBS] = j;
                               hydrogen_IBS[k_IBS] = j+1;
                               acceptor_IBS[k_IBS] = i;
                               z1<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                               k_IBS += 1;
                             }
                           }
                       }
                       else if(c3 == 'H')
                       {
                           dhx2 = (rx[j] - rx[j+2]);
                           dhy2 = (ry[j] - ry[j+2]);
                           dhz2 = (rz[j] - rz[j+2]);
                           ahx2 = (rx[i] - rx[j+2]);
                           ahy2 = (ry[i] - ry[j+2]);
                           ahz2 = (rz[i] - rz[j+2]);
                           costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                           theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                           //cout<<theta2<<endl;
                           if(theta2 >= 150)
                           {
                               if(k_IBS == 0)
                               {
                                 donor_IBS[k_IBS] = j;
                                 hydrogen_IBS[k_IBS] = j+2;
                                 acceptor_IBS[k_IBS] = i;
                                 z1<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                 k_IBS += 1;
                               }
                               else
                               {
                                 int chk_repeat = 0;
                                 for(int s=0;s<k_IBS;s++)
                                 {
                                    if(donor_IBS[s] == j && hydrogen_IBS[s] == j+2)
                                    {
                                      chk_repeat += 1;
                                      cout<<"pair repetition cancelled!!"<<endl;
                                    }
                                 }
                                 if(chk_repeat == 0)
                                 {
                                    donor_IBS[k_IBS] = j;
                                    hydrogen_IBS[k_IBS] = j+2;
                                    acceptor_IBS[k_IBS] = i;
                                    z1<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                    k_IBS += 1;
                                 }
                               }
                           }
                        }
                      }
                    }
              }
            }
            else
            {
              string s1 = atomtype[j];
              char c1;
              c1 = s1[0];
              //cout<<&c<<endl;
              if(c1 == 'O' || c1 == 'N')
              {
                //cout<<j<<endl;
      	   		rxij = rx[i] - rx[j];
           		ryij = ry[i] - ry[j];
           		rzij = rz[i] - rz[j];
           		dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           		//cout<<dist<<endl;
           		if(dist <= 0.35)
           		{
           		    //cout<<dist<<endl;
                    //check for angle between water OH and protein acceptor to be < 30 degrees
                    dhx1 = (rx[i] - rx[i+1]);
                    dhy1 = (ry[i] - ry[i+1]);
                    dhz1 = (rz[i] - rz[i+1]);
                    ahx1 = (rx[j] - rx[i+1]);
                    ahy1 = (ry[j] - ry[i+1]);
                    ahz1 = (rz[j] - rz[i+1]);
                    costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                    theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                    //cout<<theta1<<endl;
                    if(theta1 >= 150)
                    {
                       if(k_nonIBS == 0)
                       {
                         donor_nonIBS[k_nonIBS] = i;
                         hydrogen_nonIBS[k_nonIBS] = i+1;
                         acceptor_nonIBS[k_nonIBS] = j;
                         z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                         k_nonIBS += 1;
                       }
                       else
                       {
                         int chk_repeat = 0;
                         for(int s=0;s<k_nonIBS;s++)
                         {
                           if(donor_nonIBS[s] == i && hydrogen_nonIBS[s] == i+1)
                           {
                              chk_repeat += 1;
                              cout<<"pair repetition cancelled!!"<<endl;
                           }
                         }
                         if(chk_repeat == 0)
                         {
                           donor_nonIBS[k_nonIBS] = i;
                           hydrogen_nonIBS[k_nonIBS] = i+1;
                           acceptor_nonIBS[k_nonIBS] = j;
                           z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                           k_nonIBS += 1;
                         }
                       }
                    }
                    else
                    {
                       dhx1 = (rx[i] - rx[i+2]);
                       dhy1 = (ry[i] - ry[i+2]);
                       dhz1 = (rz[i] - rz[i+2]);
                       ahx1 = (rx[j] - rx[i+2]);
                       ahy1 = (ry[j] - ry[i+2]);
                       ahz1 = (rz[j] - rz[i+2]);
                       costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                       theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                       //cout<<theta1<<endl;
                       if(theta1 >= 150)
                       {
                          if(k_nonIBS == 0)
                          {
                            donor_nonIBS[k_nonIBS] = i;
                            hydrogen_nonIBS[k_nonIBS] = i+2;
                            acceptor_nonIBS[k_nonIBS] = j;
                            z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                            k_nonIBS += 1;
                          }
                          else
                          {
                            int chk_repeat = 0;
                            for(int s=0;s<k_nonIBS;s++)
                            {
                              if(donor_nonIBS[s] == i && hydrogen_nonIBS[s] == i+2)
                              {
                                chk_repeat += 1;
                                cout<<"pair repetition cancelled!!"<<endl;
                              }
                            }
                            if(chk_repeat == 0)
                            {
                              donor_nonIBS[k_nonIBS] = i;
                              hydrogen_nonIBS[k_nonIBS] = i+2;
                              acceptor_nonIBS[k_nonIBS] = j;
                              z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                              k_nonIBS += 1;
                            }
                          }
                       }
                    }

                    //check for angle between water O and protein donorH to be greater than 150 degrees
                    string s2 = atomtype[j+1];
                    char c2;
                    c2 = s2[0];
                    string s3 = atomtype[j+2];
                    char c3;
                    c3 = s3[0];
                    if(c2 == 'H')
                    {
                       dhx2 = (rx[j] - rx[j+1]);
                       dhy2 = (ry[j] - ry[j+1]);
                       dhz2 = (rz[j] - rz[j+1]);
                       ahx2 = (rx[i] - rx[j+1]);
                       ahy2 = (ry[i] - ry[j+1]);
                       ahz2 = (rz[i] - rz[j+1]);
                       costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                       theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                       //cout<<theta2<<endl;
                       if(theta2 >= 150)
                       {
                           if(k_nonIBS == 0)
                           {
                             donor_nonIBS[k_nonIBS] = j;
                             hydrogen_nonIBS[k_nonIBS] = j+1;
                             acceptor_nonIBS[k_nonIBS] = i;
                             z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                             k_nonIBS += 1;
                           }
                           else
                           {
                             int chk_repeat = 0;
                             for(int s=0;s<k_nonIBS;s++)
                             {
                               if(donor_nonIBS[s] == j && hydrogen_nonIBS[s] == j+1)
                               {
                                 chk_repeat += 1;
                                 cout<<"pair repetition cancelled!!"<<endl;
                               }
                             }
                             if(chk_repeat == 0)
                             {
                               donor_nonIBS[k_nonIBS] = j;
                               hydrogen_nonIBS[k_nonIBS] = j+1;
                               acceptor_nonIBS[k_nonIBS] = i;
                               z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                               k_nonIBS += 1;
                             }
                           }
                       }
                       else if(c3 == 'H')
                       {
                           dhx2 = (rx[j] - rx[j+2]);
                           dhy2 = (ry[j] - ry[j+2]);
                           dhz2 = (rz[j] - rz[j+2]);
                           ahx2 = (rx[i] - rx[j+2]);
                           ahy2 = (ry[i] - ry[j+2]);
                           ahz2 = (rz[i] - rz[j+2]);
                           costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                           theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                           //cout<<theta2<<endl;
                           if(theta2 >= 150)
                           {
                               if(k_nonIBS == 0)
                               {
                                 donor_nonIBS[k_nonIBS] = j;
                                 hydrogen_nonIBS[k_nonIBS] = j+2;
                                 acceptor_nonIBS[k_nonIBS] = i;
                                 z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                 k_nonIBS += 1;
                               }
                               else
                               {
                                 int chk_repeat = 0;
                                 for(int s=0;s<k_nonIBS;s++)
                                 {
                                    if(donor_nonIBS[s] == j && hydrogen_nonIBS[s] == j+2)
                                    {
                                      chk_repeat += 1;
                                      cout<<"pair repetition cancelled!!"<<endl;
                                    }
                                 }
                                 if(chk_repeat == 0)
                                 {
                                    donor_nonIBS[k_nonIBS] = j;
                                    hydrogen_nonIBS[k_nonIBS] = j+2;
                                    acceptor_nonIBS[k_nonIBS] = i;
                                    z2<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                    k_nonIBS += 1;
                                 }
                               }
                           }
                        }
                      }
                    }
              }
            }
         }
         }
        }

        i += 4;
       }
       hbonds_IBS = k_IBS;
       hbonds_nonIBS = k_nonIBS;
       z1<<"Total number of hydrogen bonds between ice and IBS: "<<hbonds_IBS<<endl;
       z2<<"Total number of hydrogen bonds between ice and nonIBS: "<<hbonds_nonIBS<<endl;

       //hbond between liqwater and protein
       k_IBS =0;
       k_nonIBS =0;
       for(int i=999;i<51365;i++)
       {
        for(int k=0;k<8000;k++)
        {
         if(atomno[i] == atomno_water[k])
         {
          //cout<<atomno[i]<<endl;
          for(int j=1;j<999;j++)
          {

            if(type[j] == "19LEU" || type[j] == "20VAL" || type[j] == "18THR" || type[j] == "42SER" ||
     	    type[j] == "41VAL" || type[j] == "9GLN" || type[j] == "12PRO" || type[j] == "16ALA" || type[j] == "21MET" || type[j] == "15THR" || type[j] == "44GLN" || type[j] == "13ILE" || type[j] == "14ASN" || type[j] == "61LYS")
    	    {
    	      string s1 = atomtype[j];
              char c1;
              c1 = s1[0];
              //cout<<&c<<endl;
              if(c1 == 'O' || c1 == 'N')
              {
                //cout<<j<<endl;
      	   		rxij = rx[i] - rx[j];
           		ryij = ry[i] - ry[j];
           		rzij = rz[i] - rz[j];
           		dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           		//cout<<dist<<endl;
           		if(dist <= 0.35)
           		{
           		    //cout<<dist<<endl;

                    //check for angle between water OH and protein acceptor to be < 30 degrees
                    dhx1 = (rx[i] - rx[i+1]);
                    dhy1 = (ry[i] - ry[i+1]);
                    dhz1 = (rz[i] - rz[i+1]);
                    ahx1 = (rx[j] - rx[i+1]);
                    ahy1 = (ry[j] - ry[i+1]);
                    ahz1 = (rz[j] - rz[i+1]);
                    costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                    theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                    //cout<<theta1<<endl;
                    if(theta1 >= 150)
                    {
                       if(k_IBS == 0)
                       {
                         donor_IBS[k_IBS] = i;
                         hydrogen_IBS[k_IBS] = i+1;
                         acceptor_IBS[k_IBS] = j;
                         z3<<donor_IBS[k_IBS]<<"   "<<hydrogen_IBS[k_IBS]<<"   "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                         k_IBS += 1;
                       }
                       else
                       {
                         int chk_repeat = 0;
                         for(int s=0;s<k_IBS;s++)
                         {
                           if(donor_IBS[s] == i && hydrogen_IBS[s] == i+1)
                           {
                              chk_repeat += 1;
                              cout<<"pair repetition cancelled!!"<<endl;
                           }
                         }
                         if(chk_repeat == 0)
                         {
                           donor_IBS[k_IBS] = i;
                           hydrogen_IBS[k_IBS] = i+1;
                           acceptor_IBS[k_IBS] = j;
                           z3<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                           k_IBS += 1;
                         }
                       }
                    }
                    else
                    {
                       dhx1 = (rx[i] - rx[i+2]);
                       dhy1 = (ry[i] - ry[i+2]);
                       dhz1 = (rz[i] - rz[i+2]);
                       ahx1 = (rx[j] - rx[i+2]);
                       ahy1 = (ry[j] - ry[i+2]);
                       ahz1 = (rz[j] - rz[i+2]);
                       costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                       theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                       //cout<<theta1<<endl;
                       if(theta1 >= 150)
                       {
                          if(k_IBS == 0)
                          {
                            donor_IBS[k_IBS] = i;
                            hydrogen_IBS[k_IBS] = i+2;
                            acceptor_IBS[k_IBS] = j;
                            z3<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                            k_IBS += 1;
                          }
                          else
                          {
                            int chk_repeat = 0;
                            for(int s=0;s<k_IBS;s++)
                            {
                              if(donor_IBS[s] == i && hydrogen_IBS[s] == i+2)
                              {
                                chk_repeat += 1;
                                cout<<"pair repetition cancelled!!"<<endl;
                              }
                            }
                            if(chk_repeat == 0)
                            {
                              donor_IBS[k_IBS] = i;
                              hydrogen_IBS[k_IBS] = i+2;
                              acceptor_IBS[k_IBS] = j;
                              z3<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                              k_IBS += 1;
                            }
                          }
                       }
                    }

                    //check for angle between water O and protein donorH to be greater than 150 degrees
                    string s2 = atomtype[j+1];
                    char c2;
                    c2 = s2[0];
                    string s3 = atomtype[j+2];
                    char c3;
                    c3 = s3[0];
                    if(c2 == 'H')
                    {
                       dhx2 = (rx[j] - rx[j+1]);
                       dhy2 = (ry[j] - ry[j+1]);
                       dhz2 = (rz[j] - rz[j+1]);
                       ahx2 = (rx[i] - rx[j+1]);
                       ahy2 = (ry[i] - ry[j+1]);
                       ahz2 = (rz[i] - rz[j+1]);
                       costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                       theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                       //cout<<theta2<<endl;
                       if(theta2 >= 150)
                       {
                           if(k_IBS == 0)
                           {
                             donor_IBS[k_IBS] = j;
                             hydrogen_IBS[k_IBS] = j+1;
                             acceptor_IBS[k_IBS] = i;
                             z3<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                             k_IBS += 1;
                           }
                           else
                           {
                             int chk_repeat = 0;
                             for(int s=0;s<k_IBS;s++)
                             {
                               if(donor_IBS[s] == j && hydrogen_IBS[s] == j+1)
                               {
                                 chk_repeat += 1;
                                 cout<<"pair repetition cancelled!!"<<endl;
                               }
                             }
                             if(chk_repeat == 0)
                             {
                               donor_IBS[k_IBS] = j;
                               hydrogen_IBS[k_IBS] = j+1;
                               acceptor_IBS[k_IBS] = i;
                               z3<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                               k_IBS += 1;
                             }
                           }
                       }
                       else if(c3 == 'H')
                       {
                           dhx2 = (rx[j] - rx[j+2]);
                           dhy2 = (ry[j] - ry[j+2]);
                           dhz2 = (rz[j] - rz[j+2]);
                           ahx2 = (rx[i] - rx[j+2]);
                           ahy2 = (ry[i] - ry[j+2]);
                           ahz2 = (rz[i] - rz[j+2]);
                           costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                           theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                           //cout<<theta2<<endl;
                           if(theta2 >= 150)
                           {
                               if(k_IBS == 0)
                               {
                                 donor_IBS[k_IBS] = j;
                                 hydrogen_IBS[k_IBS] = j+2;
                                 acceptor_IBS[k_IBS] = i;
                                 z3<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                 k_IBS += 1;
                               }
                               else
                               {
                                 int chk_repeat = 0;
                                 for(int s=0;s<k_IBS;s++)
                                 {
                                    if(donor_IBS[s] == j && hydrogen_IBS[s] == j+2)
                                    {
                                      chk_repeat += 1;
                                      cout<<"pair repetition cancelled!!"<<endl;
                                    }
                                 }
                                 if(chk_repeat == 0)
                                 {
                                    donor_IBS[k_IBS] = j;
                                    hydrogen_IBS[k_IBS] = j+2;
                                    acceptor_IBS[k_IBS] = i;
                                    z3<<donor_IBS[k_IBS]<<"  "<<hydrogen_IBS[k_IBS]<<"  "<<acceptor_IBS[k_IBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                    k_IBS += 1;
                                 }
                               }
                           }
                        }
                      }
                    }
              }
            }
            else
            {
              string s1 = atomtype[j];
              char c1;
              c1 = s1[0];
              //cout<<&c<<endl;
              if(c1 == 'O' || c1 == 'N')
              {
                //cout<<j<<endl;
      	   		rxij = rx[i] - rx[j];
           		ryij = ry[i] - ry[j];
           		rzij = rz[i] - rz[j];
           		dist = sqrt(pow(rxij,2)+pow(ryij,2)+pow(rzij,2));
           		//cout<<dist<<endl;
           		if(dist <= 0.35)
           		{
           		    //cout<<dist<<endl;
                    //check for angle between water OH and protein acceptor to be < 30 degrees
                    dhx1 = (rx[i] - rx[i+1]);
                    dhy1 = (ry[i] - ry[i+1]);
                    dhz1 = (rz[i] - rz[i+1]);
                    ahx1 = (rx[j] - rx[i+1]);
                    ahy1 = (ry[j] - ry[i+1]);
                    ahz1 = (rz[j] - rz[i+1]);
                    costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                    theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                    //cout<<theta1<<endl;
                    if(theta1 >= 150)
                    {
                       if(k_nonIBS == 0)
                       {
                         donor_nonIBS[k_nonIBS] = i;
                         hydrogen_nonIBS[k_nonIBS] = i+1;
                         acceptor_nonIBS[k_nonIBS] = j;
                         z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                         k_nonIBS += 1;
                       }
                       else
                       {
                         int chk_repeat = 0;
                         for(int s=0;s<k_nonIBS;s++)
                         {
                           if(donor_nonIBS[s] == i && hydrogen_nonIBS[s] == i+1)
                           {
                              chk_repeat += 1;
                              cout<<"pair repetition cancelled!!"<<endl;
                           }
                         }
                         if(chk_repeat == 0)
                         {
                           donor_nonIBS[k_nonIBS] = i;
                           hydrogen_nonIBS[k_nonIBS] = i+1;
                           acceptor_nonIBS[k_nonIBS] = j;
                           z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                           k_nonIBS += 1;
                         }
                       }
                    }
                    else
                    {
                       dhx1 = (rx[i] - rx[i+2]);
                       dhy1 = (ry[i] - ry[i+2]);
                       dhz1 = (rz[i] - rz[i+2]);
                       ahx1 = (rx[j] - rx[i+2]);
                       ahy1 = (ry[j] - ry[i+2]);
                       ahz1 = (rz[j] - rz[i+2]);
                       costheta1 = ((dhx1*ahx1) + (dhy1*ahy1) + (dhz1*ahz1)) / (sqrt(pow(dhx1,2)+pow(dhy1,2)+pow(dhz1,2)) * sqrt(pow(ahx1,2)+pow(ahy1,2)+pow(ahz1,2)));
                       theta1 = acos (costheta1) * (180 / (atan(1) * 4));
                       //cout<<theta1<<endl;
                       if(theta1 >= 150)
                       {
                          if(k_nonIBS == 0)
                          {
                            donor_nonIBS[k_nonIBS] = i;
                            hydrogen_nonIBS[k_nonIBS] = i+2;
                            acceptor_nonIBS[k_nonIBS] = j;
                            z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                            k_nonIBS += 1;
                          }
                          else
                          {
                            int chk_repeat = 0;
                            for(int s=0;s<k_nonIBS;s++)
                            {
                              if(donor_nonIBS[s] == i && hydrogen_nonIBS[s] == i+2)
                              {
                                chk_repeat += 1;
                                cout<<"pair repetition cancelled!!"<<endl;
                              }
                            }
                            if(chk_repeat == 0)
                            {
                              donor_nonIBS[k_nonIBS] = i;
                              hydrogen_nonIBS[k_nonIBS] = i+2;
                              acceptor_nonIBS[k_nonIBS] = j;
                              z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                              k_nonIBS += 1;
                            }
                          }
                       }
                    }

                    //check for angle between water O and protein donorH to be greater than 150 degrees
                    string s2 = atomtype[j+1];
                    char c2;
                    c2 = s2[0];
                    string s3 = atomtype[j+2];
                    char c3;
                    c3 = s3[0];
                    if(c2 == 'H')
                    {
                       dhx2 = (rx[j] - rx[j+1]);
                       dhy2 = (ry[j] - ry[j+1]);
                       dhz2 = (rz[j] - rz[j+1]);
                       ahx2 = (rx[i] - rx[j+1]);
                       ahy2 = (ry[i] - ry[j+1]);
                       ahz2 = (rz[i] - rz[j+1]);
                       costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                       theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                       //cout<<theta2<<endl;
                       if(theta2 >= 150)
                       {
                           if(k_nonIBS == 0)
                           {
                             donor_nonIBS[k_nonIBS] = j;
                             hydrogen_nonIBS[k_nonIBS] = j+1;
                             acceptor_nonIBS[k_nonIBS] = i;
                             z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                             k_nonIBS += 1;
                           }
                           else
                           {
                             int chk_repeat = 0;
                             for(int s=0;s<k_nonIBS;s++)
                             {
                               if(donor_nonIBS[s] == j && hydrogen_nonIBS[s] == j+1)
                               {
                                 chk_repeat += 1;
                                 cout<<"pair repetition cancelled!!"<<endl;
                               }
                             }
                             if(chk_repeat == 0)
                             {
                               donor_nonIBS[k_nonIBS] = j;
                               hydrogen_nonIBS[k_nonIBS] = j+1;
                               acceptor_nonIBS[k_nonIBS] = i;
                               z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                               k_nonIBS += 1;
                             }
                           }
                       }
                       else if(c3 == 'H')
                       {
                           dhx2 = (rx[j] - rx[j+2]);
                           dhy2 = (ry[j] - ry[j+2]);
                           dhz2 = (rz[j] - rz[j+2]);
                           ahx2 = (rx[i] - rx[j+2]);
                           ahy2 = (ry[i] - ry[j+2]);
                           ahz2 = (rz[i] - rz[j+2]);
                           costheta2 = ((dhx2*ahx2) + (dhy2*ahy2) + (dhz2*ahz2)) / (sqrt(pow(dhx2,2)+pow(dhy2,2)+pow(dhz2,2)) * sqrt(pow(ahx2,2)+pow(ahy2,2)+pow(ahz2,2)));
                           theta2 = acos (costheta2) * (180 / (atan(1) * 4));
                           //cout<<theta2<<endl;
                           if(theta2 >= 150)
                           {
                               if(k_nonIBS == 0)
                               {
                                 donor_nonIBS[k_nonIBS] = j;
                                 hydrogen_nonIBS[k_nonIBS] = j+2;
                                 acceptor_nonIBS[k_nonIBS] = i;
                                 z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                 k_nonIBS += 1;
                               }
                               else
                               {
                                 int chk_repeat = 0;
                                 for(int s=0;s<k_nonIBS;s++)
                                 {
                                    if(donor_nonIBS[s] == j && hydrogen_nonIBS[s] == j+2)
                                    {
                                      chk_repeat += 1;
                                      cout<<"pair repetition cancelled!!"<<endl;
                                    }
                                 }
                                 if(chk_repeat == 0)
                                 {
                                    donor_nonIBS[k_nonIBS] = j;
                                    hydrogen_nonIBS[k_nonIBS] = j+2;
                                    acceptor_nonIBS[k_nonIBS] = i;
                                    z4<<donor_nonIBS[k_nonIBS]<<"  "<<hydrogen_nonIBS[k_nonIBS]<<"  "<<acceptor_nonIBS[k_nonIBS]<<"   "<<type[j]<<"   "<<atomtype[j]<<endl;
                                    k_nonIBS += 1;
                                 }
                               }
                           }
                        }
                      }
                    }
              }
            }
         }
         }
        }

        i += 4;
       }
       hbonds_IBS = k_IBS;
       hbonds_nonIBS = k_nonIBS;
       z3<<"Total number of hydrogen bonds between liqwater and IBS: "<<hbonds_IBS<<endl;
       z4<<"Total number of hydrogen bonds between liqwater and nonIBS: "<<hbonds_nonIBS<<endl;

   z1.close();
   z2.close();
   z3.close();
   z4.close();
  }
  return 0;
}
