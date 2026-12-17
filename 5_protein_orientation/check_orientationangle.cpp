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
    string residue[1000],atom[1000],line1,line2,line3;
    float timeQ[50001],comxQ[50001],comyQ[50001],comzQ[50001];
    float timeN[50001],comxN[50001],comyN[50001],comzN[50001];
    float timeV[50001],comxV[50001],comyV[50001],comzV[50001]; 
    int mintime = 10000;
    int maxtime = 15001;
    ifstream n;
    n.open("comQ.1.7.xvg");
    ifstream o;
    o.open("comN.1.7.xvg");
    ifstream p;
    p.open("comV.1.7.xvg");
    ofstream q;
    q.open("angledist1.7.50.xvg");
    string line;
    for(int i=0;i<1000;i++)
    {
        comxQ[i] = comyQ[i] = comzQ[i] = comxN[i] = comyN[i] = comzN[i] = comxV[i] = comyV[i] = comzV[i] = 0;
    }
    for(int i=1;i<26;i++)
    {
        getline(n,line1);
	//cout<<line1<<endl;
	getline(o,line2);
	//cout<<line1<<endl;
	getline(p,line3);
	//cout<<line1<<endl;
    }
    for(int i=0;i<50001;i++)
    {
        getline(n,line1);
	istringstream is(line1);
	is>>timeQ[i]>>comxQ[i]>>comyQ[i]>>comzQ[i];
	//cout<<comxQ[i]<<"  "<<comyQ[i]<<"  "<<comzQ[i]<<endl;
    }
    for(int i=0;i<50001;i++)
    {
     	getline(o,line2);
	istringstream is(line2);
	is>>timeN[i]>>comxN[i]>>comyN[i]>>comzN[i];
	//cout<<comxN[i]<<"  "<<comyN[i]<<"  "<<comzN[i]<<endl;	
    }
    for(int i=0;i<50001;i++)
    {
        getline(p,line3);
      	istringstream is(line3);
        is>>timeV[i]>>comxV[i]>>comyV[i]>>comzV[i];
	//cout<<comxV[i]<<"  "<<comyV[i]<<"  "<<comzV[i]<<endl;
    }

        /*finding the com of the three residues forming the plane
        float comQ[3],comN[3],comV[3];
        float totmassQ = 0;
        float totmassN = 0;
        float totmassV = 0;
        float totQ[3],totN[3],totV[3];
        for(int i=0;i<3;i++)
        {
            comQ[i] = comN[i] = comV[i] = totQ[i] = totN[i] = totV[i] = 0;
        }
        for(int i=0;i<998;i++)
        {
           if(residue[i] == "9GLN")
           {
              string t = atom[i];
              char c = t.at(0);
              if(c == 'C')
              {
                totmassQ += 12.01100;
                totQ[0] += 12.01100 * rx[i];
                totQ[1] += 12.01100 * ry[i];
                totQ[2] += 12.01100 * rz[i];
              }
              else if(c == 'O')
              {
                totmassQ += 15.99900;
                totQ[0] += 15.99900 * rx[i];
                totQ[1] += 15.99900 * ry[i];
                totQ[2] += 15.99900 * rz[i];
              }
              else if(c == 'N')
              {
                totmassQ += 14.00700;
                totQ[0] += 14.00700 * rx[i];
                totQ[1] += 14.00700 * ry[i];
                totQ[2] += 14.00700 * rz[i];
              }
           }
           else if(residue[i] == "14ASN")
           {
              string t = atom[i];
              char c = t.at(0);
              if(c == 'C')
              {
                totmassN += 12.01100;
                totN[0] += 12.01100 * rx[i];
                totN[1] += 12.01100 * ry[i];
                totN[2] += 12.01100 * rz[i];
              }
              else if(c == 'O')
              {
                totmassN += 15.99900;
                totN[0] += 15.99900 * rx[i];
                totN[1] += 15.99900 * ry[i];
                totN[2] += 15.99900 * rz[i];
              }
              else if(c == 'N')
              {
                totmassN += 14.00700;
                totN[0] += 14.00700 * rx[i];
                totN[1] += 14.00700 * ry[i];
                totN[2] += 14.00700 * rz[i];
              }
           }
           else if(residue[i] == "41VAL")
           {
              string t = atom[i];
              char c = t.at(0);
              if(c == 'C')
              {
                totmassV += 12.01100;
                totV[0] += 12.01100 * rx[i];
                totV[1] += 12.01100 * ry[i];
                totV[2] += 12.01100 * rz[i];
              }
              else if(c == 'O')
              {
                totmassV += 15.99900;
                totV[0] += 15.99900 * rx[i];
                totV[1] += 15.99900 * ry[i];
                totV[2] += 15.99900 * rz[i];
              }
              else if(c == 'N')
              {
                totmassV += 14.00700;
                totV[0] += 14.00700 * rx[i];
                totV[1] += 14.00700 * ry[i];
                totV[2] += 14.00700 * rz[i];
              }
           }
        }
        for(int i=0;i<3;i++)
        {
            comQ[i] = totQ[i] / totmassQ;
            comN[i] = totN[i] / totmassN;
            comV[i] = totV[i] / totmassV;
	    cout<<comQ[i]<<"  "<<comN[i]<<"   "<<comV[i]<<endl;
        }
	*/

        //equation of the plane formed by the three points
        float QNx[50001],QNy[50001],QNz[50001],QVx[50001],QVy[50001],QVz[50001];
        for(int i=0;i<50001;i++)
        {
            QNx[i] = comxN[i] - comxQ[i];
	    QNy[i] = comyN[i] - comyQ[i];
	    QNz[i] = comzN[i] - comzQ[i];
	    QVx[i] = comxV[i] - comxQ[i];
	    QVy[i] = comyV[i] - comyQ[i];
	    QVz[i] = comzV[i] - comzQ[i];
	    //cout<<QNx[i]<<"  "<<QNy[i]<<"  "<<QNz[i]<<endl;			
        }

        //cross product of the two vectors/equation of the normal to the plane
	float normalx[50001],normaly[50001],normalz[50001],d[50001];
	float magnormal[50001],orientangle[50001];
	for(int i=0;i<50001;i++)
        {
            normalx[i] = (QVy[i] * QNz[i]) - (QVz[i] * QNy[i]);
            normaly[i] = ((QVx[i] * QNz[i]) - (QVz[i] * QNx[i])) * (-1);
            normalz[i] = (QVx[i] * QNy[i]) - (QVy[i] * QNx[i]);
 	    d[i] = (normalx[i] * comxQ[i]) + (normaly[i] * comyQ[i]) + (normalz[i] * comzQ[i]);
	    cout<<(normalx[i] * comxQ[i]) + (normaly[i] * comyQ[i]) + (normalz[i] * comzQ[i])<<endl;	    
            cout<<i<<" Plane Equation: "<<normalx[i]<<"x + "<<normaly[i]<<"y + "<<normalz[i]<<"z + "<<d[i]<<" = 0"<<endl;

	    //angle between the normal and x-axis
	    magnormal[i] = sqrt(pow(normalx[i],2) + pow(normaly[i],2) + pow(normalz[i],2));
            if(i >= mintime && i <= maxtime)
            {
	    	if(normaly[i] < 0)
            	{
           	     float costheta = normalx[i] / magnormal[i];
           	     float theta = 360 - (acos(costheta) * (180 / (atan(1) * 4)));
           	     orientangle[i] = theta - 90;
           	     cout<<costheta<<"  "<<theta<<"   "<<orientangle[i]<<endl;
 	             q<<i<<"    "<<orientangle[i]<<endl;
           	}
            	else if(normaly[i] > 0)
           	{
           	     float costheta = normalx[i] / magnormal[i];
           	     float theta = acos(costheta) * (180 / (atan(1) * 4));
           	     orientangle[i] = theta - 90;
           	     cout<<costheta<<"  "<<theta<<"   "<<orientangle[i]<<endl;
           	     q<<i<<"    "<<orientangle[i]<<endl;
                }
	    }
        }               
    q.close();
    return 0;
}
