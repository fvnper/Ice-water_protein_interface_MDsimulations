#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>

using namespace std;

int main()
{
  ifstream o;
  o.open("em_outwhole.gro");
  ofstream s;
  s.open("surfacemol.txt");
  ofstream q;
  q.open("icedata.txt");
  int n = 13440;
  string line,type[13440],atomtype[13440];
  string atomno[13440],p;
  float rx[13440],ry[13440],rz[13440],vx[13440],vy[13440],vz[13440];
  getline(o,line);
  getline(o,line);
  for(int i=0;i<37928;i++)
  {
   getline(o,line);
  }
  for(int i=0;i<n;i++)
  {
  getline(o,line);
  istringstream is(line);
  is>>type[i]>>atomtype[i]>>rx[i]>>ry[i]>>rz[i]>>vx[i]>>vy[i]>>vz[i];
  p = atomtype[i];
  atomno[i] = p.substr(p.size() - 5);
  q<<type[i]<<" "<<atomtype[i]<<" "<<atomno[i]<<" "<<rx[i]<<" "<<ry[i]<<" "<<rz[i]<<" "<<vx[i]<<" "<<vy[i]<<" "<<vz[i]<<endl;
  }

  //box-dimension
//double xbox = 1.79632,ybox = 6.22262, zbox = 7.33343;

  //Finding the molecules on the surface
  float maxrx = 1.79632,tol = 0.1;
  for(int i=0;i<n;i++)
  {
    p = atomtype[i];
    if(p.substr(0,2) == "OW")
    {
       if(rx[i] > maxrx)
       {
            maxrx = rx[i];
            //cout<<maxrx<<endl;
       }
    }
  }

  cout<<maxrx<<endl;

  string surface[500];
  int j = 0;
  s<<"\n"<<"[icesurface]"<<endl;
  for(int i=0;i<n;i++)
  {
    p = atomtype[i];
    if(p.substr(0,2) == "OW")
    {
       //cout<<p.substr(0,2)<<endl;
       if((rx[i] > maxrx - tol) && (rx[i] < maxrx + tol))
       {
            surface[j] = atomtype[i].substr(2,atomtype[i].size() - 2);
            //cout<< atomtype[i].substr(2,atomtype[i].size() - 2)<<endl;
            //cout<<type[i].size()-2<<endl;
            //cout<<surface[j]<<endl;
            s<<surface[j]<<"    ";
            cout<<rx[i]<<endl;
            j = j + 1;
       }
    }
  }
  cout<<j<<endl;
  o.close();
  s.close();
  q.close();
  return 0;
}
