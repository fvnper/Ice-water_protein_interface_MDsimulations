#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <math.h>

using namespace std;

int main()
{
  ifstream o;
  o.open("emwaterout.gro");
  ofstream q;
  q.open("data.txt");
  int n = 13440;
  string line,p;
  //ptype[1000],patomtype[1000],patomno[1000],p;
  //float prx[1000],pry[1000],prz[1000];
  string wtype[13441],watomtype[13441],watomno[13441];
  float wrx[13441],wry[13441],wrz[13441];
  getline(o,line);
  getline(o,line);
  int j = 1;

  //storing co-ordinates of protein and water into arrays
  for(int i=1;i<=n;i++)
  {
    getline(o,line);
    istringstream is(line);
    if(i < 10000)
    {
       is>>wtype[j]>>watomtype[j]>>watomno[j]>>wrx[j]>>wry[j]>>wrz[j];
       q<<wtype[j]<<" "<<watomtype[j]<<" "<<watomno[j]<<" "<<wrx[j]<<" "<<wry[j]<<" "<<wrz[j]<<endl;
       j = j+1;
    }
    else
    {
       is>>wtype[j]>>watomtype[j]>>wrx[j]>>wry[j]>>wrz[j];
       p = watomtype[j];
       //cout<<p<<endl;
       watomno[j] = p.substr(p.size() - 5);
       q<<wtype[j]<<" "<<watomtype[j]<<" "<<watomno[j]<<" "<<wrx[j]<<" "<<wry[j]<<" "<<wrz[j]<<endl;
       j = j + 1;
    }
  }

  //cout<<j<<endl;

  //checking for overlap if any for each atom of protein and hydrogen
  float drx,dry,drz,d;
  string p1,p2;
  int tot = 0;
  for(int i=1;i<=n;i++)
  {
    for(int k=1;k<=n;k++)
    {
        p1 = watomtype[i];
        p2 = watomtype[k];
        if(i != k)
        {
            if(p2.substr(0,1) == "O" && p1.substr(0,1) == "O")
            {
                drx = wrx[k] - wrx[i];
                dry = wry[k] - wry[i];
                drz = wrz[k] - wrz[i];
                d = sqrt(pow(drx,2) + pow(dry,2) + pow(drz,2));
                if(d <= 0.1)
                {
                    cout<<"bad contacts..possible overlaps"<<endl;
                    tot = tot + 1;
                    cout<<i<<"   "<<k<<endl;
                }
            }
        }
    }
  }
  cout<<tot;
  o.close();
  q.close();
  return 0;
}
