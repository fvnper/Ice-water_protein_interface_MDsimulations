#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>


using namespace std;


int main()
{
  ifstream o;
  o.open("emoutwhole.gro");
  int n = 50638;
  string line,type[50638],atomtype[50638];
  string atomno[50638],p;
  float rx[50638],ry[50638],rz[50638];
  getline(o,line);
  getline(o,line);
  for(int i=0;i<n;i++)
  {
  getline(o,line);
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



  //calculating com depending on certain residues
  float totmass,totx,toty,totz;
  totmass = totx = toty = totz = 0;
  for(int i=0;i<n;i++)
  {
    if(type[i] == "19LEU" || type[i] == "20VAL" || type[i] == "18THR" || type[i] == "42SER" ||
     type[i] == "41VAL" || type[i] == "9GLN" || type[i] == "12PRO" || type[i] == "16ALA" || type[i] == "21MET"
     || type[i] == "15THR" || type[i] == "44GLN" || type[i] == "13ILE" || type[i] == "14ASN" || type[i] == "61LYS")

    {
      string t = atomtype[i];
      char c = t.at(0);
      //cout<<c<<endl;
      if(c == 'H')
      {
        totmass += 1.00800;
        totx += 1.00800 * rx[i];
        toty += 1.00800 * ry[i];
        totz += 1.00800 * rz[i];
      }
      else if(c == 'C')
      {
        totmass += 12.01100;
        totx += 12.01100 * rx[i];
        toty += 12.01100 * ry[i];
        totz += 12.01100 * rz[i];
      }
      else if(c == 'O')
      {
        totmass += 15.99900;
        totx += 15.99900 * rx[i];
        toty += 15.99900 * ry[i];
        totz += 15.99900 * rz[i];
      }
      else if(c == 'N')
      {
        totmass += 14.00700;
        totx += 14.00700 * rx[i];
        toty += 14.00700 * ry[i];
        totz += 14.00700 * rz[i];
      }
    }
  }

  float comx,comy,comz;
  comx = totx / totmass;
  comy = toty / totmass;
  comz = totz / totmass;

  cout<<comx<<"  "<<comy<<"  "<<comz<<"  "<<endl;

  o.close();
  return 0;
}
