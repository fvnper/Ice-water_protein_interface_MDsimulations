#include <iostream>
#include <string>
#include <math.h>
#include <cmath>
#include <fstream>
#include <unistd.h>
#include <sstream>
#include <cstdlib>
#include <bits/ios_base.h>

using namespace std;
//complex data type: structure
struct comp
    {
        float real;
        float img;
    };

/************************function prototypes**************************
 * ******************************************************************/
float factorial(int); //Computes the factorial of an integer
float costheta(float[3],float); //computes costheta from a vector
float sintheta(float[3],float); //computes sintheta from a vector
float cosphi(float[3],float); //computes cosphi from a vector
float magnitude(float[3]); //computes the magnitude of a vector
string tostring(int i); //converts an integer to string
comp   compadd(comp,comp); //adds two complex numbers
comp   compmul(comp,comp); //multiplies two complex numbers
comp   scalmul(comp,float); //multiplies a scalar with a complex number
float compmag(comp); //returns the magnitude of a complex number
comp   ylmcalc(int,int,float,float,float); //calculates ylm(l=6)
comp   compow(comp, int); //power of complex number to an integer (may be negative also)
comp   conjugate(comp); //calculates the conjugate of a complex number
float  comdot(comp,comp);
float tetparameter(float[5][3]);

int main()
{  //===========paths and files====================================
    int number_of_files=1000;
    int protein_atoms=1231;
    float rcut=0.35;
    //=============Variables==========
    int atnum,atomsCount=1;
    float box[3];

    struct Atom
    {
        string id;
        string res;
        string type;
        int    num;
        double x,y,z;
    };


//==============Reading the file and oxygens of water=======================================

    for(int fnum=1;fnum<=number_of_files;fnum++)
    {
    string numtostring=tostring(fnum);
    string basename="conf_";
    string filename= basename+numtostring+".gro";
    ifstream infile(filename.c_str(),ios::in);
    if(infile.is_open())
        {
        cout<<filename<<" file is open!"<<endl;
        }
    else{
        cout<<"error"<<endl;
        }
    int i=0;
    string line;
    int atms;
    getline(infile,line);
    infile>>atms;
    cout<<"atoms= "<<atms<<endl;
    struct Atom atoms[atms+1];
    string s,temp;
    for (atomsCount=0;atomsCount<=atms;atomsCount++)
        {
        getline(infile,s);
        if (atomsCount!=0)
        {   atoms[atomsCount].id=s.substr(0,5);
            atoms[atomsCount].res=s.substr(5,5);
            atoms[atomsCount].type=s.substr(10,5);
            temp=(s.substr(15,5));
            atoms[atomsCount].num=::atoi(temp.c_str());
            temp=s.substr(20,8);
            atoms[atomsCount].x=::atof(temp.c_str());
            temp=s.substr(28,8);
            atoms[atomsCount].y=::atof(temp.c_str());
            temp=s.substr(36,8);
            atoms[atomsCount].z=::atof(temp.c_str());
            //cout<<atoms[atomsCount].num<<endl;
        }
        }
    infile>>box[0]>>box[1]>>box[2];
    cout<<box[0]<<" "<<box[1]<<" "<<box[2]<<endl;
    /**********************************************************************
     ************  Extracting oxygens of water ****************************
     **********************************************************************/
    int n_oxy=(atms-protein_atoms)/5,k=1;
    float* tetparam = new float[n_oxy+1];
    cout<<"oxygens="<<n_oxy<<endl;
    struct Atom oxygens[n_oxy+1];
    float* q6ij = new float[n_oxy+1];
    int* ncon = new int[n_oxy+1];
    for (int atomscount=protein_atoms+1;atomscount<=atms;atomscount++)
        {   int check;
            if (atomscount>protein_atoms)
            {
                check=(atomscount-protein_atoms)%5;
                if (check==1)
                {
                oxygens[k].id=atoms[atomscount].id;
                oxygens[k].type =atoms[atomscount].type;
                oxygens[k].res=atoms[atomscount].res;
                oxygens[k].num=atoms[atomscount].num;
                oxygens[k].x=atoms[atomscount].x;
                oxygens[k].y=atoms[atomscount].y;
                oxygens[k].z=atoms[atomscount].z;
                }
                else if (check==4)
                {
		k=k+1;
                }
            }

        }
    float swap,ct,st,cp;
    float* q6b = new float[n_oxy+1];
    float d,d1;
    float** vector = new float*[n_oxy+1];
    for(int i=0; i<n_oxy+1; i++)
    {
     	vector[i] = new float[3];
    }
    float nvec[10][3],cnvec[5][3],distance[10];
    int* n_neigh = new int[n_oxy+1];
    int** neigh = new int*[n_oxy+1];
    for(int i=0; i<n_oxy+1; i++)
    {
     	neigh[i] = new int[15];
    }
    comp** q6m = new comp*[n_oxy+1];
    for(int i=0; i<n_oxy+1; i++)
    {
     	q6m[i] = new comp[13];
    }
    comp q6mb[13];
    for (int i=1;i<=n_oxy;i++)
        { n_neigh[i]=0;
        for (int j=1;j<=n_oxy;j++)
            {   if (i!=j)
                {
                vector[j][0]=oxygens[i].x-oxygens[j].x;
                vector[j][1]=oxygens[i].y-oxygens[j].y;
                vector[j][2]=oxygens[i].z-oxygens[j].z;
                d1=magnitude(vector[j]);
                vector[j][0]=vector[j][0]-nearbyint(vector[j][0]/box[0])*box[0];
                vector[j][1]=vector[j][1]-nearbyint(vector[j][1]/box[1])*box[1];
                vector[j][2]=vector[j][2]-nearbyint(vector[j][2]/box[2])*box[2];
                d=magnitude(vector[j]);
                if (d<=rcut)
                    {   n_neigh[i]++;
                        neigh[i][n_neigh[i]]=j;
                        nvec[n_neigh[i]][0]=vector[j][0];
                        nvec[n_neigh[i]][1]=vector[j][1];
                        nvec[n_neigh[i]][2]=vector[j][2];
                        distance[n_neigh[i]]=d;
                    } //end of if d<=rcut
                } //end of i!=j if statement
            } //end of j loop
        for(int nnum=1;nnum<=n_neigh[i];nnum++)
            {
            for (int nnum2=nnum;nnum2<=n_neigh[i];nnum2++)
                {
                if (distance[nnum]>=distance[nnum2])
                    {
                    swap=distance[nnum];
                    distance[nnum]=distance[nnum2];
                    distance[nnum2]=swap;
                    swap=nvec[nnum][0];nvec[nnum][0]=nvec[nnum2][0];nvec[nnum2][0]=swap;
                    swap=nvec[nnum][1];nvec[nnum][1]=nvec[nnum2][1];nvec[nnum2][1]=swap;
                    swap=nvec[nnum][2];nvec[nnum][2]=nvec[nnum2][2];nvec[nnum2][2]=swap;
                    }//end of if loop to swap
                }//end of inner neighbor loop
            }//end of neighbor loop

        if (n_neigh[i]<=4)
        {
            for (int nnum=1;nnum<=4;nnum++)
            {
            cnvec[nnum][0]=nvec[nnum][0];
            cnvec[nnum][1]=nvec[nnum][1];
            cnvec[nnum][2]=nvec[nnum][2];
            }

        //tetparam[i]=tetparameter(cnvec);
        //cout<<i<<" "<<tetparam[i]<<endl;
        }
        for (int m=-6;m<=6;m++)
            {
                comp y6m,test;
                y6m.real=0.;
                y6m.img=0.;
                float vec[3];
                for (int k=1;k<=n_neigh[i];k++)
                    {
                        vec[0]=vector[neigh[i][k]][0];
                        vec[1]=vector[neigh[i][k]][1];
                        vec[2]=vector[neigh[i][k]][2];
                        d=magnitude(vec);
                        ct=costheta(vec,d);
                        st=sintheta(vec,d);
                        cp=cosphi(vec,d);
                        test=ylmcalc(m,6,ct,st,cp);
                        y6m=compadd(y6m,test);
                    } //end of neighbor loop
                if (n_neigh[i]!=0)
                {
                  float inv_neigh=n_neigh[i];
                  inv_neigh=(1/inv_neigh);
                  y6m=scalmul(y6m,inv_neigh);
                }
            q6m[i][m+6]=y6m;
            }//end of m loop
        } //end of i loop
    for (int cn1=1;cn1<=n_oxy;cn1++)
    {   ncon[cn1]=0;
        q6ij[cn1]=0.0;
        for (int cn2=1;cn2<=n_neigh[cn1];cn2++)
        {
           for(int mm=-6;mm<=6;mm++)
           {
               //cout<<cn1<<" "<<q6m[neigh[cn1][cn2]][mm+6].real<<" "<<q6m[neigh[cn1][cn2]][mm+6].img<<endl;
               q6ij[cn1]=q6ij[cn1]+comdot(q6m[cn1][mm+6],conjugate(q6m[neigh[cn1][cn2]][mm+6]));
               //cout<<cn1<<endl;
           }
        if (q6ij[cn1]>=0.2)
        {
            //cout<<cn1<<" "<<q6ij[cn1]<<endl;
            ncon[cn1]++;
        }
        }//end of neighbors loop inside cn1

    cout<<cn1<<" "<<ncon[cn1]<<endl;
    }//end of cn1 loop

    for (int i=1;i<=n_oxy;i++)
    {
        for (int m=0;m<=12;m++)
            {
                q6mb[m]=q6m[i][m];
            }//end of m loop
        for (int j=1;j<=n_neigh[i];j++)
        {
            for (int m=0;m<=12;m++)
            {   comp temp1;
                int numneigh;
                numneigh=neigh[i][j];
                temp1=q6m[numneigh][m];
                q6mb[m]=compadd(q6mb[m],temp1);
            }//end of m loop
        }//end of neigh loop
    float invnum=n_neigh[i]+1;
    invnum=1/invnum;
    for (int m=0;m<=12;m++)
    {
        q6mb[m]=scalmul(q6mb[m],invnum);
    }
    float sum=0.0;
    for (int m=0;m<=12;m++)
    {
        float t;
        t=compmag(q6mb[m]);
        sum=sum+pow(t,2.0);
    }
    q6b[i]=sum*(4*3.14)/13.0;
    q6b[i]=sqrt(q6b[i]);
    }//end of oxy loop

    ofstream outfile;
    //int sec=fnum+5001;
    //numtostring=tostring(sec);
    string ofilename ="q6b_"+numtostring;
    outfile.open(ofilename.c_str(),ios::out);
    if(outfile.is_open())
        {
        cout<<"outfile "<<numtostring<<" is being written!"<<endl;
        }
    else{
        cout<<"error_output"<<endl;
        }
    outfile<<"Sl no>residue_num>atomnum>qrbar>>n_con"<<endl;
  for(int i=1;i<=n_oxy;i++)
  {
    outfile<<i<<" "<<" "<<oxygens[i].id<<" "<<oxygens[i].num<<" "<<q6b[i]<<" "<<ncon[i]<<" "<<n_neigh[i]<<endl;
  }
  outfile.close();
  }//end of loop over files
  return 0;
} //end of main function

/**********************************************************************
  *=================Functions To be Called==============================
  **********************************************************************/
//Calculation of relavant trigonometric functions

float cosphi(float vector[3],float mag)
{
    float cp;
    cp=vector[2]/mag;
    return cp;
}

float sintheta(float vector[3],float mag)
{   float sp, t,st;
    t=pow(vector[0],2.0)+pow(vector[1],2.0);
    t=sqrt(t);
    sp=t/mag;
    st=vector[1]/(t);
    return st;
}

float costheta(float vector[3],float mag)
{   float ct ,t;
    t=pow(vector[0],2.0)+pow(vector[1],2.0);
    t=sqrt(t);
    ct=vector[0]/t;
    return ct;
}

// Magnitude of e vector
float magnitude(float vector[3])
{
    float mag;
    mag=pow(vector[0],2.0)+pow(vector[1],2.0)+pow(vector[2],2.0);
    mag=sqrt(mag);
    return mag;
}

string tostring(int count)
{
    ostringstream s;
    s << count;
    return s.str();
}

float factorial(int n)
{
  return (n == 1 || n == 0) ? 1 : factorial(n - 1) * n;
}

/***************************************************************
 ************Complex functions**********************************
 ***************************************************************/

comp   compadd(comp a,comp b)
{
    float p,q,r,s;
    comp ret;
    p=a.real;
    q=a.img;
    r=b.real;
    s=b.img;
    ret.real=(p+r);
    ret.img=(q+s);
    return ret;
}

comp compmul(comp a,comp b)
{
    float p,q,r,s;
    comp ret;
    p=a.real;
    q=a.img;
    r=b.real;
    s=b.img;
    ret.real=(p*r)-(q*s);
    ret.img=(q*r)+(p*s);
    return ret;
}

comp   scalmul(comp a,float b)
{
    float p,q;
    comp ret;
    p=a.real;
    q=a.img;
    ret.real=p*b;
    ret.img=q*b;
    return ret;
}

float compmag(comp a)
{
    float p,q,r;
    p=a.real;
    q=a.img;
    r=pow(p,2.0)+pow(q,2.0);
    r=sqrt(r);
    return r;

}

comp conjugate(comp a)
{
    a.img=-(a.img);
    return a;
}

comp compow(comp a, int b)
{
    int c;
    if (b<0)
    {
        c=-b;
    }
    else
    {
        c=b;
    }
    comp ret;
    ret.real=1;
    ret.img=0;
    for (int i=0;i<c;i++)
    {
        ret=compmul(ret,a);
    }
    float norm, rl,ig;

    if (b<0)
    {
        rl=ret.real;
        ig=ret.img;
        norm=pow(compmag(ret),2.0);
        ret.real=(rl/norm);
        ret.img=-(ig/norm);
    }
    return ret;
}

float comdot(comp a, comp b)
{
    float c;
    c=(a.real)*(b.real)+(a.img)*(b.img);
    return c;
}

/******************************************************************
 * *****************YLM VALUE CALCULATION**************************
 *****************************************************************/
comp   ylmcalc(int m,int n,float ct,float st,float cp)
{   int check;
    check=m;
    float pnm,term1,term2,term3,term,nmfactor,term1a,term2a,fact_factor,prefact;
    comp exp_term, ylm;
    exp_term.real =ct;
    exp_term.img  =st;
    exp_term=compow(exp_term,check);
    nmfactor=((2*n)+1)/(4*3.14);
    fact_factor=factorial(n-m)/factorial(n+m);
    prefact=nmfactor*fact_factor;
    prefact=sqrt(prefact);
    exp_term=scalmul(exp_term,prefact);
    if (n!=6)
    {
        cout<<"Wrong vale for l (n). It should be 6"<<endl;
    }
    else
    {
        if (m<=0)
        {
           m=-m;
           term1a=pow(-1,m);
           term2a=factorial(n-m)/factorial(n+m);
        }
        if (m==6)
        {
            pnm = (1/16.0)*166320.0;
            term1=pow(-1,m);
            term2=pow((1-pow(cp,2.0)),(m/2.0));
            pnm=pnm*term1*term2;
        }
        if (m==5)
        {
            pnm= (1/16.0)*(166320*cp);
            term1=pow(-1,m);
            term2=pow((1-pow(cp,2.0)),(m/2.0));
            pnm=pnm*term1*term2;
        }
        if (m==4)
        {
            pnm=(1/16.0)*(83160.0*pow(cp,2.0)-7560.0);
            term1=pow(-1,m);
            term2=pow((1-pow(cp,2.0)),(m/2.0));
            pnm=pnm*term1*term2;
        }
        if (m==3)
        {
            pnm=(1/16.0)*((27720.0*pow(cp,3.0))-(7560*cp));
            term1=pow(-1,m);
            term2=pow((1-pow(cp,2.0)),(m/2.0));
            pnm=pnm*term1*term2;
        }
        if (m==2)
        {
            pnm= (1/16.0)*((6930.0*pow(cp,4.0))-(3780.0*pow(cp,2.0))+210.0);
            term1=pow(-1,m);
            term2=pow((1-pow(cp,2.0)),(m/2.0));
            pnm=pnm*term1*term2;
        }
        if (m==1)
        {
            pnm= (1/16.0)*((1386.0*pow(cp,5.0))-(1260.0*pow(cp,3.0))+(210.0*cp));
            term1=pow(-1,m);
            term2=pow((1-pow(cp,2.0)),(m/2.0));
            pnm=pnm*term1*term2;
        }
        if (m==0)
        {
              pnm=(1/16.0)*((231.0*pow(cp,6.0))-(315.0*pow(cp,4.0))+(105.0*pow(cp,2.0))-5.0);
        }
        if (check<0)
        {
            pnm=pnm*term1a*term2a;
        }
        ylm=scalmul(exp_term,pnm);
    }//end of the else loop
    return ylm;
}

float tetparameter(float vec[5][3])
{
    float l1[3], l2[3], l3[3],l4[3],l5[3],l6[3],l[6], tetp=0.0,denom,numer;
    l1[0]=vec[1][0]-vec[2][0];l1[1]=vec[1][1]-vec[2][1];l1[2]=vec[1][2]-vec[2][2];
    l2[0]=vec[2][0]-vec[3][0];l2[1]=vec[2][1]-vec[3][1];l2[2]=vec[2][2]-vec[3][2];
    l3[0]=vec[3][0]-vec[4][0];l3[1]=vec[3][1]-vec[4][1];l3[2]=vec[3][2]-vec[4][2];
    l4[0]=vec[1][0]-vec[3][0];l4[1]=vec[1][1]-vec[3][1];l4[2]=vec[1][2]-vec[3][2];
    l5[0]=vec[1][0]-vec[4][0];l5[1]=vec[1][1]-vec[4][1];l5[2]=vec[1][2]-vec[4][2];
    l6[0]=vec[2][0]-vec[4][0];l6[1]=vec[2][1]-vec[4][1];l6[2]=vec[2][2]-vec[4][2];
    l[0]=magnitude(l1);l[1]=magnitude(l2);l[2]=magnitude(l3);l[3]=magnitude(l4);
    l[4]=magnitude(l5);l[5]=magnitude(l6);
    denom=0;numer=0;
    for (int i=0;i<6;i++)
    {
        denom=denom+pow(l[i],2.0);
        for(int j=0;j<6;j++)
        {
            if (i!=j)
            {
                numer=numer+pow((l[i]-l[j]),2.0);
            }
        }
    }
    numer=numer*6.0;
    denom=denom*15.0;
    //cout<<l[0]<<" "<<l[1]<<" "<<l[2]<<" "<<l[3]<<" "<<l[4]<<" "<<l[5]<<endl;
    //cout<<numer<<" "<<denom<<endl;
    tetp=numer/denom;
    return tetp;
}
