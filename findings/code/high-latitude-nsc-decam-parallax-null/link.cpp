// Input plane coordinates in arcsec, time d, negative observer factor in AU.
#include <algorithm>
#include <vector>
#include <cmath>
#include <cstdio>
using namespace std;
struct V{ double x,y;
 V operator-(V b)const{return {x-b.x,y-b.y};}
 V operator*(double f)const{return {x*f,y*f};}
 double dot(V a)const{return x*a.x+y*a.y;}
 double sq()const{return dot(*this);}
};
struct Row{double t; V x,p; double m;};
struct Ray{int i;double t;V x,p;double lo,hi;};
const double S=206264.806247;
double escape(double par){return .02433*par*sqrt(par/S);}
extern "C" void link4(int n,Row* data,double rmin,const char* fn,long long* count){
 FILE* out=fopen(fn,"wb");
 double bins[13];for(int i=0;i<=12;i++)bins[i]=S/rmin*pow(rmin/100000.,i/12.);
 double lim=bins[0]*1.003;
 vector<Ray> rays;
 for(int i=0;i<n;i++){
  auto a=data[i];rays.clear();
  for(int j=i+1;j<n;j++){
   auto b=data[j]; double t=b.t-a.t;
   if(t<7)continue;
   if(t>790)break;
   if(abs(a.m-b.m)>1.)continue;
   auto x=b.x-a.x,p=b.p-a.p;
   double pp=p.sq(),proj=p.dot(x)/max(pp,1.e-18);
   double hi=lim,lo=bins[12]*.90;
   if((x-p*clamp(proj,lo,hi)).sq()>pow(.85+1.08*escape(hi)*t,2))continue;
   // Log-distance intervals, retaining all continuous admissible values.
   bool keep=false;
   for(int l=0;l<12;l++){
    double h=bins[l]*1.003,g=bins[l+1]*.997;
    if((x-p*clamp(proj,g,h)).sq()<=pow(.85+1.08*escape(h)*t,2)){
     if(!keep)hi=h;
     lo=g; keep=true;
    }
   }
   if(keep)rays.push_back({j,t,x,p,lo,hi});
  }
  count[0]+=rays.size();
  for(auto &c:rays){
   if(c.t<35)continue;
   if(c.t>450)break;
   for(auto &b:rays){
    if(b.t>c.t-7)break;
    double lo=max(b.lo,c.lo),hi=min(b.hi,c.hi);
    if(hi<lo||abs(data[c.i].m-data[b.i].m)>1.)continue;
    double f=b.t/c.t;
    V u=b.x-c.x*f,q=b.p-c.p*f,k=(c.x-b.x)*b.t;
    double qq=q.sq();
    if(qq<0.01)continue;
    double p=clamp(q.dot(u)/qq,lo,hi);
    double z=1.08*escape(hi)/S;
    if((u-q*p).sq()>pow(.82+z*sqrt(k.sq()),2))continue;
    double dp=(.82+z*sqrt(k.sq()))/sqrt(qq);
    hi=min(hi,p+dp);lo=max(lo,p-dp);
    if((c.x-c.p*p).sq()>pow(.85+1.08*escape(hi)*c.t+sqrt(c.p.sq())*dp,2))continue;
    count[1]++;
    // Later nights must fall inside the prediction envelope of the first three.
    for(auto &d:rays){
     if(d.t<c.t+7||d.hi<lo||d.lo>hi)continue;
     double g=d.t/c.t;
     auto v=d.x-c.x*g,h=d.p-c.p*g,l=(c.x-d.x)*d.t;
     double bound=1.1*escape(hi)/S;
     if((v-h*p).sq()>pow(.85*g+dp*sqrt(h.sq())+bound*sqrt(l.sq()),2))continue;
     double w=1/(g*g);
     double A=qq+w*h.sq(),B=q.dot(k)+w*h.dot(l),C=k.sq()+w*l.sq(),D=q.dot(u)+w*h.dot(v),E=k.dot(u)+w*l.dot(v);
     double vz=clamp((E-B*D/A)/max(1e-18,C-B*B/A),-bound,bound);
     double pp=clamp((D-B*vz)/A,lo,hi);
     if((u-q*pp-k*vz).sq()>.82*.82||(v-h*pp-l*vz).sq()>.85*.85*g*g)continue;
     if((c.x-c.p*pp-c.x*(-vz*c.t)).sq()>pow(.86+1.1*escape(pp)*c.t,2))continue;
     double mm=data[d.i].m;if(abs(mm-data[b.i].m)>1.||abs(mm-data[c.i].m)>1.)continue;
     double row[]={double(i),double(b.i),double(c.i),double(d.i),pp,vz};
     fwrite(row,sizeof(double),6,out);count[2]++;
    }
   }
  }
 }
 fclose(out);
}
