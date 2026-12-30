// Factorial binary-area CTMC. Joint range is the vector of simultaneous island presences.
// Exact marginal and joint endpoint summaries by factorization, no 2^K enumeration.
#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <cstdint>
#include <cassert>
#include <iomanip>
#include <algorithm>
using namespace std;
using V=array<double,2>;using M=array<double,4>;
const double gx[]={-.9602898564975363,-.7966664774136267,-.5255324099163290,-.1834346424956498,.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
const double gw[]={.1012285362903763,.2223810344533745,.3137066458778873,.3626837833783620,.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
M trans(double t,double g,double l){double a=-expm1(-(g+l)*t),b=g/(g+l)*a,c=l/(g+l)*a;return {1-b,b,c,1-c};}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(13);
 int id,n,k,unc;double gain,loss;
 while(cin>>id>>n>>k>>unc>>gain>>loss){
  // k includes state 0 in the v171 data encoding; here bit 0 is not an island.
  assert(n>=2&&k>=2&&k<=63&&gain>0&&loss>0);
  double g=gain/(k-1),l=loss;
  vector<int>pa(n);vector<double>len(n);vector<uint64_t>mask(n);vector<vector<int>>ch(n);
  for(int u=0;u<n;u++){cin>>pa[u]>>len[u]>>mask[u];if(u>0){assert(pa[u]>=0&&pa[u]<u&&len[u]>=0);ch[pa[u]].push_back(u);}}
  vector<M>T(n); vector<vector<M>> bridge(n); vector<vector<double>> prodtime(n);
  double total=0;vector<int>nseg(n);
  for(int u=1;u<n;u++){T[u]=trans(len[u],g,l);total+=len[u];if(len[u]==0)continue;nseg[u]=max(1,int(ceil(len[u]*(g+l)/2)));int N=8*nseg[u];bridge[u].resize(N);prodtime[u].assign(N,1);
   for(int j=0;j<N;j++){double z=(j/8+.5*(1+gx[j%8]))/nseg[u];M a=trans(len[u]*z,g,l),b=trans(len[u]*(1-z),g,l);for(int i=0;i<2;i++)for(int h=0;h<2;h++){int s=2*i+h;bridge[u][j][s]=T[u][s]>0?a[2*i]*b[h]/T[u][s]:0;}}
  }
  vector<double>none(n,1),bothnone(n,1),allkidsnone(n,1),parentkidsnone(n,1),gains(n,0),losses(n,0),gain_given_parentnone(n,0),sameislandsplit(n,0);
  double loglik=0;
  int observed_tips=0,observed_occ=0,observed_multi=0;
  for(int u=0;u<n;u++)if(ch[u].empty()){int b=__builtin_popcountll(mask[u]>>1);observed_tips+=b>0;observed_occ+=b;observed_multi+=b>1;}
  double expected_occ=0,occ_branch=0;
  for(int island=1;island<k;island++){
   vector<V>down(n,V{1,1}),msg(n,V{1,1}),post(n,V{0,0}); vector<M>joint(n);
   for(int u=n-1;u>=0;u--){
    if(ch[u].empty()){
     bool present=mask[u]&(uint64_t(1)<<island);
     if(present)down[u]={0,1};
     else if(unc&&(mask[u]>>1))down[u]={1,1}; // unknown unrecorded local-island absence for observed-local species only
     else down[u]={1,0};
    }
    for(int v:ch[u]){for(int s=0;s<2;s++){msg[v][s]=T[v][2*s]*down[v][0]+T[v][2*s+1]*down[v][1];down[u][s]*=msg[v][s];}
      double norm=max(down[u][0],down[u][1]);assert(norm>0);down[u][0]/=norm;down[u][1]/=norm;loglik+=log(norm);}
   }
   assert(down[0][0]>0);loglik+=log(down[0][0]);post[0]={1,0};
   for(int u=0;u<n;u++){
    none[u]*=post[u][0];
    if(ch[u].empty()){expected_occ+=post[u][1];continue;}
    occ_branch+=post[u][1]*(ch[u].size()-1); V pk{1,1};double sum1=0;
    for(int v:ch[u]){
     for(int s=0;s<2;s++)for(int h=0;h<2;h++){int j=2*s+h;double q=msg[v][s]>0?T[v][j]*down[v][h]/msg[v][s]:0;joint[v][j]=post[u][s]*q;post[v][h]+=joint[v][j];}
     assert(abs(post[v][0]+post[v][1]-1)<1e-8);
     bothnone[v]*=joint[v][0];gains[v]+=joint[v][1];losses[v]+=joint[v][2];
     if(post[u][0]>0)gain_given_parentnone[v]+=joint[v][1]/post[u][0];
     for(int s=0;s<2;s++)if(post[u][s]>0)pk[s]*=joint[v][2*s]/post[u][s];else pk[s]=0;
     sum1+=joint[v][3];
     for(int j=0;j<int(bridge[v].size());j++){double z=0;for(int h=0;h<4;h++)z+=joint[v][h]*bridge[v][j][h];prodtime[v][j]*=max(0.,min(1.,z));}
    }
    allkidsnone[u]*=post[u][0]*pk[0]+post[u][1]*pk[1];parentkidsnone[u]*=post[u][0]*pk[0];
    sameislandsplit[u]+=sum1-post[u][1]*(1-pk[1]);
   }
  }
  double entry=0,exit=0,localgains=0,externalgains=0,branch=0,regional=0,samesplit=0,tips=0,localtime=0,gainssum=0,losssum=0;
  for(int u=0;u<n;u++){
   if(u>0){
    entry+=none[pa[u]]-bothnone[u];exit+=none[u]-bothnone[u];
    double ex=none[pa[u]]*gain_given_parentnone[u];externalgains+=ex;localgains+=gains[u]-ex;gainssum+=gains[u];losssum+=losses[u];
    for(int j=0;j<int(prodtime[u].size());j++)localtime+=len[u]/(2*nseg[u])*gw[j%8]*(1-prodtime[u][j]);
   }
   if(ch[u].empty()){tips+=1-none[u];continue;}
   branch+=(1-none[u])*(ch[u].size()-1);
   double z=0;for(int v:ch[u])z+=1-none[u]-none[v]+bothnone[v];
   regional+=z-(1-none[u]-allkidsnone[u]+parentkidsnone[u]);samesplit+=sameislandsplit[u];
  }
  assert(abs(tips-(entry-exit+branch))<1e-6*(1+tips));assert(abs(gainssum-(externalgains+localgains))<1e-7*(1+gainssum));
  assert(abs(expected_occ-(gainssum-losssum+occ_branch))<1e-6*(1+expected_occ));assert(abs(tips-observed_tips)<1e-7*(1+tips));assert(unc||abs(expected_occ-observed_occ)<1e-7*(1+expected_occ));
  assert(localtime>=-1e-7&&localtime<=total+1e-7&&regional<=branch+1e-7);
  cout<<id<<' '<<entry<<' '<<exit<<' '<<localgains<<' '<<externalgains<<' '<<branch<<' '<<regional<<' '<<samesplit<<' '<<tips<<' '<<expected_occ<<' '<<observed_occ<<' '<<observed_multi<<' '<<gainssum<<' '<<losssum<<' '<<localtime<<' '<<total<<' '<<occ_branch<<' '<<loglik<<"\n";
 }
}
