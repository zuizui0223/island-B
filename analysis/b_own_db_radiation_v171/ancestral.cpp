// Single-area ancestral state reconstruction. Outside=0, local islands=1..K-1.
// Uniform weighting across all optimal Sankoff histories, or fixed-rate F81
// endpoint posterior (not number of continuous-time transitions).
#include <iostream>
#include <vector>
#include <cmath>
#include <limits>
#include <iomanip>
#include <cstdint>
#include <algorithm>
#include <cassert>
using namespace std;
const double NI=-numeric_limits<double>::infinity();
double ladd(double a,double b){if(a==NI)return b;if(b==NI)return a;if(a<b)swap(a,b);return a+log1p(exp(b-a));}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(12);
 int id,n,k,mode;double rate;
 while(cin>>id>>n>>k>>mode>>rate){
  assert(n>=2&&k>=2&&k<=63);
  vector<int>pa(n);vector<double>len(n);vector<uint64_t>mask(n);vector<vector<int>>ch(n);
  for(int u=0;u<n;u++){cin>>pa[u]>>len[u]>>mask[u];if(u>0){assert(pa[u]>=0&&pa[u]<u);ch[pa[u]].push_back(u);}}
  vector<vector<int>>cost(n,vector<int>(k,0));vector<vector<double>>lk(n,vector<double>(k,0)),msg(n,vector<double>(k,NI));vector<vector<int>>mc(n,vector<int>(k,0));
  auto ltrans=[&](int u,int s,int t){double pi=(t==0?.5:.5/(k-1));double a=exp(-rate*max(1e-8,len[u]));return log((s==t?a:0)+(1-a)*pi);};
  for(int u=n-1;u>=0;u--){
   if(ch[u].empty()){assert(mask[u]);for(int s=0;s<k;s++)if(!(mask[u]&(uint64_t(1)<<s))){cost[u][s]=1000000;lk[u][s]=NI;}}
   for(int v:ch[u])for(int s=0;s<k;s++){if(mode==0)cost[u][s]+=mc[v][s];lk[u][s]+=msg[v][s];}
   if(u==0)continue;
   for(int s=0;s<k;s++){
    if(mode==0){
     int best=100000000;for(int t=0;t<k;t++)best=min(best,cost[u][t]+int(s!=t));mc[u][s]=best;
     for(int t=0;t<k;t++)if(cost[u][t]+int(s!=t)==best)msg[u][s]=ladd(msg[u][s],lk[u][t]);
    }else for(int t=0;t<k;t++)msg[u][s]=ladd(msg[u][s],lk[u][t]+ltrans(u,s,t));
   }
  }
  assert(isfinite(lk[0][0]));
  vector<vector<double>>post(n,vector<double>(k,0));post[0][0]=1.0;
  double in=0,out=0,move=0,branch=0,regsplit=0,samesplit=0,tiplocal=0,changes=0;
  for(int u=0;u<n;u++){
   if(ch[u].empty()){tiplocal+=1-post[u][0];continue;}
   if(u>0)branch+=(1-post[u][0])*(ch[u].size()-1);
   for(int s=0;s<k;s++){
    double ps=post[u][s];if(ps<=0)continue;
    double su=0,none=1,ss=0,ns=1;
    for(int v:ch[u]){
     if(!isfinite(msg[v][s]))continue;
     double local=0,same=0,z=0;
     for(int t=0;t<k;t++){
      if(mode==0&&cost[v][t]+int(s!=t)!=mc[v][s])continue;
      double q=exp(lk[v][t]+(mode?ltrans(v,s,t):0)-msg[v][s]);if(!isfinite(q))q=0;
      double pq=ps*q;post[v][t]+=pq;z+=q;if(t>0)local+=q;if(s==t)same+=q;
      if(s==0&&t>0)in+=pq;
      if(s>0&&t==0)out+=pq;
      if(s>0&&t>0&&t!=s)move+=pq;
      if(s!=t)changes+=pq;
     }
     assert(abs(z-1)<1e-6);
     su+=local;none*=max(0.0,1-local);ss+=same;ns*=max(0.0,1-same);
    }
    if(s>0&&u>0){regsplit+=ps*(su-1+none);samesplit+=ps*(ss-1+ns);}
   }
  }
  assert(abs(tiplocal-(in-out+branch))<1e-5*(1+tiplocal));
  assert(abs(changes-(in+out+move))<1e-6*(1+changes));
  if(mode==0)assert(abs(changes-cost[0][0])<1e-5*(1+changes));
  cout<<id<<' '<<in<<' '<<out<<' '<<move<<' '<<branch<<' '<<regsplit<<' '<<samesplit<<' '<<tiplocal<<' '<<changes<<' '<<(mode?lk[0][0]:double(cost[0][0]))<<"\n";
 }
}
