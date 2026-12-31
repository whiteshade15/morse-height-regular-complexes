// F_2 bitmask: decide whether K_X (N digons, m polygons, full column rank) has Morse height <= 2.
// Enumerates all first gradients (acyclic matchings) by DFS; second round tested by greedy free-face collapse.
#include <bits/stdc++.h>
using namespace std; typedef unsigned u; int N,m,R; u A[64];
int perm[32]; unsigned long long nodes,lim; mt19937 g(1);
static inline bool coll(const u*r,int n,u al){bool ch=1;while(al&&ch){ch=0;for(int i=0;i<n;i++){u z=r[i]&al;if(z&&!(z&(z-1))){al^=z;ch=1;}}}return !al;}
// reach[c]: set of matched columns reachable; keep simple: recompute acyclicity on original
int pr[32];
bool acyc(u S){ // columns S matched, pr[c]=row. arc c->d if A[pr[d]] has bit c
 while(S){u rem=0;for(u t=S;t;t&=t-1){int d=__builtin_ctz(t);if(!(A[pr[d]]&S&~(1u<<d)))rem|=1u<<d;}if(!rem)return false;S&=~rem;}return true;}
int rec(int k,u S,const u*r,int n,const int*id){nodes++;if(nodes>lim)return -1;
 if(k==m)return coll(r,n,((1u<<m)-1)&~S);
 int c=perm[k];u b=1u<<c;u q[64];int jd[64];
 for(int i=0;i<n;i++)if(A[id[i]]&b){ // incidence in the original complex
  pr[c]=id[i];if(!acyc(S|b))continue; if(!(r[i]&b)){puts("BUG");exit(1);}
  int z=0;for(int j=0;j<n;j++)if(j!=i){u w=(r[j]&b)?r[j]^r[i]:r[j];if(w){q[z]=w;jd[z++]=id[j];}}
  int s=rec(k+1,S|b,q,z,jd);if(s)return s;}
 return rec(k+1,S,r,n,id);}
int rk(vector<u>a){int r=0;for(int c=0;c<m;c++){int k=r;while(k<(int)a.size()&&!(a[k]>>c&1))k++;if(k==(int)a.size())continue;swap(a[k],a[r]);for(int i=0;i<(int)a.size();i++)if(i!=r&&(a[i]>>c&1))a[i]^=a[r];r++;}return r;}
int le2(unsigned long long L){nodes=0;lim=L;int id[64];for(int i=0;i<R;i++)id[i]=i;return rec(0,0,A,R,id);}
int solve(){ // random restarts then exhaustive
 iota(perm,perm+m,0);for(int t=0;t<300;t++){shuffle(perm,perm+m,g);int id[64];vector<int>o(R);iota(o.begin(),o.end(),0);shuffle(o.begin(),o.end(),g);u B[64];for(int i=0;i<R;i++){B[i]=A[o[i]];id[i]=o[i];}nodes=0;lim=3000;if(rec(0,0,B,R,id)==1)return 1;}
 return le2(4000000000ull);}

// local search: minimise the success rate of random first gradients; exhaustive check when it reaches 0
double rate(int S){int ok=0;for(int t=0;t<S;t++){shuffle(perm,perm+m,g);u r[64];int id[64];int n=R;for(int i=0;i<R;i++){r[i]=A[i];id[i]=i;}u SS=0;
  int stop=g()%4? m : m-1-(int)(g()%3);
  for(int k=0;k<stop;k++){int c=perm[k];u b=1u<<c;int cand[64],z=0;for(int i=0;i<n;i++)if(A[id[i]]&b){pr[c]=id[i];if(acyc(SS|b))cand[z++]=i;}if(!z)continue;int i=cand[g()%z];pr[c]=id[i];SS|=b;int q=0;u ri=r[i];for(int j=0;j<n;j++)if(j!=i){u w=(r[j]&b)?r[j]^ri:r[j];if(w){r[q]=w;id[q++]=id[j];}}n=q;}
  if(coll(r,n,((1u<<m)-1)&~SS))ok++;}return ok/(double)S;}
int main(int c,char**v){N=atoi(v[1]);m=atoi(v[2]);R=2*N;g.seed(atoi(v[3]));int sec=atoi(v[4]);auto T0=time(0);u F=(1u<<m)-1;iota(perm,perm+m,0);
 auto rnd=[&]{do{for(int i=0;i<N;i++){A[i]=g()&F;A[N+i]=A[i]^F;}}while(rk(vector<u>(A,A+R))<m);};rnd();int S=3000;double cur=rate(S);
 while(time(0)-T0<sec){u sv[64];memcpy(sv,A,sizeof A);int k=1+g()%2;while(k--){int i=g()%N;A[i]^=1u<<(g()%m);A[N+i]=A[i]^F;}
  if(rk(vector<u>(A,A+R))<m){memcpy(A,sv,sizeof A);continue;}
  double x=rate(S);if(x<=cur*1.03){cur=x;if(cur<0.002){double y=rate(30000);cur=y;if(y==0){iota(perm,perm+m,0);int s=(printf("candidate:"),[&]{for(int i=0;i<N;i++)printf(" %u",A[i]);puts("");fflush(stdout);}(),le2(40000000000ull));printf("N=%d m=%d zero-rate; exhaustive=%d nodes %llu rows:",N,m,s,nodes);for(int i=0;i<N;i++)printf(" %u",A[i]);printf(" t=%lds\n",(long)(time(0)-T0));fflush(stdout);if(s==0)return 0;if(s==1)cur=1e-5;}}}else memcpy(A,sv,sizeof A);}
 printf("N=%d m=%d end rate %g rows:",N,m,cur);for(int i=0;i<N;i++)printf(" %u",A[i]);puts("");}
