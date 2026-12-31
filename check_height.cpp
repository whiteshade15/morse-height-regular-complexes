// Decide MH(K_X) for an explicit X over F_p. usage: check_height p m row_1 ... row_N   (row_i = bitmask of polygons using a_i)
// Round 1: every acyclic matching edges/polygons (incl. partial). Round 2: free-face collapse. Then a random search for 3 rounds.
#include <bits/stdc++.h>
using namespace std; typedef unsigned u; typedef unsigned long long ull; int P,m,N,R; int iv[100000];
typedef array<int,20> Row; Row A[64]; u nz[64]; int pr[32]; ull leaves=0,nodes=0; mt19937 g(7);
u mask(const Row&r){u z=0;for(int j=0;j<m;j++)if(r[j])z|=1u<<j;return z;}
bool coll(const vector<Row>&r,u al){vector<u>z;for(auto&x:r)z.push_back(mask(x));bool ch=1;while(al&&ch){ch=0;for(u w:z){w&=al;if(w&&!(w&(w-1))){al^=w;ch=1;}}}return !al;}
bool acyc(u S){while(S){u rem=0;for(u t=S;t;t&=t-1){int d=__builtin_ctz(t);if(!(nz[pr[d]]&S&~(1u<<d)))rem|=1u<<d;}if(!rem)return false;S&=~rem;}return true;}
void piv(vector<Row>&r,vector<int>&id,int i,int c){Row p=r[i];long long q=iv[p[c]];vector<Row>s;vector<int>t;for(int j=0;j<(int)r.size();j++)if(j!=i){Row x=r[j];if(x[c]){long long f=x[c]*q%P;for(int k=0;k<m;k++)x[k]=((x[k]-f*p[k])%P+P)%P;}bool any=0;for(int k=0;k<m;k++)any|=x[k]!=0;if(any){s.push_back(x);t.push_back(id[j]);}}r=s;id=t;}
bool rec(int c,u S,const vector<Row>&r,const vector<int>&id){nodes++;if(c==m){leaves++;return coll(r,((1u<<m)-1)&~S);}
 for(int i=0;i<(int)r.size();i++)if(nz[id[i]]>>c&1){pr[c]=id[i];if(!acyc(S|1u<<c))continue;auto r2=r;auto i2=id;piv(r2,i2,i,c);if(rec(c+1,S|1u<<c,r2,i2))return true;}
 return rec(c+1,S,r,id);}
vector<Row> rgrad(vector<Row> r,u al,u&S){ // random gradient on columns al
 int n=r.size();for(int i=0;i<n;i++)nz[i]=mask(r[i]);vector<int>id(n),o;iota(id.begin(),id.end(),0);for(int c=0;c<m;c++)if(al>>c&1)o.push_back(c);shuffle(o.begin(),o.end(),g);S=0;int stop=o.size()-(g()%4?0:g()%4);
 for(int k=0;k<stop;k++){int c=o[k];vector<int>cd;for(int i=0;i<(int)r.size();i++)if(nz[id[i]]>>c&1){pr[c]=id[i];if(acyc(S|1u<<c))cd.push_back(i);}if(cd.empty())continue;int i=cd[g()%cd.size()];pr[c]=id[i];S|=1u<<c;piv(r,id,i,c);}return r;}
int main(int c,char**v){P=atoi(v[1]);m=atoi(v[2]);N=c-3;R=2*N;for(int x=1;x<P;x++){long long r=1,b=x;int e=P-2;while(e){if(e&1)r=r*b%P;b=b*b%P;e>>=1;}iv[x]=r;}
 vector<Row>r(R);vector<int>id(R);for(int i=0;i<N;i++){u x=strtoul(v[3+i],0,10);for(int j=0;j<20;j++){r[i][j]=j<m?(x>>j&1):0;r[N+i][j]=j<m?1-r[i][j]:0;}}for(int i=0;i<R;i++)id[i]=i;
 {auto q=r;auto t=id;int k=0;for(int j=0;j<m;j++)for(int i=0;i<(int)q.size();i++)if(q[i][j]){piv(q,t,i,j);k++;break;}printf("p=%d rank %d of %d polygons\n",P,k,m);if(k<m){puts("not full column rank: method not applicable");return 1;}}
 bool f=0;for(long t=0;t<3000000&&!f;t++){u S,S2;auto a=rgrad(r,(1u<<m)-1,S);u al=((1u<<m)-1)&~S;if(coll(a,al)){puts("height <= 2");return 0;}auto b=rgrad(a,al,S2);if(coll(b,al&~S2)){printf("height <= 3 (random trial %ld)\n",t);f=1;}}
 if(!f)puts("no 3-round elimination found");
 for(int i=0;i<R;i++)nz[i]=mask(r[i]);auto t0=clock();bool z=rec(0,0,r,id);printf("two rounds suffice: %s (nodes %llu, complete first gradients tested %llu, %.0fs)\n",z?"YES":"NO",nodes,leaves,(clock()-t0)/1e6);}
