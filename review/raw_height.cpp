// Morse height straight from [FMS] definitions, on all cells of the Lefschetz complex (vertices, edges, faces).
// Every matching of facet pairs in all degrees, acyclicity = no closed regular path (DFS on the cell digraph),
// cancellation = Definition 2 pair by pair. height(X)=0 if boundaryless, else 1+min over nonempty gradients. Memoised.
// usage: raw_height kx p m x_1..x_N | raw_height mat p m row_1..row_n (2-grade complex X_M) | gen p m entries
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <algorithm>
using namespace std; static int P; typedef vector<vector<int>> Mat;
struct Cx{vector<int>dim;Mat k;}; // k[x][y]=kappa(x,y), x facet of y
static int inv(int a){a%=P;for(int b=1;b<P;b++)if(a*b%P==1)return b;abort();}
static Cx cancel(const Cx&X,int s,int t){int n=X.dim.size();Cx Y;int iv=inv(X.k[s][t]);vector<int>id;for(int i=0;i<n;i++)if(i!=s&&i!=t){id.push_back(i);Y.dim.push_back(X.dim[i]);}
  for(int x:id){vector<int>r;for(int y:id){int z=(X.k[x][y]-iv*X.k[s][y]%P*X.k[x][t])%P;r.push_back((z+P)%P);}Y.k.push_back(r);}return Y;}
static bool acyclic(const Cx&X,const vector<int>&up){int n=X.dim.size();vector<int>st(n,0);
  // arcs: x->up[x]; y->x if x facet of y and up[x]!=y
  struct D{const Cx&X;const vector<int>&up;vector<int>&st;int n;bool cyc(int v){st[v]=1;for(int w=0;w<n;w++){bool a=(up[v]==w)||(X.k[w][v]&&up[w]!=v);if(!a)continue;if(st[w]==1)return true;if(!st[w]&&cyc(w))return true;}st[v]=2;return false;}}d{X,up,st,n};
  for(int i=0;i<n;i++)if(!st[i]&&d.cyc(i))return false;return true;}
static bool bdless(const Cx&X){for(auto&r:X.k)for(int z:r)if(z)return false;return true;}
static map<pair<vector<int>,Mat>,int> memo; static unsigned long long ng=0;
static bool le(const Cx&X,int h); // height<=h
static bool rec(const Cx&X,const vector<pair<int,int>>&prs,size_t i,vector<int>&up,vector<char>&us,int cnt,int h){
  if(i==prs.size()){if(!cnt)return false;ng++;Cx Y;Y=X;vector<int>alive(X.dim.size());for(size_t j=0;j<alive.size();j++)alive[j]=j;
    for(size_t s=0;s<up.size();s++)if(up[s]>=0){int a=find(alive.begin(),alive.end(),(int)s)-alive.begin(),b=find(alive.begin(),alive.end(),up[s])-alive.begin();
      if(!Y.k[a][b]){puts("pivot vanished: Theorem 3 violated");abort();}Y=cancel(Y,a,b);alive.erase(alive.begin()+max(a,b));alive.erase(alive.begin()+min(a,b));}
    return le(Y,h-1);}
  auto[s,t]=prs[i];
  if(!us[s]&&!us[t]){us[s]=us[t]=1;up[s]=t;if(acyclic(X,up)&&rec(X,prs,i+1,up,us,cnt+1,h))return true;up[s]=-1;us[s]=us[t]=0;}
  return rec(X,prs,i+1,up,us,cnt,h);}
static bool le(const Cx&X,int h){if(bdless(X))return true;if(h==0)return false;auto key=make_pair(X.dim,X.k);key.first.push_back(1000+h);auto it=memo.find(key);if(it!=memo.end())return it->second;
  vector<pair<int,int>>p;int n=X.dim.size();for(int s=0;s<n;s++)for(int t=0;t<n;t++)if(X.k[s][t])p.push_back({s,t});
  vector<int>up(n,-1);vector<char>us(n,0);bool r=rec(X,p,0,up,us,0,h);memo[key]=r;return r;}
int main(int c,char**v){bool kx=!strcmp(v[1],"kx");P=atoi(v[2]);int m=atoi(v[3]),N=c-4;bool gen=!strcmp(v[1],"gen");if(gen)N/=m;Cx X;int V=kx?N:0,E=kx?2*N:N,n=V+E+m;X.dim.assign(n,0);X.k.assign(n,vector<int>(n,0));
  for(int i=0;i<E;i++)X.dim[V+i]=1;for(int j=0;j<m;j++)X.dim[V+E+j]=2;
  if(gen)for(int i=0;i<N;i++)for(int j=0;j<m;j++)X.k[i][N+j]=atoi(v[4+i*m+j])%P;
  else for(int i=0;i<N;i++){unsigned x=strtoul(v[4+i],0,10);if(kx)for(int s=0;s<2;s++){X.k[(i+1)%N][V+s*N+i]=1;X.k[i][V+s*N+i]=P-1;}
    for(int j=0;j<m;j++){if(x>>j&1)X.k[V+i][V+E+j]=1;else if(kx)X.k[V+N+i][V+E+j]=1;}}
  int h=0;while(!le(X,h))h++;printf("height %d (gradients tried %llu)\n",h,ng);return 0;}
