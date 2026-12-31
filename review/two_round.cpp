// Independent decision of "Morse height of a full-column-rank matrix <= 2" (referee's program).
// Principle: if V1,V2 kill D (n x m, rank m), the m used rows R form an invertible B=D[R,all]. With blocks
// B=[[B11,B12],[B21,B22]] the second pivot block is the Schur complement S=B22-B21 B11^-1 B12, and S^-1 is the block
// (C2,R2) of W=B^-1. S is triangular in some orders iff S^-1 is (reversed orders).  Hence: height<=2 iff for some
// basis R there are R1,C1 (|R1|=|C1|) with B[R1,C1] and W[C\C1,R\R1] both permutable to triangular, nonzero diagonal.
// One of the two blocks has size >= ceil(m/2): enumerate all triangular blocks of that size in B and in W, test the other.
// usage: two_round kx p m x_1..x_N   (x_i bitmask over polygons using a_i)
//        two_round mat p m row_1..row_n (0/1 rows)  |  gen p m e_11 e_12 .. (all entries, row by row)      env ALLR=1: with kx, enumerate every m-subset of rows
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <cstring>
#include <ctime>
using namespace std; typedef unsigned u; typedef unsigned long long U; typedef long long ll;
static ll P; static int m; static U nb=0,trB=0,trW=0,nodes=0; static bool found=false;
static ll pw(ll b,ll e){ll r=1;b%=P;while(e){if(e&1)r=(__int128)r*b%P;b=(__int128)b*b%P;e>>=1;}return r;}
// rows Z[i] (masks). Is Z[I,J] triangular-izable with nonzero diagonal? (|I|=|J|)
static bool tri(const u*Z,u I,u J){
  while(J){bool ok=false;for(u t=I;t;t&=t-1){int i=__builtin_ctz(t);u w=Z[i]&J;if(w&&!(w&(w-1))){J^=w;I^=1u<<i;ok=true;break;}}
    if(!ok)return false;}
  return true;}
struct Enum{const u*Z;const u*Other;int K;U*cnt;u full;bool isB;u sI,sJ;int ro[20];u co[20];
  // canonical order: each matched set is generated only as the lexicographically least topological order of its rows
  // (row i may not come after a larger row ro[p] when Z[i] vanishes on co[p..k-1]); this removes duplicates, no set is lost
  // chain: A = columns vanishing on all rows chosen so far; next pair (i,j): j in A, Z[i][j]!=0; then A &= ~Z[i]
  void go(int k,u I,u J,u A){nodes++;
    if(k>=K){++*cnt; // other block: rows = complement of J, columns = complement of I
      if(tri(Other,full&~J,full&~I)){found=true;sI=I;sJ=J;return;}}
    for(int i=0;i<m;i++)if(!(I>>i&1)){u h=Z[i]&A;if(!h)continue;u A2=A&~Z[i];
      if(k+1+__builtin_popcount(A2)<K)continue;
      bool dup=false;for(int p=k-1;p>=0&&!(Z[i]&co[p]);p--)if(ro[p]>i){dup=true;break;}if(dup)continue;
      for(u t=h;t;t&=t-1){ro[k]=i;co[k]=t&-t;go(k+1,I|1u<<i,J|(t&-t),A2);if(found)return;}}}
};
static vector<vector<ll>> D; static vector<string> nm;
static void test(const vector<int>&R){ // R: m rows
  ll a[20][40];
  for(int i=0;i<m;i++){for(int j=0;j<m;j++){a[i][j]=D[R[i]][j];a[i][m+j]=i==j;}}
  for(int c=0;c<m;c++){int q=c;while(q<m&&!a[q][c])q++;if(q==m)return;if(q!=c)for(int j=0;j<2*m;j++)swap(a[q][j],a[c][j]);
    ll iv=pw(a[c][c],P-2);for(int j=0;j<2*m;j++)a[c][j]=(__int128)a[c][j]*iv%P;
    for(int i=0;i<m;i++)if(i!=c&&a[i][c]){ll f=a[i][c];for(int j=0;j<2*m;j++)a[i][j]=((a[i][j]-(ll)((__int128)f*a[c][j]%P))%P+P)%P;}}
  nb++;u B[20],W[20];
  for(int i=0;i<m;i++){B[i]=W[i]=0;for(int j=0;j<m;j++){if(D[R[i]][j])B[i]|=1u<<j;if(a[i][m+j])W[i]|=1u<<j;}}
  u full=(1u<<m)-1;int K=(m+1)/2;
  Enum e{B,W,K,&trB,full,true,0,0,{},{}};e.go(0,0,0,full);
  u I=e.sI,J=e.sJ;
  if(!found){Enum f{W,B,K,&trW,full,false,0,0,{},{}};f.go(0,0,0,full);I=full&~f.sJ;J=full&~f.sI;}
  if(found){printf("  two-round witness: round-1 rows");for(int i=0;i<m;i++)if(I>>i&1)printf(" %s",nm[R[i]].c_str());printf(" cols");for(int j=0;j<m;j++)if(J>>j&1)printf(" %d",j);
    printf("; round-2 rows");for(int i=0;i<m;i++)if(!(I>>i&1))printf(" %s",nm[R[i]].c_str());puts("");}
}
static void all(size_t s,vector<int>&R){if(found)return;if((int)R.size()==m){test(R);return;}if(D.size()-s<m-R.size())return;
  R.push_back(s);all(s+1,R);R.pop_back();all(s+1,R);}
int main(int c,char**v){bool kx=!strcmp(v[1],"kx");P=atoll(v[2]);m=atoi(v[3]);int N=c-4;
  if(!strcmp(v[1],"gen")){for(int i=0;i<N/m;i++){vector<ll>r(m);for(int j=0;j<m;j++)r[j]=atoi(v[4+i*m+j]);D.push_back(r);nm.push_back("r"+to_string(i+1));}}
  else for(int s=0;s<(kx?2:1);s++)for(int i=0;i<N;i++){u x=strtoul(v[4+i],0,10);vector<ll>r(m);for(int j=0;j<m;j++)r[j]=(x>>j&1)^s;D.push_back(r);nm.push_back((kx?(s?"b":"a"):"r")+to_string(i+1));}
  clock_t t0=clock();vector<int>R;
  if(!kx||getenv("ALLR"))all(0,R);
  else{ // relation row(a_i)+row(b_i)=row(a_k)+row(b_k): at most one pair is fully used by an invertible B
    for(int dbl=(m==N+1?0:-1);dbl<N&&!found;dbl++){
      // choose support set of remaining pairs: m' = m-2 (double) or m (none) singles among the others
      int need=dbl<0?m:m-2;vector<int>o;for(int i=0;i<N;i++)if(i!=dbl)o.push_back(i);int L=o.size();if(need<0||need>L)continue;
      for(u T=0;T<(1u<<L)&&!found;T++)if(__builtin_popcount(T)==need){
        for(u s=T;;s=(s-1)&T){R.clear();if(dbl>=0){R.push_back(dbl);R.push_back(N+dbl);}
          for(int i=0;i<L;i++)if(T>>i&1)R.push_back(o[i]+(s>>i&1?0:N));test(R);if(found||!s)break;}}}}
  if(!nb){puts("rank < m: not applicable");return 2;}
  printf("p=%lld m=%d height<=2: %s | bases R %llu, large triangular blocks in B %llu, in B^-1 %llu, nodes %llu, %.2fs\n",P,m,found?"YES":"NO",nb,trB,trW,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return found?0:1;}
