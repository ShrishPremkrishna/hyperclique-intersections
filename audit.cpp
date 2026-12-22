// Run g++ -std=c++17 -O2 audit.cpp -o audit && ./audit
// Independent integer enumeration on labelled vertices.
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using Vec=vector<int>;
using Poly=array<int,8>;
int wt(int z){return __builtin_popcount(z);}
Vec masks(int n,int k) {
  Vec out;
  for(int e=1;e<(1<<n);e++) if(wt(e)==k)out.push_back(e);
  return out;
}
template<typename F>
void partitions(int n, F apply){
  Vec v(n);
  auto go=[&](auto& self,int i,int b)->void{
    if(i==n){apply(v,b);return;}
    for(int j=0;j<=b;j++){v[i]=j;self(self,i+1,max(b,j+1));}
  };
  go(go,0,0);
}
void local(int k){
  // Forest terms grouped by the equality partition they impose.
  map<Vec,int> count;
  Vec block(k);
  auto grow=[&](auto& self,int j,int b)->void{
    if(j==k){count[block]++;return;}
    block[j]=b;self(self,j+1,b+1);
    for(int i=0;i<j;i++){block[j]=block[i];self(self,j+1,b);}
  };
  grow(grow,0,0);
  int negative=0, total=0;
  partitions(k,[&](const Vec& v,int b){
    Vec seen(b);int multiplicity=1,product=1;
    bool neg=false;
    for(int x:v){
      if(seen[x]>=2)neg=true;
      product*=1-seen[x]; multiplicity*=max(1,seen[x]);seen[x]++;
    }
    assert(product==(k==b));assert(count.at(v)==multiplicity);
    negative+=neg;total++;
  });
  assert(int(count.size())==total);
  cout<<"k="<<k<<" equality types "<<total<<", with a negative factor "<<negative<<"\n";
}
void projection(){
  // Host 6, t=5, k=3. Compare the physical-space inclusion/exclusion kernel
  // with the frequency excess on the entire 20-bit cube.
  auto edges=masks(6,3);int q=edges.size(),size=1<<q;
  Vec C;
  for(int V:masks(6,5)){
    int c=0;
    for(int i=0;i<q;i++)if((V&edges[i])==edges[i])c|=1<<i;
    C.push_back(c);
  }
  Vec error(size);
  int paircost=0,excess=0;
  for(int D=0;D<size;D++){
    int h=0;for(int c:C)h+=!(D&c);
    error[D]=max(h-1,0);excess+=error[D];paircost+=h*(h-1)/2;
  }
  for(int step=1;step<size;step*=2)for(int z=0;z<size;z+=2*step)
    for(int i=z;i<z+step;i++){
      int a=error[i],b=error[i+step];error[i]=a+b;error[i+step]=a-b;
    }
  Vec direct(size);
  for(int f=1;f<64;f++)if(wt(f)>=2){
    int U=0;for(int j=0;j<6;j++)if(f>>j&1)U|=C[j];
    int cc=(wt(f)%2?-1:1)*(size>>wt(U));
    for(int x=U;;x=(x-1)&U){direct[x]+=cc;if(!x)break;}
  }
  assert(error==direct);assert(excess<=paircost&&paircost==15*16);
  for(int x:error)assert(abs(x)<=excess);
  cout<<"kernel "<<size<<" entries, max absolute numerator "<<excess
      <<", pair majorant "<<paircost<<", denominator "<<size<<"\n";
}
struct Rule {int d,coeff;Vec images;};
void systems(int k,int top){
  // Reference via zeta over all collapsed edge sets. Recurrence chooses
  // ONE edge then contracts its blocks. Children deduplicate surviving edges.
  vector<vector<Poly>> tab(top+1);
  for(int n=0;n<=top;n++){
    auto E=masks(n,k);int q=E.size(),size=1<<q;
    auto &a=tab[n];a.resize(size);
    if(!q){a[0][0]=1;continue;}
    partitions(n,[&](const Vec& v,int b){
      int mask=0;
      for(int j=0;j<q;j++){
        int x=0;for(int i=0;i<n;i++)if(E[j]>>i&1)x|=1<<v[i];
        if(wt(x)<k)mask|=1<<j;
      }
      Poly p{};p[n-b]=1;
      for(int j=1;j<b;j++)for(int r=n-1;r>0;r--)p[r]-=j*p[r-1];
      for(int r=0;r<n;r++)a[mask][r]+=p[r];
    });
    for(int h=1;h<size;h*=2)for(int j=0;j<size;j+=2*h)
      for(int i=j;i<j+h;i++)for(int r=0;r<n;r++)a[i][r]+=a[i+h][r];
    assert(a[0][0]==1);
    for(int r=1;r<n;r++)assert(a[0][r]==0);
    vector<vector<Rule>> rules(q);
    for(int j=0;j<q;j++){
      partitions(k,[&](const Vec& v,int b){
        int d=k-b;if(!d)return;
        Vec map(n),freq(b);int c=d%2?1:-1;
        for(int x:v)c*=max(1,freq[x]++);
        int u=0,w=b;
        for(int i=0;i<n;i++)map[i]=(E[j]>>i&1)?v[u++]:w++;
        auto smaller=masks(n-d,k);Vec images(q);
        for(int l=0;l<q;l++){
          int im=0;
          for(int i=0;i<n;i++)if(E[l]>>i&1)im|=1<<map[i];
          if(wt(im)==k)images[l]=1<<(find(smaller.begin(),smaller.end(),im)-smaller.begin());
        }
        assert(!images[j]);rules[j].push_back({d,c,images});
      });
    }
    Poly peaks{};
    for(int z=1;z<size;z++){
      Poly p{};
      // Vary order so even and odd cardinalities of S use opposite edge orders.
      int j=(wt(z)%2)?__builtin_ctz(z):31-__builtin_clz(z);
      for(auto& rule:rules[j]){
        int y=0;
        for(int s=z;s;s&=s-1)y|=rule.images[__builtin_ctz(s)];
        const auto &child=tab[n-rule.d][y];
        for(int r=0;r<n-rule.d;r++)p[r+rule.d]+=rule.coeff*child[r];
      }
      assert(p==a[z]&&p[0]==0);
      long long limit=1;
      for(int r=1;r<n;r++){
        limit*=k*(k-1);
        assert(2*abs(p[r])<=limit);peaks[r]=max(peaks[r],abs(p[r]));
      }
      // Absolute coefficient-tail bound at the smallest m in the lemma,
      // with all larger m covered by monotonicity after multiplying by m^L.
      long long tail=0,power=1;
      for(int L=n-1;L>=1;L--){
        tail+=power*abs(p[L]);
        long long rhs=power;
        for(int i=0;i<L;i++)rhs*=k*k;
        assert(tail<=rhs);power*=4*k*k;
      }
    }
    cout<<"n="<<n<<" k="<<k<<" nonempty systems "<<size-1<<", coefficient peaks";
    for(int r=1;r<n;r++)cout<<" "<<peaks[r];
    cout<<"\n";
  }
}
int main(){
  for(int k=3;k<=9;k++)local(k);
  projection();systems(3,6);systems(4,6);systems(5,7);
}
