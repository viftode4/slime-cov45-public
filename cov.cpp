// Symmetry-prescribed simulated annealing for a 45-block (36,6,2) pair covering.
// usage: cov GROUP seed seconds outdir
#include <bits/stdc++.h>
using namespace std;
constexpr int N=36,K=6,B=45;
using Perm=array<int,N>;
static mt19937_64 rng; static double T0=getenv("T0")?atof(getenv("T0")):0.6, COOL=getenv("COOL")?atof(getenv("COOL")):0.999, TMIN=getenv("TMIN")?atof(getenv("TMIN")):0.05; static long STALL=getenv("STALL")?atol(getenv("STALL")):3000000;
static int cov[N][N];
static int uncovered=0;
static vector<int> unc; static int uidx[N*N];
inline void addp(int a,int b,int d){ if(a>b) swap(a,b); int &c=cov[a][b]; int id=a*N+b;
  if(d>0){ if(c==0){uncovered--; int i=uidx[id]; int last=unc.back(); unc[i]=last; uidx[last]=i; unc.pop_back();} c++; }
  else { c--; if(c==0){uncovered++; uidx[id]=unc.size(); unc.push_back(id);} } }
vector<Perm> closure(vector<Perm> gens){ Perm id; iota(id.begin(),id.end(),0); vector<Perm> G{id}; set<Perm> S{id};
  for(size_t i=0;i<G.size();i++) for(auto&g:gens){ Perm h; for(int x=0;x<N;x++) h[x]=g[G[i][x]]; if(S.insert(h).second) G.push_back(h);} return G; }
Perm cyc(int len,int fixedFrom){ Perm p; iota(p.begin(),p.end(),0); for(int x=0;x<fixedFrom;x++) p[x]=len*(x/len)+(x%len+1)%len; return p; }
struct Slot{ array<int,K> rep; int grp; }; // grp 0 = group G, 1 = trivial
vector<Perm> G, Ginv; vector<Slot> slots;
vector<Perm>& elems(int grp){ static vector<Perm> T; if(T.empty()){Perm id; iota(id.begin(),id.end(),0); T.push_back(id);} return grp==0?G:T; }
void applyS(const Slot&s,int d){ for(auto&g:elems(s.grp)){ int im[K]; for(int i=0;i<K;i++) im[i]=g[s.rep[i]]; for(int i=0;i<K;i++) for(int j=i+1;j<K;j++) addp(im[i],im[j],d);} }
int main(int argc,char**argv){
  string gname=argv[1]; uint64_t seed=stoull(argv[2]); double secs=atof(argv[3]); string out=argv[4]; rng.seed(seed);
  int norb=0,nfree=0; vector<Perm> gens;
  if(gname=="triv"){ nfree=45; }
  else if(gname=="z2"){ gens={cyc(2,36)}; norb=22; nfree=1; }
  else if(gname=="z3"){ gens={cyc(3,36)}; norb=15; }
  else if(gname=="z3f"){ gens={cyc(3,36)}; norb=14; nfree=3; }
  else if(gname=="z4"){ gens={cyc(4,36)}; norb=11; nfree=1; }
  else if(gname=="z5"){ gens={cyc(5,35)}; norb=9; }
  else if(gname=="z5f"){ gens={cyc(5,35)}; norb=8; nfree=5; }
  else if(gname=="z7"){ gens={cyc(7,35)}; norb=6; nfree=3; }
  else if(gname=="z9"){ gens={cyc(9,36)}; norb=5; }
  else if(gname=="z3z3"){ Perm a,b; for(int x=0;x<N;x++){int o=x/9,r=x%9,i=r/3,j=r%3; a[x]=o*9+((i+1)%3)*3+j; b[x]=o*9+i*3+(j+1)%3;} gens={a,b}; norb=5; }
  else if(gname=="z6"){ gens={cyc(6,36)}; norb=7; nfree=3; }
  else { cerr<<"bad group\n"; return 2; }
  if(!gens.empty()) G=closure(gens); else { Perm id; iota(id.begin(),id.end(),0); G={id}; }
  for(auto&g:G){ Perm h; for(int x=0;x<N;x++) h[g[x]]=x; Ginv.push_back(h); }
  if(norb*(int)G.size()+nfree!=B && !gens.empty()){ cerr<<"size mismatch "<<norb*G.size()+nfree<<"\n"; return 2; }
  auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  int best_ever=1e9; long restarts=0;
  while(el()<secs){
    restarts++;
    memset(cov,0,sizeof cov); unc.clear(); uncovered=0;
    for(int a=0;a<N;a++) for(int b=a+1;b<N;b++){ uidx[a*N+b]=unc.size(); unc.push_back(a*N+b); uncovered++; }
    slots.clear();
    for(int s=0;s<norb+nfree;s++){ Slot sl; sl.grp = s<norb?0:1; vector<int> p(N); iota(p.begin(),p.end(),0); shuffle(p.begin(),p.end(),rng); for(int i=0;i<K;i++) sl.rep[i]=p[i]; slots.push_back(sl); applyS(sl,+1); }
    double sc=sqrt((double)G.size()); auto LU=[&](double lo,double hi){return exp(log(lo)+(log(hi)-log(lo))*uniform_real_distribution<double>(0,1)(rng));};
    double t0r=LU(0.3,3.0)*sc, cool=1-LU(5e-5,2e-3), tmin=LU(0.03,0.4)*sc; double T=t0r; double rstart=el(); double rsec=getenv("RSEC")?atof(getenv("RSEC")):600; int best=uncovered; long it=0, since=0;
    while(uncovered>0){
      it++; since++;
      if((it&1023)==0){ T*=cool; if(T<tmin) T=tmin; if((it&((1<<16)-1))==0 && (el()>secs || el()-rstart>rsec)) break; }
      int id=unc[rng()%unc.size()]; int a=id/N,b=id%N; if(rng()&1) swap(a,b); // a in block, b inserted
      // collect images containing a but not b
      int cs=-1,cg=-1,cnt=0;
      for(int s=0;s<(int)slots.size();s++){ auto&E=elems(slots[s].grp); for(int gi=0;gi<(int)E.size();gi++){ bool ha=false,hb=false; for(int i=0;i<K;i++){int v=E[gi][slots[s].rep[i]]; ha|=v==a; hb|=v==b;} if(ha&&!hb){ cnt++; if(rng()%cnt==0){cs=s;cg=gi;} } } }
      if(cs<0) continue;
      Slot &sl=slots[cs]; auto&E=elems(sl.grp); auto&Ei = sl.grp==0?Ginv:elems(1);
      int nb=Ei[cg][b]; bool dup=false; for(int i=0;i<K;i++) dup|=sl.rep[i]==nb; if(dup) continue;
      int pos; do{ pos=rng()%K; } while(E[cg][sl.rep[pos]]==a);
      int before=uncovered; Slot old=sl; applyS(sl,-1); sl.rep[pos]=nb; applyS(sl,+1);
      int d=uncovered-before;
      if(d<=0 || uniform_real_distribution<double>(0,1)(rng)<exp(-d/T)){ if(uncovered<best){best=uncovered; since=0;} }
      else { applyS(sl,-1); sl=old; applyS(sl,+1); }
    }
    fprintf(stderr,"R %s seed=%llu restart=%ld T0=%.3f cool=%.6f tmin=%.3f iters=%ld best=%d\n",gname.c_str(),(unsigned long long)seed,restarts,t0r,cool,tmin,it,best);
    if(best<best_ever){ best_ever=best; fprintf(stderr,"%s seed=%llu t=%.0f restart=%ld best_uncovered=%d\n",gname.c_str(),(unsigned long long)seed,el(),restarts,best); }
    if(uncovered==0){
      ofstream f(out+"/C_36_6_2_45_"+gname+"_"+to_string(seed)+".txt");
      for(auto&s:slots) for(auto&g:elems(s.grp)){ for(int i=0;i<K;i++) f<<g[s.rep[i]]+1<<(i+1<K?' ':'\n'); }
      fprintf(stderr,"FOUND 45-block covering %s seed=%llu\n",gname.c_str(),(unsigned long long)seed); return 0; }
  }
  fprintf(stderr,"%s seed=%llu done restarts=%ld best_ever=%d\n",gname.c_str(),(unsigned long long)seed,restarts,best_ever); return 1;
}
