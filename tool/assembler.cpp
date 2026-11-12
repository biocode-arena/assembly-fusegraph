#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <omp.h>
#include <sys/resource.h>
#include <stdexcept>
using namespace std;
static inline uint64_t mix(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
#ifdef WIDE_KEY
using Kmer=__uint128_t;
constexpr int KEY_BITS=128,MAX_K=63;
static inline uint64_t hashKey(Kmer x){return mix((uint64_t)x^mix((uint64_t)(x>>64)));}
#else
using Kmer=uint64_t;
constexpr int KEY_BITS=64,MAX_K=31;
static inline uint64_t hashKey(Kmer x){return mix(x);}
#endif
static inline int code(char c){c &= ~32;return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:-1;}
static const char* dna="ACGT";
int K=31; Kmer MASK; bool HPC=false; int MINCOUNT=2;
static inline uint64_t reversePairs(uint64_t x){x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);x=((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);return __builtin_bswap64(x);}
Kmer rc(Kmer x){
#ifdef WIDE_KEY
 Kmer y=((Kmer)reversePairs((uint64_t)x)<<64)|reversePairs((uint64_t)(x>>64));
#else
 Kmer y=reversePairs(x);
#endif
 return (~y)>>(KEY_BITS-2*K);
}
struct Table{
 vector<Kmer> keys; vector<uint32_t> cnt,run;vector<uint8_t> edge,used,obs;size_t n=0,mask=0;
 void init(size_t sz){keys.assign(sz,0);cnt.assign(sz,0);obs.assign(sz,0);if(HPC||MINCOUNT==1)run.assign(sz,0);mask=sz-1;}
 size_t find(Kmer key) const{Kmer kk=key+1;size_t p=(hashKey(key)>>6)&mask;while(keys[p]&&keys[p]!=kk)p=(p+1)&mask;return p;}
 void grow(){Table t;t.init(keys.size()*2);for(size_t i=0;i<keys.size();i++)if(keys[i]){size_t p=t.find(keys[i]-1);t.keys[p]=keys[i];t.cnt[p]=cnt[i];t.obs[p]=obs[i];if(!run.empty())t.run[p]=run[i];}t.n=n;*this=move(t);}
 void add(Kmer key,uint16_t r,uint8_t e){if((n+1)*10>keys.size()*8)grow();size_t p=find(key);if(!keys[p]){keys[p]=key+1;cnt[p]=MINCOUNT;obs[p]=e;if(HPC)run[p]=r*MINCOUNT;else if(MINCOUNT==1)run[p]=r;n++;}else {obs[p]|=e;if(cnt[p]<0x3fffffff)cnt[p]++;if(HPC)run[p]+=r;else if(MINCOUNT==1)run[p]|=r;}}
};
const int NS=64;array<Table,NS> tab;
struct Bloom{
 vector<uint64_t>b,b2;size_t mask;
 void init(size_t bits){b.assign(bits/64,0);if(MINCOUNT>=3)b2.assign(bits/64,0);mask=b.size()-1;}
 bool seen(uint64_t h){size_t idx=(h>>6)&mask;uint64_t &v=b[idx];uint64_t bits=(1ULL<<((h>>32)&63))|(1ULL<<((h>>40)&63))|(1ULL<<((h>>48)&63));bool old=(v&bits)==bits;v|=bits;if(MINCOUNT>=3&&old){uint64_t &w=b2[idx];bool prior=(w&bits)==bits;w|=bits;return prior;}return old&&MINCOUNT<3;}
};
array<Bloom,NS> bloom;
struct Rec{Kmer key;uint16_t run;uint8_t obs;};
struct Read{string s;};
size_t findnode(Kmer x,int &sh){Kmer key=min(x,rc(x));sh=hashKey(key)&(NS-1);return tab[sh].find(key);}
struct Node{uint8_t sh;size_t p;Kmer x;};
Node node(Kmer x){int s;size_t p=findnode(x,s);return Node{(uint8_t)s,p,x};}
bool alive(Node a){return tab[a.sh].keys[a.p]&&tab[a.sh].cnt[a.p];}
uint8_t outmask(Node a){uint8_t e=tab[a.sh].edge[a.p];if(a.x==tab[a.sh].keys[a.p]-1)return e&15;uint8_t v=e>>4;return ((v&1)<<3)|((v&2)<<1)|((v&4)>>1)|((v&8)>>3);}
uint8_t inmask(Node a){uint8_t e=tab[a.sh].edge[a.p];if(a.x==tab[a.sh].keys[a.p]-1)return e>>4;uint8_t v=e&15;return ((v&1)<<3)|((v&2)<<1)|((v&4)>>1)|((v&8)>>3);}
int deg(uint8_t b){return __builtin_popcount((int)b);}
Node nextnode(Node a,int b){return node(((a.x<<2)|b)&MASK);}
Node prevnode(Node a,int b){return node((a.x>>2)|((Kmer)b<<(2*(K-1))));}
Node reverseNode(Node a){a.x=rc(a.x);return a;}
bool same(Node a,Node b){return a.sh==b.sh&&a.p==b.p&&a.x==b.x;}
void eraseNode(Node a){if(!alive(a))return;uint8_t o=outmask(a),in=inmask(a);for(int b=0;b<4;b++){
 if(o&(1<<b)){Node v=nextnode(a,b);uint8_t bit;if(v.x==tab[v.sh].keys[v.p]-1)bit=1<<(4+(int)(uint64_t)(a.x>>(2*(K-1))));else bit=1<<(3-(int)(uint64_t)(a.x>>(2*(K-1))));tab[v.sh].edge[v.p]&=~bit;}
 if(in&(1<<b)){Node v=prevnode(a,b);uint8_t bit;if(v.x==tab[v.sh].keys[v.p]-1)bit=1<<(int)(a.x&3ULL);else bit=1<<(4+3-(int)(a.x&3ULL));tab[v.sh].edge[v.p]&=~bit;}
 }tab[a.sh].cnt[a.p]=0;tab[a.sh].edge[a.p]=0;
}
void edges(int threads){
 bool observed=!(getenv("ASM_OBS")&&string(getenv("ASM_OBS"))=="0");
 #pragma omp parallel for schedule(dynamic) num_threads(threads)
 for(int s=0;s<NS;s++){auto&t=tab[s];t.edge.assign(t.keys.size(),0);t.used.assign(t.keys.size(),0);for(size_t p=0;p<t.keys.size();p++)if(t.keys[p]&&t.cnt[p]){Kmer x=t.keys[p]-1;uint8_t e=0;Node a{(uint8_t)s,p,x};for(int b=0;b<4;b++){
  Node v=nextnode(a,b);int first=(uint64_t)(x>>(2*(K-1)));uint8_t recip=v.x==tab[v.sh].keys[v.p]-1?(1<<(4+first)):(1<<(3-first));
  if(alive(v)&&(!observed||((t.obs[p]&(1<<b))&&(tab[v.sh].obs[v.p]&recip))))e|=1<<b;
  v=prevnode(a,b);int last=x&3;recip=v.x==tab[v.sh].keys[v.p]-1?(1<<last):(1<<(4+3-last));
  if(alive(v)&&(!observed||((t.obs[p]&(1<<(4+b)))&&(tab[v.sh].obs[v.p]&recip))))e|=1<<(b+4);
 }t.edge[p]=e;}}
 for(auto&t:tab)vector<uint8_t>().swap(t.obs);
}
size_t tips(int maxlen,bool relative){size_t removed=0;vector<Node> path;for(int s=0;s<NS;s++){auto&t=tab[s];for(size_t p=0;p<t.keys.size();p++)if(t.keys[p]&&t.cnt[p]){Node a{(uint8_t)s,p,t.keys[p]-1};for(int rev=0;rev<2;rev++,a=reverseNode(a)){
 if(inmask(a)||deg(outmask(a))!=1)continue;path.clear();Node v=a;double sum=0;while(path.size()<(size_t)maxlen && deg(inmask(v))<=1&&deg(outmask(v))==1){path.push_back(v);sum+=tab[v.sh].cnt[v.p];v=nextnode(v,__builtin_ctz(outmask(v)));if(same(v,a))break;}
 if(path.empty()||path.size()>=(size_t)maxlen||deg(inmask(v))<=1)continue;
 double cov=sum/path.size(),best=0;auto im=inmask(v);for(int b=0;b<4;b++)if(im&(1<<b)){Node u=prevnode(v,b);if(!same(u,path.back()))best=max(best,(double)tab[u.sh].cnt[u.p]);}
 if(!relative||cov<best*.6||path.size()<(size_t)K||cov<=1.5||((getenv("ASM_TIP2")&&string(getenv("ASM_TIP2"))=="1")&&cov<=2.01&&path.size()<=(size_t)(2*K))){for(auto u:path)eraseNode(u);removed+=path.size();}
 }}}return removed;}
bool closeSequences(const vector<Node>&a,const vector<Node>&b,Node end){
 if(abs((int)a.size()-(int)b.size())>3)return false;
 string x,y;for(auto v:a)x+=dna[v.x&3ULL];for(auto v:b)y+=dna[v.x&3ULL];x+=dna[end.x&3ULL];y+=dna[end.x&3ULL];
 if(x.size()==y.size()){int d=0;for(size_t i=0;i<x.size();i++)d+=x[i]!=y[i];if(d<=3)return true;}
 vector<int>prev(y.size()+1),cur(y.size()+1);iota(prev.begin(),prev.end(),0);for(size_t i=1;i<=x.size();i++){cur.assign(y.size()+1,10000);cur[0]=i;for(size_t j=max((size_t)1,i>3?i-3:1);j<=min(y.size(),i+3);j++)cur[j]=min(prev[j-1]+(x[i-1]!=y[j-1]),min(prev[j]+1,cur[j-1]+1));prev.swap(cur);}return prev.back()<=3;
}
size_t bubbles(int maxlen,double ratio){size_t removed=0;struct Path{vector<Node> n;Node end;double cov;};for(int s=0;s<NS;s++){auto&t=tab[s];for(size_t p=0;p<t.keys.size();p++)if(t.keys[p]&&t.cnt[p]){Node a{(uint8_t)s,p,t.keys[p]-1};for(int rev=0;rev<2;rev++,a=reverseNode(a)){
 uint8_t om=outmask(a);if(deg(om)<2)continue;vector<Path> paths;for(int b=0;b<4;b++)if(om&(1<<b)){Path q;q.cov=0;Node v=nextnode(a,b);while(q.n.size()<(size_t)maxlen&&deg(inmask(v))==1&&deg(outmask(v))==1&&!same(v,a)){q.n.push_back(v);q.cov+=tab[v.sh].cnt[v.p];v=nextnode(v,__builtin_ctz(outmask(v)));}q.end=v;if(!q.n.empty())q.cov/=q.n.size();paths.push_back(move(q));}
 for(size_t i=0;i<paths.size();i++)for(size_t j=i+1;j<paths.size();j++)if(same(paths[i].end,paths[j].end)&&!paths[i].n.empty()&&!paths[j].n.empty()&&paths[i].n.size()<(size_t)maxlen&&paths[j].n.size()<(size_t)maxlen){auto &lo=paths[paths[i].cov<paths[j].cov?i:j],&hi=paths[paths[i].cov<paths[j].cov?j:i];if(lo.cov*ratio<=hi.cov||((!getenv("ASM_BALANCED")||string(getenv("ASM_BALANCED"))!="0")&&closeSequences(lo.n,hi.n,lo.end))){for(auto v:lo.n)if(alive(v)){eraseNode(v);removed++;}}}
 }}}return removed;}
size_t frequencyClip(double ratio,int threads){
 size_t removed=0;
 #pragma omp parallel for schedule(dynamic) num_threads(threads) reduction(+:removed)
 for(int s=0;s<NS;s++){auto&t=tab[s];for(size_t p=0;p<t.keys.size();p++)if(t.keys[p]&&t.cnt[p]){Node a{(uint8_t)s,p,t.keys[p]-1};double best=0;uint8_t im=inmask(a),om=outmask(a);for(int b=0;b<4;b++){if(im&(1<<b)){Node v=prevnode(a,b);best=max(best,(double)tab[v.sh].cnt[v.p]);}if(om&(1<<b)){Node v=nextnode(a,b);best=max(best,(double)tab[v.sh].cnt[v.p]);}}if(best>max(3.,t.cnt[p]*ratio)){t.used[p]=1;removed++;}}}
 #pragma omp parallel for schedule(static) num_threads(threads)
 for(int s=0;s<NS;s++){auto&t=tab[s];for(size_t p=0;p<t.keys.size();p++)if(t.used[p]){t.cnt[p]=0;t.edge[p]=0;t.used[p]=0;}}
 #pragma omp parallel for schedule(dynamic) num_threads(threads)
 for(int s=0;s<NS;s++){auto&t=tab[s];for(size_t p=0;p<t.keys.size();p++)if(t.keys[p]&&t.cnt[p]){Node a{(uint8_t)s,p,t.keys[p]-1};uint8_t e=t.edge[p];for(int b=0;b<4;b++){if((e&(1<<b))&&!alive(nextnode(a,b)))e&=~(1<<b);if((e&(1<<(b+4)))&&!alive(prevnode(a,b)))e&=~(1<<(b+4));}t.edge[p]=e;}}
 return removed;
}
string unpack(Kmer x){string s(K,'A');for(int i=K-1;i>=0;i--){s[i]=dna[x&3ULL];x>>=2;}return s;}
uint8_t edgebit(Node a,int b,bool output){bool f=a.x==tab[a.sh].keys[a.p]-1;return f?(1<<(b+(output?0:4))):(1<<((3-b)+(output?4:0)));}
bool used(Node a,int b){return tab[a.sh].used[a.p]&edgebit(a,b,true);}
void mark(Node a,int b,Node v){tab[a.sh].used[a.p]|=edgebit(a,b,true);int first=(uint64_t)(a.x>>(2*(K-1)));tab[v.sh].used[v.p]|=edgebit(v,first,false);}
struct Contig{string s;double cov;};
vector<Contig> extract(){vector<Contig> out;size_t internal=0;auto walk=[&](Node a,int b){string seq=unpack(a.x);vector<Node> ns;ns.push_back(a);Node v=a;size_t lim=0;bool circular=false;while(true){Node w=nextnode(v,b);mark(v,b,w);seq+=dna[b];ns.push_back(w);v=w;if(same(v,a)&&deg(inmask(a))==1&&deg(outmask(a))==1){circular=true;break;}if(deg(inmask(v))!=1||deg(outmask(v))!=1)break;b=__builtin_ctz(outmask(v));if(used(v,b))break;if(++lim>10000000)break;}
 if(circular){if(HPC)ns.pop_back();else seq.resize(seq.size()-K);}
 double cv=0;for(auto u:ns)cv+=tab[u.sh].cnt[u.p];cv/=ns.size();if(HPC){string expanded;expanded.reserve(seq.size()*1.4);for(size_t j=0;j<ns.size();j++){Node u=ns[j];auto&t=tab[u.sh];int l=max(1,min(30,(int)floor((double)t.run[u.p]/t.cnt[u.p]+.5)));expanded.append(l,seq[j+K/2]);}seq=move(expanded);}if(seq.size()>=500)out.push_back({move(seq),cv});};
 for(int s=0;s<NS;s++){auto&t=tab[s];for(size_t p=0;p<t.keys.size();p++)if(t.keys[p]&&t.cnt[p]){Node a{(uint8_t)s,p,t.keys[p]-1};if(deg(inmask(a))==1&&deg(outmask(a))==1)continue;for(int rev=0;rev<2;rev++,a=reverseNode(a)){uint8_t om=outmask(a);for(int b=0;b<4;b++)if((om&(1<<b))&&!used(a,b))walk(a,b);}}}
 for(int s=0;s<NS;s++){auto&t=tab[s];for(size_t p=0;p<t.keys.size();p++)if(t.keys[p]&&t.cnt[p]){Node a{(uint8_t)s,p,t.keys[p]-1};uint8_t om=outmask(a);for(int b=0;b<4;b++)if((om&(1<<b))&&!used(a,b))walk(a,b);}}
 return out;
}
void countFile(const string &input,int threads){
 ifstream f(input,ios::binary);if(!f)throw runtime_error("cannot open reads: "+input);f.seekg(0,ios::end);uint64_t inputBytes=f.tellg();f.seekg(0,ios::beg);
 for(int s=0;s<NS;s++){tab[s].init(1<<16);if(MINCOUNT>1)bloom[s].init(1ULL<<(inputBytes<10000000?20:(HPC?28:26)));}
 size_t total=0,reads=0;while(f){vector<Read> data;size_t bases=0;while(bases<16000000){uint32_t n;if(!f.read((char*)&n,4))break;Read r;r.s.resize(n);f.read(r.s.data(),n);bases+=n;data.push_back(move(r));}if(data.empty())break;
 vector<array<vector<Rec>,NS>> batch(threads);
 #pragma omp parallel num_threads(threads)
 {int tid=omp_get_thread_num();
 #pragma omp for schedule(static)
 for(size_t i=0;i<data.size();i++){auto &str=data[i].s;string hs;vector<uint16_t> runs;if(HPC){hs.reserve(str.size());runs.reserve(str.size());for(char c:str){if(!hs.empty()&&c==hs.back()&&c!='N'){if(runs.back()<65535)runs.back()++;}else {hs+=c;runs.push_back(1);}}}const string &seq=HPC?hs:str;Kmer fw=0,rv=0;int badQuality=0;int good=0;for(size_t j=0;j<seq.size();j++){badQuality+=(seq[j]>='a'&&seq[j]<='t');if(j>=(size_t)K)badQuality-=(seq[j-K]>='a'&&seq[j-K]<='t');int b=code(seq[j]);if(b<0){fw=rv=0;good=0;continue;}fw=((fw<<2)|b)&MASK;rv=(rv>>2)|((Kmer)(3-b)<<(2*(K-1)));if(++good>=K){Kmer key=min(fw,rv);int s=hashKey(key)&(NS-1);uint8_t e=0;int pr=j>=(size_t)K?code(seq[j-K]):-1,nx=j+1<seq.size()?code(seq[j+1]):-1;if(fw<=rv){if(pr>=0)e|=1<<(4+pr);if(nx>=0)e|=1<<nx;}else {if(pr>=0)e|=1<<(3-pr);if(nx>=0)e|=1<<(4+3-nx);}batch[tid][s].push_back({key,(uint16_t)(HPC?runs[j-K/2]:(badQuality==0)),e});}}}
 }
 #pragma omp parallel for schedule(dynamic) num_threads(threads)
 for(int s=0;s<NS;s++){auto&t=tab[s];for(int tid=0;tid<threads;tid++){for(auto r:batch[tid][s]){uint64_t h=hashKey(r.key);if(MINCOUNT==1||bloom[s].seen(h))t.add(r.key,r.run,r.obs);}vector<Rec>().swap(batch[tid][s]);}}
 total+=bases;reads+=data.size();if(total/100000000!=(total-bases)/100000000)cerr<<"counted "<<total<<" bases\n";
 }
 size_t n=0;for(int s=0;s<NS;s++){n+=tab[s].n;vector<uint64_t>().swap(bloom[s].b);vector<uint64_t>().swap(bloom[s].b2);}cerr<<"Distinct repeated k-mers: "<<n<<"\n";

}

void restoreObserved(const string&input,int threads){
 if(MINCOUNT==1)return;
 ifstream f(input,ios::binary);
 while(f){vector<Read>data;size_t bases=0;while(bases<32000000){uint32_t n;if(!f.read((char*)&n,4))break;Read r;r.s.resize(n);f.read(r.s.data(),n);bases+=n;data.push_back(move(r));}if(data.empty())break;
 // Updates are atomic because reads can visit the same k-mer from different workers.
 #pragma omp parallel for schedule(static) num_threads(threads)
 for(size_t i=0;i<data.size();i++){string hs;if(HPC){for(char c:data[i].s)if(hs.empty()||hs.back()!=c||c=='N')hs+=c;}const string&seq=HPC?hs:data[i].s;Kmer fw=0,rv=0;int good=0;for(size_t j=0;j<seq.size();j++){int b=code(seq[j]);if(b<0){fw=rv=0;good=0;continue;}fw=((fw<<2)|b)&MASK;rv=(rv>>2)|((Kmer)(3-b)<<(2*(K-1)));if(++good>=K){Kmer key=min(fw,rv);int sh=hashKey(key)&(NS-1);auto&t=tab[sh];size_t p=t.find(key);if(!t.keys[p]||!t.cnt[p])continue;int pr=j>=(size_t)K?code(seq[j-K]):-1,nx=j+1<seq.size()?code(seq[j+1]):-1;uint8_t e=0;if(fw<=rv){if(pr>=0)e|=1<<(4+pr);if(nx>=0)e|=1<<nx;}else {if(pr>=0)e|=1<<(3-pr);if(nx>=0)e|=1<<(4+3-nx);}
 #pragma omp atomic update
 t.obs[p]|=e;
 }}}
 }
}
uint32_t support(Kmer x){int sh;size_t p=findnode(x,sh);return tab[sh].cnt[p];}
size_t correctFile(const string &input,const string &output,int threads){
 ifstream f(input,ios::binary);ofstream out(output,ios::binary);size_t edits=0,dropped=0,retained=0;
 while(f){vector<Read> data;size_t bases=0;while(bases<16000000){uint32_t n;if(!f.read((char*)&n,4))break;Read r;r.s.resize(n);f.read(r.s.data(),n);bases+=n;data.push_back(move(r));}if(data.empty())break;
 size_t bedits=0,bdrop=0;
 #pragma omp parallel for schedule(dynamic,64) num_threads(threads) reduction(+:bedits,bdrop)
 for(size_t ri=0;ri<data.size();ri++){
  string &seq=data[ri].s;int n=seq.size();vector<int> sp(max(0,n-K+1),0);Kmer fw=0;int good=0,bl=0,bs=-1,run=0,ed=0;
  for(int i=0;i<n;i++){int b=code(seq[i]);if(b<0){good=0;fw=0;run=0;continue;}fw=((fw<<2)|b)&MASK;if(++good>=K){int j=i-K+1;sp[j]=support(fw);if(sp[j]>=2){run++;if(run>bl){bl=run;bs=j-run+1;}}else run=0;}}
  if(bs<0){seq.clear();bdrop++;continue;}
  int anchorEnd=bs+bl+K-1;
  auto extend=[&](string &str,int begin){Kmer x=0;for(int i=begin-K+1;i<begin;i++)x=(x<<2)|max(0,code(str[i]));for(int i=begin;i<(int)str.size();i++){
    int orig=code(str[i]);if(orig<0)orig=0;Kmer nx=((x<<2)|orig)&MASK;uint32_t orgcov=support(nx);
    if(!orgcov||((str[i]>='a'&&str[i]<='t')&&orgcov<8)){int best=-1;double bestsc=-1,second=-1;int bestn=0;uint32_t bestcov=0;double origsc=0;if(orgcov){Kmer oy=nx;origsc=log2(1.+orgcov)+4;for(int j=i+1;j<min((int)str.size(),i+7);j++){int z=code(str[j]);if(z<0)break;oy=((oy<<2)|z)&MASK;uint32_t oc=support(oy);if(oc>=2)origsc+=log2(1.+oc)+4;else break;}}for(int b=0;b<4;b++)if(b!=orig){Kmer y=((x<<2)|b)&MASK;uint32_t cov=support(y);if(cov<2)continue;double sc=log2(1.+cov);int ns=1;for(int j=i+1;j<min((int)str.size(),i+7);j++){int z=code(str[j]);if(z<0)break;y=((y<<2)|z)&MASK;uint32_t c=support(y);if(c>=2){ns++;sc+=log2(1.+c);}else break;}sc+=ns*4;
      if(sc>bestsc){second=bestsc;bestsc=sc;best=b;bestn=ns;bestcov=cov;}else second=max(second,sc);
    }
    if(best>=0&&bestn>=min(2,(int)str.size()-i)&&bestsc>origsc+3&&(second<0||bestsc>second+3)){str[i]=dna[best];nx=((x<<2)|best)&MASK;ed++;}
    }
    x=nx;
  }};
  extend(seq,anchorEnd);string rev=seq;reverse(rev.begin(),rev.end());for(char &c:rev){int b=code(c);c=b<0?'N':(char)(dna[3-b]+((c>='a'&&c<='t')?32:0));}extend(rev,n-bs);seq=rev;reverse(seq.begin(),seq.end());for(char &c:seq){int b=code(c);c=b<0?'N':(char)(dna[3-b]+((c>='a'&&c<='t')?32:0));}
  if(ed>max(6,n/12)){seq.clear();bdrop++;continue;}
  int first=-1,last=-1;fw=0;good=0;for(int i=0;i<n;i++){int b=code(seq[i]);if(b<0){fw=0;good=0;continue;}fw=((fw<<2)|b)&MASK;if(++good>=K&&support(fw)>=2){if(first<0)first=i-K+1;last=i+1;}}
  if(first>=0&&last-first>=31)seq=seq.substr(first,last-first);else {seq.clear();bdrop++;}bedits+=ed;
 }
 edits+=bedits;dropped+=bdrop;for(auto &r:data)if(r.s.size()>=31){uint32_t n=r.s.size();out.write((char*)&n,4);out.write(r.s.data(),n);retained+=n;}
 }
 cerr<<"spectral correction: "<<edits<<" substitutions, "<<dropped<<" discarded reads, "<<retained<<" retained bases\n";return retained;
}

int main(int argc,char**argv){if(argc<6)return 1;int threads=max(1,atoi(argv[3]));K=atoi(argv[4]);HPC=atoi(argv[5]);if(argc>6)MINCOUNT=atoi(argv[6]);if(K<15||K>MAX_K||K%2==0||MINCOUNT<1||MINCOUNT>3){cerr<<"invalid k or support threshold\n";return 2;}MASK=((Kmer)1<<(2*K))-1;omp_set_num_threads(threads);auto start=chrono::steady_clock::now();
 string input=argv[1],corrected=input+".corrected";
 if(argc>7&&string(argv[7])=="correct"&&!HPC){int targetK=K,targetMin=MINCOUNT;K=21;MASK=((Kmer)1<<(2*K))-1;MINCOUNT=2;countFile(input,threads);correctFile(input,corrected,threads);for(auto &t:tab)t=Table();K=targetK;MASK=((Kmer)1<<(2*K))-1;MINCOUNT=targetMin;input=corrected;}
 countFile(input,threads);
 if(!HPC&&MINCOUNT==1){size_t removed=0;for(auto &t:tab)for(size_t i=0;i<t.keys.size();i++)if(t.cnt[i]==1&&!t.run[i]){t.cnt[i]=0;removed++;}cerr<<"untrusted singletons removed "<<removed<<"\n";}
 if(!HPC)for(auto&t:tab)vector<uint32_t>().swap(t.run);
 restoreObserved(input,threads);edges(threads);cerr<<"frequency clipped "<<frequencyClip(getenv("ASM_CLIP")?atof(getenv("ASM_CLIP")):(HPC?5.:2.5),threads)<<" nodes\n";for(int round=0;round<5;round++){size_t a=tips(MINCOUNT==1?180:K*3,true),b=bubbles(K*3,HPC?1.3:1.7);cerr<<"clean "<<round<<": "<<a<<" tips, "<<b<<" bubble nodes\n";if(!a&&!b)break;}
 auto contigs=extract();sort(contigs.begin(),contigs.end(),[](auto&a,auto&b){return a.s.size()>b.s.size();});ofstream out(argv[2]);if(!out)throw runtime_error("cannot write contigs");size_t len=0;for(size_t i=0;i<contigs.size();i++){auto &c=contigs[i];out<<">contig"<<i+1<<" len="<<c.s.size()<<" cov="<<c.cov<<"\n";for(size_t j=0;j<c.s.size();j+=80)out<<c.s.substr(j,80)<<'\n';len+=c.s.size();}cerr<<"Wrote "<<contigs.size()<<" contigs, "<<len<<" bases in "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" s\n";struct rusage ru;if(!getrusage(RUSAGE_SELF,&ru))cerr<<"native peak RSS "<<ru.ru_maxrss/1024.0<<" MiB\n";
}
