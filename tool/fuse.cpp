// Consolidate de novo contigs at different k values. Never concatenate contigs:
// preserve the graph with more assembled sequence, then add supported uncovered substrings.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
static uint64_t mix(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
struct Set{
 vector<uint64_t> key;size_t n=0,mask;
 Set(size_t sz=1<<20):key(sz,0),mask(sz-1){}
 size_t slot(uint64_t x)const{size_t p=mix(x)&mask;while(key[p]&&key[p]!=x+1)p=(p+1)&mask;return p;}
 bool has(uint64_t x)const{return key[slot(x)]!=0;}
 void add(uint64_t x){if((n+1)*10>key.size()*8){Set s(key.size()*2);for(auto y:key)if(y){s.key[s.slot(y-1)]=y;s.n++;}*this=move(s);}size_t p=slot(x);if(!key[p]){key[p]=x+1;n++;}}
};
int code(char c){return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:-1;}
struct Contig{string s,h;int source;double cov;};
const int K=23;const uint64_t MASK=(1ULL<<(2*K))-1;
void addseq(Set&idx,const string&s){uint64_t f=0,r=0;int good=0;for(char c:s){int b=code(c);if(b<0){f=r=0;good=0;continue;}f=((f<<2)|b)&MASK;r=(r>>2)|((uint64_t)(3-b)<<(2*(K-1)));if(++good>=K)idx.add(min(f,r));}}
vector<uint8_t> coverage(const Set&idx,const string&s){vector<int32_t>d(s.size()+1,0);uint64_t f=0,r=0;int good=0;for(size_t i=0;i<s.size();i++){int b=code(s[i]);if(b<0){f=r=0;good=0;continue;}f=((f<<2)|b)&MASK;r=(r>>2)|((uint64_t)(3-b)<<(2*(K-1)));if(++good>=K&&idx.has(min(f,r))){d[i-K+1]++;d[i+1]--;}}vector<uint8_t>cov(s.size());int depth=0;for(size_t i=0;i<s.size();i++){depth+=d[i];cov[i]=depth>0;}
 for(size_t i=0;i<cov.size();){if(cov[i]){i++;continue;}size_t j=i+1;while(j<cov.size()&&!cov[j])j++;if(i>0&&j<cov.size()&&j-i<=100)fill(cov.begin()+i,cov.begin()+j,1);i=j;}
 for(size_t i=0;i<cov.size();){if(!cov[i]){i++;continue;}size_t j=i+1;while(j<cov.size()&&cov[j])j++;if(j-i<64)fill(cov.begin()+i,cov.begin()+j,0);i=j;}return cov;
}
double readcov(const string&h){size_t p=h.find("cov=");return p==string::npos?10.:atof(h.c_str()+p+4);}
int main(int argc,char**argv){if(argc<3)return 1;vector<Contig>cs;for(int a=2;a<argc;a++){ifstream f(argv[a]);if(!f)return 2;string h,s,l;while(getline(f,l)){if(l.empty())continue;if(l[0]=='>'){if(s.size()>=500)cs.push_back({move(s),h,a,readcov(h)});s.clear();h=l.substr(1);}else s+=l;}if(s.size()>=500)cs.push_back({move(s),h,a,readcov(h)});}
 vector<size_t>totals(argc,0);for(auto&c:cs)totals[c.source]+=c.s.size();int primary=2;for(int a=3;a<argc;a++)if(totals[a]>totals[primary])primary=a;
 stable_sort(cs.begin(),cs.end(),[&](auto&a,auto&b){if((a.source==primary)!=(b.source==primary))return a.source==primary;return a.s.size()>b.s.size();});
 Set idx;ofstream out(argv[1]);if(!out)return 2;size_t count=0,bases=0;double mincov=getenv("FUSE_COV")?atof(getenv("FUSE_COV")):3.;
 auto emit=[&](const string&seq){count++;bases+=seq.size();out<<">contig"<<count<<" len="<<seq.size()<<"\n";for(size_t p=0;p<seq.size();p+=80)out<<seq.substr(p,80)<<'\n';addseq(idx,seq);};
 for(auto &c:cs){if(c.source==primary){emit(c.s);continue;}if(c.cov<mincov)continue;auto cov=coverage(idx,c.s);for(size_t i=0;i<c.s.size();){if(cov[i]){i++;continue;}size_t j=i+1;while(j<c.s.size()&&!cov[j])j++;if(j-i>=500)emit(c.s.substr(i,j-i));i=j;}}
 cerr<<"Consolidated "<<cs.size()<<" input paths into "<<count<<" contigs, "<<bases<<" bases; no paths joined\n";
}
