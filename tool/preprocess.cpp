#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
struct Read{string s,q;};
struct Pair{Read a,b;};
char comp(char c){return c=='A'?'T':c=='T'?'A':c=='C'?'G':c=='G'?'C':'N';}
bool readone(ifstream&f,Read&r){uint32_t n;if(!f.read((char*)&n,4))return false;r.s.resize(n);r.q.resize(n);return bool(f.read(r.s.data(),n).read(r.q.data(),n));}
void finish(Read &r){int n=r.s.size();while(n>40&&r.q[n-1]<43)n--;r.s.resize(n);r.q.resize(n);for(int i=0;i<n;i++)if(r.q[i]<33+(getenv("ASM_Q")?atoi(getenv("ASM_Q")):20)&&r.s[i]!='N')r.s[i]+=32;}
int main(int argc,char**argv){if(argc!=4)return 1;int threads=max(1,atoi(argv[3]));ifstream f(argv[1],ios::binary);ofstream o(argv[2],ios::binary);size_t merged=0,changed=0,total=0;
 while(f){vector<Pair> batch;for(int i=0;i<32768;i++){Pair p;if(!readone(f,p.a))break;if(!readone(f,p.b))return 2;batch.push_back(move(p));}if(batch.empty())break;size_t bm=0,bc=0;
 #pragma omp parallel for num_threads(threads) schedule(dynamic,64) reduction(+:bm,bc)
 for(size_t i=0;i<batch.size();i++){auto&a=batch[i].a;auto&b=batch[i].b;string rb=b.s,rq=b.q;reverse(rb.begin(),rb.end());reverse(rq.begin(),rq.end());for(char&c:rb)c=comp(c);int n=a.s.size(),m=rb.size();vector<int> candidates;
  for(int p=0;p+12<=n;p+=20){string seed=a.s.substr(p,12);size_t at=rb.find(seed);int nh=0;while(at!=string::npos&&nh++<4){int d=p-(int)at;if(d>=-40&&min(n,d+m)-max(0,d)>=35)candidates.push_back(d);at=rb.find(seed,at+1);}}
  sort(candidates.begin(),candidates.end());candidates.erase(unique(candidates.begin(),candidates.end()),candidates.end());int best=-100000,second=-100000,offset=0;
  for(int d:candidates){int lo=max(0,d),hi=min(n,d+m),mis=0;for(int j=lo;j<hi;j++)mis+=a.s[j]!=rb[j-d];int len=hi-lo;if(mis>max(2,(int)(len*.075)))continue;int score=len*3-mis*9;if(score>best){second=best;best=score;offset=d;}else second=max(second,score);}
  if(best>70&&best-second>=18){int d=offset,lo=max(0,d),hi=min(n,d+m);bm++;for(int j=lo;j<hi;j++){int k=j-d;char x=a.s[j],y=rb[k];int qa=(unsigned char)a.q[j]-33,qb=(unsigned char)rq[k]-33;if(x==y&&x!='N'){int q=min(60,max(qa,qb)+min(10,min(qa,qb)/2));a.q[j]=rq[k]=q+33;}else if(qa>=qb+5&&x!='N'){rb[k]=x;rq[k]=a.q[j];bc++;}else if(qb>=qa+5&&y!='N'){a.s[j]=y;a.q[j]=rq[k];bc++;}}
   int insert=d+m;if(insert<n&&insert>=40){a.s.resize(insert);a.q.resize(insert);}if(insert<m&&insert>=40){int trim=m-insert;rb.erase(0,trim);rq.erase(0,trim);}
   reverse(rb.begin(),rb.end());reverse(rq.begin(),rq.end());for(char&c:rb)c=comp(c);b.s=move(rb);b.q=move(rq);
  }
  finish(a);finish(b);
 }
 merged+=bm;changed+=bc;total+=batch.size();for(auto&p:batch)for(Read*r:{&p.a,&p.b})if(r->s.size()>=31){uint32_t n=r->s.size();o.write((char*)&n,4);o.write(r->s.data(),n);}
 }
 cerr<<"mate overlap correction: "<<merged<<"/"<<total<<" pairs; "<<changed<<" bases reconciled\n";
}
