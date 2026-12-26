// Deterministic synthetic BAM generator (own RNG and distributions, so the
// output does not depend on the C++ standard library in use).
#include <htslib/sam.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <map>
using namespace std;
struct Rng{ uint64_t s; uint64_t next(){ uint64_t z=(s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31);} double u(){return (next()>>11)*(1.0/9007199254740992.0);} int64_t below(int64_t n){return n<=0?0:(int64_t)(u()*n);} double norm(){ double a=u(),b=u(); return sqrt(-2*log(1-a))*cos(6.283185307179586*b);} };
struct Tx{int c; char strand; int gene; vector<pair<long,long>> ex; long len;};
struct Rec{int32_t tid; int32_t pos; int32_t mpos; int32_t isize; uint32_t name; uint16_t flag; uint8_t nh; uint8_t nc; uint32_t cig; int16_t qlen;};
typedef vector<pair<int,char>> Cig; // length, op
static map<string,string> A;
static double F(const char*k,double d){auto i=A.find(k);return i==A.end()?d:atof(i->second.c_str());}
// blocks: genomic 1-based inclusive covering transcript offsets [o,o+n)
static bool blocks(const vector<pair<long,long>>&ex,long o,long n,vector<pair<long,long>>&b){
  b.clear(); for(auto&e:ex){long L=e.second-e.first+1; if(o>=L){o-=L;continue;} long t=min(n,L-o); b.push_back({e.first+o,e.first+o+t-1}); n-=t;o=0; if(!n)break;} return n==0;}
int main(int argc,char**argv){
  for(int i=1;i+1<argc;i+=2)A[argv[i]+2]=argv[i+1];
  Rng r{(uint64_t)F("seed",1)*1000003ull+17};
  const long N=(long)F("fragments",10000); const int RL=(int)F("len",101); const bool paired=F("paired",1)!=0; const int lib=(int)F("lib",0); //0 unstranded 1 first 2 second
  const double pIntron=F("intronic",.04),pNJ=F("novel_junction",.005),pNSS=F("novel_site",.002),pNH=F("multimap",.06),pClip=F("clip",.04),pIndel=F("indel",.01),pBad=F("improper",.02),pVar=F("varlen",0);
  vector<Tx> tx; {ifstream f(A["tx"]); string l; while(getline(f,l)){stringstream s(l); Tx t; string st,e; s>>t.c>>st>>t.gene>>e; t.strand=st[0]; t.len=0; stringstream q(e); string p; while(getline(q,p,',')){long a,b; sscanf(p.c_str(),"%ld-%ld",&a,&b); t.ex.push_back({a,b}); t.len+=b-a+1;} tx.push_back(t);} }
  vector<double> cum(tx.size()); {vector<double> w(tx.size()); FILE*f=fopen(A["weights"].c_str(),"rb"); if(!f||fread(w.data(),8,w.size(),f)!=w.size()){fprintf(stderr,"weights\n");return 1;} fclose(f); double s=0; for(size_t i=0;i<w.size();i++){s+=w[i];cum[i]=s;}}
  vector<uint32_t> cigs; vector<Rec> recs; recs.reserve(paired?2*N:N);
  vector<pair<long,long>> b1,b2,ex2;
  auto emit=[&](int c,vector<pair<long,long>>&b,uint32_t name,uint16_t flag,uint8_t nh,int L)->size_t{
    Cig g; for(size_t i=0;i<b.size();i++){ if(i)g.push_back({(int)(b[i].first-b[i-1].second-1),'N'}); g.push_back({(int)(b[i].second-b[i].first+1),'M'});}
    long pos=b[0].first;
    double u=r.u();
    if(u<pClip){int k=1+r.below(12); bool hard=r.u()<.2; char op=hard?'H':'S'; if(r.u()<.5){ if(g[0].first>k+1){g[0].first-=k;pos+=k;g.insert(g.begin(),{k,op});}} else if(g.back().first>k+1){g.back().first-=k;g.push_back({k,op});}}
    else if(u<pClip+pIndel && g[0].first>20){int h=5+r.below(g[0].first-12); int rest=g[0].first-h; if(r.u()<.5){ if(rest>1){g[0].first=h; g.insert(g.begin()+1,{{1,'I'},{rest-1,'M'}});} } else {g[0].first=h; g.insert(g.begin()+1,{{1,'D'},{rest,'M'}}); /*keeps qlen; shifts nothing else important*/ if(g.size()>3){g[3].first=max(1,g[3].first-1);} }}
    Rec q; q.tid=c;q.pos=pos-1;q.name=name;q.flag=flag;q.nh=nh;q.nc=g.size();q.cig=cigs.size();q.mpos=-1;q.isize=0; int ql=0; for(auto&x:g){cigs.push_back(bam_cigar_gen(x.first,(int)(strchr("MIDNSHP=XB",x.second)-"MIDNSHP=XB"))); if(strchr("MIS",x.second))ql+=x.first;} q.qlen=ql; recs.push_back(q); return recs.size()-1;};
  static const char *OPS="MIDNSHP=XB"; (void)OPS;
  for(long f=0;f<N;f++){
    size_t ti=lower_bound(cum.begin(),cum.end(),r.u()*cum.back())-cum.begin(); if(ti>=tx.size())ti=tx.size()-1; const Tx&t=tx[ti];
    const vector<pair<long,long>>*ex=&t.ex; double k=r.u();
    if(k<pIntron){ex2.assign(1,{t.ex.front().first,t.ex.back().second}); ex=&ex2;}
    else if(k<pIntron+pNJ&&t.ex.size()>3){ // recurrent novel exon-exon junction, drawn from a small per-transcript pool
      Rng h{(uint64_t)ti*31+(uint64_t)r.below(3)}; int n=t.ex.size(); int i=h.below(n-3)+0,j=i+2+h.below(n-i-2); ex2.assign(t.ex.begin(),t.ex.begin()+i+1); ex2.insert(ex2.end(),t.ex.begin()+j,t.ex.end()); ex=&ex2;}
    else if(k<pIntron+pNJ+pNSS&&t.ex.size()>2){ Rng h{(uint64_t)ti*37+(uint64_t)r.below(2)}; int i=1+h.below(t.ex.size()-2); ex2=t.ex; long w=ex2[i].second-ex2[i].first; long d=3+h.below(w/2); if(h.u()<.5)ex2[i].first+=d; else ex2[i].second-=d; ex=&ex2;}
    long len=0; for(auto&e:*ex)len+=e.second-e.first+1;
    int L1=RL,L2=RL; if(r.u()<pVar)L1=30+r.below(RL-30); if(r.u()<pVar)L2=30+r.below(RL-30);
    long fl=max<long>(max(L1,L2),lround(300+50*r.norm())); if(len<max(L1,L2)){f--; if(cum.back()<=0)return 1; continue;} fl=min(fl,len);
    // junction-directed placement for the rare novel classes so that they are observed
    long o=r.below(len-fl+1);
    if(!paired){ if(!blocks(*ex,o,L1,b1))continue; bool sense=lib==2?true:lib==1?false:r.u()<.5; bool rev=(t.strand=='+')!=sense; uint8_t nh=r.u()<pNH?2+r.below(4):1; emit(t.c,b1,f,rev?16:0,nh,L1); continue; }
    if(!blocks(*ex,o,L1,b1)||!blocks(*ex,o+fl-L2,L2,b2))continue;
    // left read is forward, right read is reverse; which one is first mate depends on library
    bool leftFirst; if(lib==0)leftFirst=r.u()<.5; else if(lib==2)leftFirst=(t.strand=='+'); else leftFirst=(t.strand=='-');
    bool proper=r.u()>=pBad; uint8_t nh=r.u()<pNH?2+r.below(4):1;
    uint16_t base=1|(proper?2:0);
    size_t x=emit(t.c,b1,f,base|32|(leftFirst?64:128),nh,L1), y=emit(t.c,b2,f,base|16|(leftFirst?128:64),nh,L2);
    recs[x].mpos=recs[y].pos;recs[y].mpos=recs[x].pos;recs[x].isize=(int)(b2.back().second-b1[0].first+1);recs[y].isize=-recs[x].isize;
  }
  vector<uint32_t> ord(recs.size()); for(size_t i=0;i<ord.size();i++)ord[i]=i;
  stable_sort(ord.begin(),ord.end(),[&](uint32_t a,uint32_t b){return recs[a].tid!=recs[b].tid?recs[a].tid<recs[b].tid:recs[a].pos<recs[b].pos;});
  string hdr="@HD\tVN:1.4\tSO:coordinate\n"; {ifstream f(A["chroms"]); string n; long l; while(f>>n>>l)hdr+="@SQ\tSN:"+n+"\tLN:"+to_string(l)+"\n";} hdr+="@PG\tID:gen_reads\tPN:gen_reads\n";
  samFile*o=sam_open(A["out"].c_str(),"wb1"); sam_hdr_t*h=sam_hdr_parse(hdr.size(),hdr.c_str()); h->l_text=hdr.size(); h->text=(char*)malloc(hdr.size()+1); memcpy(h->text,hdr.c_str(),hdr.size()+1);
  if(sam_hdr_write(o,h)<0)return 1; bam1_t*b=bam_init1(); vector<char> seq(4*RL),qual(4*RL); const char*nt="ACGT"; const char qv[8]={37,37,37,37,37,25,11,37};
  for(uint32_t i:ord){Rec&q=recs[i]; for(int j=0;j<q.qlen;){uint64_t z=r.next(); for(int k=0;k<12&&j<q.qlen;k++,j++){seq[j]=nt[z&3];z>>=2;qual[j]=qv[z&7];z>>=3;}} char nm[48]; int ln=snprintf(nm,48,"SYN:%u:%u:%u",q.name%2000,q.name/2000,q.name);
    if(bam_set1(b,ln,nm,q.flag,q.tid,q.pos,q.nh==1?255:3,q.nc,&cigs[q.cig],paired?q.tid:-1,q.mpos,q.isize,q.qlen,seq.data(),qual.data(),32)<0)return 1;
    uint8_t v=q.nh; bam_aux_append(b,"NH",'C',1,&v); v=1; bam_aux_append(b,"HI",'C',1,&v); v=198; bam_aux_append(b,"AS",'C',1,&v); v=0; bam_aux_append(b,"nM",'C',1,&v);
    if(sam_write1(o,h,b)<0)return 1;}
  if(sam_close(o)<0)return 1; fprintf(stderr,"%s %zu alignments\n",A["out"].c_str(),recs.size()); return 0;}
