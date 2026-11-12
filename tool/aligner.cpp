#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;
const string AA="ARNDCQEGHILKMFPSTWYV";
const int B[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};
const int B45[20][20]={
{5,-2,-1,-2,-1,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-2,-2,0},
{-2,7,0,-1,-3,1,0,-2,0,-3,-2,3,-1,-2,-2,-1,-1,-2,-1,-2},
{-1,0,6,2,-2,0,0,0,1,-2,-3,0,-2,-2,-2,1,0,-4,-2,-3},
{-2,-1,2,7,-3,0,2,-1,0,-4,-3,0,-3,-4,-1,0,-1,-4,-2,-3},
{-1,-3,-2,-3,12,-3,-3,-3,-3,-3,-2,-3,-2,-2,-4,-1,-1,-5,-3,-1},
{-1,1,0,0,-3,6,2,-2,1,-2,-2,1,0,-4,-1,0,-1,-2,-1,-3},
{-1,0,0,2,-3,2,6,-2,0,-3,-2,1,-2,-3,0,0,-1,-3,-2,-3},
{0,-2,0,-1,-3,-2,-2,7,-2,-4,-3,-2,-2,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,0,-3,1,0,-2,10,-3,-2,-1,0,-2,-2,-1,-2,-3,2,-3},
{-1,-3,-2,-4,-3,-2,-3,-4,-3,5,2,-3,2,0,-2,-2,-1,-2,0,3},
{-1,-2,-3,-3,-2,-2,-2,-3,-2,2,5,-3,2,1,-3,-3,-1,-2,0,1},
{-1,3,0,0,-3,1,1,-2,-1,-3,-3,5,-1,-3,-1,-1,-1,-2,-1,-2},
{-1,-1,-2,-3,-2,0,-2,-2,0,2,2,-1,6,0,-2,-2,-1,-2,0,1},
{-2,-2,-2,-4,-2,-4,-3,-3,-2,0,1,-3,0,8,-3,-2,-1,1,3,0},
{-1,-2,-2,-1,-4,-1,0,-2,-2,-2,-3,-1,-2,-3,9,-1,-1,-3,-3,-3},
{1,-1,1,0,-1,0,0,0,-1,-2,-3,-1,-2,-2,-1,4,2,-4,-2,-1},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-1,-1,2,5,-3,-1,0},
{-2,-2,-4,-4,-5,-2,-3,-2,-3,-2,-2,-2,-2,1,-3,-4,-3,15,3,-3},
{-2,-1,-2,-2,-3,-1,-2,-3,2,0,0,-1,0,3,-3,-2,-1,3,8,-1},
{0,-2,-3,-3,-1,-3,-3,-3,-3,3,1,-2,1,0,-3,-1,0,-3,-1,5}};
struct Seq { string name, seq; vector<int> code; };
struct Entry { int j; float p; };
struct Mat { int n=0,m=0; vector<vector<Entry>> row; };
const float NEG=-1e30f;
float param(const char* name,float def){const char *v=getenv(name);return v?atof(v):def;}
const array<float,4001> logadd_table=[](){array<float,4001> t{};for(int i=0;i<=4000;i++)t[i]=log1pf(expf(-i*.004f));return t;}();
inline float lse2(float x,float y){ if(x<y) swap(x,y); float d=(x-y)*250; if(d>=4000)return x; int k=(int)d;float f=d-k;return x+logadd_table[k]+f*(logadd_table[k+1]-logadd_table[k]); }
inline float lse3(float x,float y,float z){return lse2(lse2(x,y),z);}
struct Cell { float a=NEG,b=NEG,c=NEG; };
Mat posterior(const Seq& a,const Seq& b, int variant){
 int n=a.seq.size(),m=b.seq.size(),w=m+1;
 if((long long)n*m>100000000LL){
  Mat p;p.n=n;p.m=m;p.row.resize(n);if(m)for(int i=0;i<n;i++){
   int j=(long long)i*m/max(n,1);p.row[i].push_back({min(j,m-1),.6f});
  }return p;
 }
 size_t size=(size_t)(n+1)*w;
 vector<Cell> f(size),back(size); f[0].a=0;
 const float op=param("ALIGN_OPEN",.02f), ex=variant?param("ALIGN_EXT2",.95f):param("ALIGN_EXT",.75f), mm=logf(1-2*op), open=logf(op), ext=logf(ex), close=logf(1-ex), terminal=variant?param("ALIGN_TERM2",-.02f):param("ALIGN_TERM",-.08f), scale=param("ALIGN_SCALE",.30f), mix=param("ALIGN_B45",0);
 auto em=[&](int i,int j){int x=a.code[i-1], y=b.code[j-1]; return x<20&&y<20? (B[x][y]*(1-mix)+B45[x][y]*(2.0f/3)*mix)*scale : -.20f;};
 for(int i=0;i<=n;i++) for(int j=0;j<=m;j++){
  if(!i&&!j) continue; Cell &c=f[(size_t)i*w+j];
  if(i&&j){auto &p=f[(size_t)(i-1)*w+j-1]; c.a=lse3(p.a+mm,p.b+close,p.c+close)+em(i,j);}
  if(i){auto &p=f[(size_t)(i-1)*w+j]; float o=(j==0||j==m)?terminal:open, e=(j==0||j==m)?terminal:ext; c.b=lse2(p.a+o,p.b+e);}
  if(j){auto &p=f[(size_t)i*w+j-1]; float o=(i==0||i==n)?terminal:open, e=(i==0||i==n)?terminal:ext; c.c=lse2(p.a+o,p.c+e);}
 }
 float z=lse3(f.back().a,f.back().b,f.back().c); back.back()={0,0,0};
 for(int i=n;i>=0;i--) for(int j=m;j>=0;j--){
  if(i==n&&j==m)continue; Cell &c=back[(size_t)i*w+j];
  if(i<n&&j<m){auto &p=back[(size_t)(i+1)*w+j+1]; float v=em(i+1,j+1)+p.a; c.a=lse2(c.a,mm+v); c.b=lse2(c.b,close+v); c.c=lse2(c.c,close+v);}
  if(i<n){auto &p=back[(size_t)(i+1)*w+j]; float o=(j==0||j==m)?terminal:open, e=(j==0||j==m)?terminal:ext; c.a=lse2(c.a,o+p.b); c.b=lse2(c.b,e+p.b);}
  if(j<m){auto &p=back[(size_t)i*w+j+1]; float o=(i==0||i==n)?terminal:open, e=(i==0||i==n)?terminal:ext; c.a=lse2(c.a,o+p.c); c.c=lse2(c.c,e+p.c);}
 }
 Mat result; result.n=n;result.m=m;result.row.resize(n);
 for(int i=1;i<=n;i++)for(int j=1;j<=m;j++){float v=f[(size_t)i*w+j].a+back[(size_t)i*w+j].a-z; if(v>logf(.005f)) result.row[i-1].push_back({j-1,expf(v)});}
 return result;
}
Mat blend(const Mat& a,const Mat& b,float t){
 Mat p;p.n=a.n;p.m=a.m;p.row.resize(a.n);
 for(int i=0;i<a.n;i++){size_t j=0,k=0;while(j<a.row[i].size()||k<b.row[i].size()){
  int col=min(j<a.row[i].size()?a.row[i][j].j:a.m,k<b.row[i].size()?b.row[i][k].j:a.m);float v=0;
  if(j<a.row[i].size()&&a.row[i][j].j==col) v+=(1-t)*a.row[i][j++].p;
  if(k<b.row[i].size()&&b.row[i][k].j==col) v+=t*b.row[i][k++].p;
  if(v>=.005f)p.row[i].push_back({col,v});
 }}return p;
}
int row_limit=1000000;
void prune(Mat& p){
 for(auto &row:p.row)if((int)row.size()>row_limit){
  nth_element(row.begin(),row.begin()+row_limit,row.end(),[](Entry a,Entry b){return a.p>b.p;});
  row.resize(row_limit);sort(row.begin(),row.end(),[](Entry a,Entry b){return a.j<b.j;});
 }
}
Mat transpose(const Mat& x){Mat y; y.n=x.m;y.m=x.n;y.row.resize(y.n);for(int i=0;i<x.n;i++)for(auto e:x.row[i])y.row[e.j].push_back({i,e.p});return y;}

void consistency(vector<vector<Mat>>& mats, const vector<pair<int,int>>& jobs, const vector<vector<float>>& sim, const vector<float>& weights, int N){
 vector<Mat> result(jobs.size());
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<(int)jobs.size();k++){
  auto [a,b]=jobs[k]; const Mat &orig=mats[a][b]; int n=orig.n,m=orig.m;
  if((long long)n*m>30000000LL){result[k]=orig;continue;}
  vector<pair<float,int>> candidates;for(int z=0;z<N;z++) if(z!=a&&z!=b) candidates.push_back({min(sim[a][z],sim[b][z])*sqrtf(weights[z]),z});
  sort(candidates.begin(),candidates.end(),greater<pair<float,int>>());
  int limit=min((int)candidates.size(),N<=24?N:12);
  vector<float> dense((size_t)n*m,0.0f);
  for(int i=0;i<n;i++)for(auto e:orig.row[i])dense[(size_t)i*m+e.j]=2*e.p;
  float total=2;for(int h=0;h<limit;h++){
   int z=candidates[h].second;float weight=weights[z];total+=weight;const Mat &az=mats[a][z], &zb=mats[z][b];
   for(int i=0;i<n;i++)for(auto e:az.row[i])for(auto f:zb.row[e.j])dense[(size_t)i*m+f.j]+=weight*e.p*f.p;
  }
  Mat p;p.n=n;p.m=m;p.row.resize(n);float den=total;
  for(int i=0;i<n;i++)for(int j=0;j<m;j++){float v=dense[(size_t)i*m+j]/den;if(v>=.005f)p.row[i].push_back({j,v});}
  prune(p);result[k]=move(p);
 }
 for(int k=0;k<(int)jobs.size();k++){auto [a,b]=jobs[k];mats[a][b]=move(result[k]);mats[b][a]=transpose(mats[a][b]);}
}

struct Profile {vector<int> ids; vector<string> rows;};
Profile mergeprof(const Profile& a,const Profile& b,const vector<vector<Mat>>& mats,const vector<float>& weights){
 int n=a.rows[0].size(),m=b.rows[0].size(),w=m+1;
 vector<vector<int>> posa(a.ids.size()),posb(b.ids.size());
 for(size_t k=0;k<a.ids.size();k++) for(int i=0;i<n;i++) if(a.rows[k][i]!='-') posa[k].push_back(i);
 for(size_t k=0;k<b.ids.size();k++) for(int j=0;j<m;j++) if(b.rows[k][j]!='-') posb[k].push_back(j);
 if((long long)n*m>60000000LL){
  // Preserve all columns while pairing positions at roughly the same relative location.
  Profile out;out.ids=a.ids;out.ids.insert(out.ids.end(),b.ids.begin(),b.ids.end());out.rows.resize(out.ids.size());
  int i=0,j=0;while(i<n||j<m){
   bool takea=i<n, takeb=j<m;
   if(takea&&takeb){long long left=(long long)(i+1)*m,right=(long long)(j+1)*n;
    if(left<right && n>m)takeb=false;
    else if(right<left && m>n)takea=false;
   }
   for(size_t k=0;k<a.ids.size();k++)out.rows[k]+=takea?a.rows[k][i]:'-';
   for(size_t k=0;k<b.ids.size();k++)out.rows[a.ids.size()+k]+=takeb?b.rows[k][j]:'-';
   if(takea)i++;if(takeb)j++;
  }return out;
 }
 vector<float> sc((size_t)n*m,0);
 for(size_t x=0;x<a.ids.size();x++)for(size_t y=0;y<b.ids.size();y++){
  const Mat& p=mats[a.ids[x]][b.ids[y]];
  for(int i=0;i<p.n;i++)for(auto e:p.row[i]) sc[(size_t)posa[x][i]*m+posb[y][e.j]]+=e.p*weights[a.ids[x]]*weights[b.ids[y]];
 }
 float wa=0,wb=0;for(auto id:a.ids)wa+=weights[id];for(auto id:b.ids)wb+=weights[id];float denom=wa*wb;float offset=param("ALIGN_OFFSET",0);for(auto &v:sc)v=v/denom-offset;
 struct DP {float x=NEG,y=NEG,z=NEG;unsigned char px=0,py=0,pz=0;}; vector<DP> d((size_t)(n+1)*w);d[0].x=0;
 float gap=param("ALIGN_GAP",.08f);
 for(int i=0;i<=n;i++)for(int j=0;j<=m;j++){
  if(i==0&&j==0)continue; auto &v=d[(size_t)i*w+j];
  if(i&&j){auto &q=d[(size_t)(i-1)*w+j-1];v.x=q.x;v.px=0;if(q.y>v.x){v.x=q.y;v.px=1;} if(q.z>v.x){v.x=q.z;v.px=2;}v.x+=sc[(size_t)(i-1)*m+j-1];}
  if(i){auto &q=d[(size_t)(i-1)*w+j];float cost=(j==0||j==m)?0:gap;v.y=q.x-cost;v.py=0;if(q.y>v.y){v.y=q.y;v.py=1;}if(q.z-cost>v.y){v.y=q.z-cost;v.py=2;}}
  if(j){auto &q=d[(size_t)i*w+j-1];float cost=(i==0||i==n)?0:gap;v.z=q.x-cost;v.pz=0;if(q.y-cost>v.z){v.z=q.y-cost;v.pz=1;}if(q.z>v.z){v.z=q.z;v.pz=2;}}
 }
 int i=n,j=m,st=0;auto q=d.back();if(q.y>q.x)st=1;if(q.z>(st==0?q.x:q.y))st=2;vector<char> ops;
 while(i||j){auto &v=d[(size_t)i*w+j];if(st==0){ops.push_back('M');st=v.px;i--;j--;}else if(st==1){ops.push_back('A');st=v.py;i--;}else{ops.push_back('B');st=v.pz;j--;}}
 reverse(ops.begin(),ops.end()); Profile out;out.ids=a.ids;out.ids.insert(out.ids.end(),b.ids.begin(),b.ids.end());out.rows.resize(out.ids.size());i=j=0;
 for(char op:ops){for(size_t k=0;k<a.ids.size();k++)out.rows[k]+=op=='B'?'-':a.rows[k][i];for(size_t k=0;k<b.ids.size();k++)out.rows[a.ids.size()+k]+=op=='A'?'-':b.rows[k][j];if(op!='B')i++;if(op!='A')j++;}
 return out;
}

Profile subset(const Profile& p,const vector<char>& selected,bool keep){
 Profile out; for(size_t x=0;x<p.ids.size();x++) if((bool)selected[p.ids[x]]==keep){out.ids.push_back(p.ids[x]);out.rows.emplace_back();}
 for(size_t col=0;col<p.rows[0].size();col++){
  bool any=false;for(size_t x=0;x<p.ids.size();x++)if((bool)selected[p.ids[x]]==keep && p.rows[x][col]!='-'){any=true;break;}
  if(any){int q=0;for(size_t x=0;x<p.ids.size();x++)if((bool)selected[p.ids[x]]==keep)out.rows[q++]+=p.rows[x][col];}
 }
 return out;
}
int main(int argc,char**argv){
 if(argc<4){cerr<<"usage: aligner input output threads\n";return 1;}omp_set_num_threads(max(1,atoi(argv[3])));
 ifstream in(argv[1]);if(!in){cerr<<"cannot open input\n";return 1;} vector<Seq> s;string line;
 while(getline(in,line)){if(!line.empty()&&line.back()=='\r')line.pop_back();if(line.empty())continue;if(line[0]=='>'){s.push_back({line.substr(1),"",{}});}else{if(s.empty())return 1;for(char c:line)if(!isspace((unsigned char)c)&&c!='-'&&c!='.'&&c!='~'&&c!='+'&&c!='#')s.back().seq+=c;}}
 if(s.empty())return 1;for(auto &x:s)for(char c:x.seq){auto p=AA.find(toupper((unsigned char)c));x.code.push_back(p==string::npos?20:p);}
 int N=s.size();row_limit=N>40?32:1000000;
 double total_length=0;for(auto &seq:s)total_length+=seq.seq.size();
 if(N>1&&total_length>0)row_limit=min(row_limit,max(4,(int)min(1000000.0,16000000000.0/(16.0*N*total_length))));
 vector<size_t> lengths;for(auto &seq:s)lengths.push_back(seq.seq.size());sort(lengths.begin(),lengths.end(),greater<size_t>());
 if(lengths.size()>1){double cells=(double)(lengths[0]+1)*(lengths[1]+1);int safe=max(1,(int)min(8.0,8000000000.0/(24.0*cells)));omp_set_num_threads(min(max(1,atoi(argv[3])),safe));}
 vector<vector<Mat>> mats(N,vector<Mat>(N)); vector<pair<int,int>> jobs;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)jobs.push_back({i,j}); vector<vector<float>> sim(N,vector<float>(N)), ident(N,vector<float>(N));
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<(int)jobs.size();k++){auto [i,j]=jobs[k];Mat p=posterior(s[i],s[j],0);if(abs((int)s[i].seq.size()-(int)s[j].seq.size())>150 && (long long)s[i].seq.size()*s[j].seq.size()<=100000000LL){Mat q=posterior(s[i],s[j],1);p=blend(p,q,.5f);}prune(p);float sum=0,identical=0;for(int r=0;r<p.n;r++)for(auto e:p.row[r]){sum+=e.p;if(s[i].code[r]==s[j].code[e.j] && s[i].code[r]<20)identical+=e.p;}ident[i][j]=ident[j][i]=identical/max(sum,.00001f);sim[i][j]=sim[j][i]=sum/max(1,min((int)s[i].seq.size(),(int)s[j].seq.size()));mats[j][i]=transpose(p);mats[i][j]=move(p);}
 vector<float> weights(N,1);float cutoff=param("ALIGN_IDCUTOFF",.85f);if(cutoff<1){
  float sum=0;for(int i=0;i<N;i++){float den=1;for(int j=0;j<N;j++)if(i!=j && ident[i][j]>=cutoff)den++;weights[i]=1/den;sum+=weights[i];}for(float &w:weights)w*=N/sum;
 }

 int rounds=getenv("ALIGN_CONS")?atoi(getenv("ALIGN_CONS")):2;for(int r=0;r<rounds;r++)consistency(mats,jobs,sim,weights,N);
 vector<Profile> prof;vector<vector<int>> members;vector<bool> live; for(int i=0;i<N;i++){prof.push_back({{i},{s[i].seq}});members.push_back({i});live.push_back(true);}
 for(int t=1;t<N;t++){
  int x=-1,y=-1;float best=-1;for(int i=0;i<(int)prof.size();i++)if(live[i])for(int j=i+1;j<(int)prof.size();j++)if(live[j]){float z=0;for(int a:members[i])for(int b:members[j])z+=sim[a][b];z/=members[i].size()*members[j].size();if(z>best){best=z;x=i;y=j;}}
  Profile p=mergeprof(prof[x],prof[y],mats,weights);vector<int> mem=members[x];mem.insert(mem.end(),members[y].begin(),members[y].end());live[x]=live[y]=false;prof.push_back(move(p));members.push_back(move(mem));live.push_back(true);
 }
 Profile out=move(prof.back());
 int refine=getenv("ALIGN_REFINE")?atoi(getenv("ALIGN_REFINE")):2;
 for(int pass=0;pass<refine;pass++){
  vector<int> order;for(int i=0;i<2*N-2;i++)order.push_back(i);
  // A deterministic permutation changes the order between passes.
  unsigned state=1234567+pass*987;for(int i=(int)order.size()-1;i>0;i--){state=state*1664525u+1013904223u;swap(order[i],order[state%(i+1)]);}
  if(N>40 && order.size()>24)order.resize(24);
  for(int node:order){vector<char> mask(N);for(int id:members[node])mask[id]=1;Profile a=subset(out,mask,true), b=subset(out,mask,false);if(!a.ids.empty()&&!b.ids.empty())out=mergeprof(a,b,mats,weights);}
 }
 vector<string> rows(N);for(int i=0;i<N;i++)rows[out.ids[i]]=out.rows[i];ofstream f(argv[2]);if(!f)return 1;for(int i=0;i<N;i++)f<<'>'<<s[i].name<<'\n'<<rows[i]<<'\n';return f?0:1;
}
