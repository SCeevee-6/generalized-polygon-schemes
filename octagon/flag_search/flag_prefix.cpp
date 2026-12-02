#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using ptr=void*;
extern "C" {
ptr Z3_mk_config();ptr Z3_mk_context(ptr);void Z3_del_config(ptr);ptr Z3_mk_solver(ptr);
void Z3_solver_inc_ref(ptr,ptr);ptr Z3_mk_bool_sort(ptr);ptr Z3_mk_int_symbol(ptr,int);ptr Z3_mk_const(ptr,ptr,ptr);
ptr Z3_mk_not(ptr,ptr);ptr Z3_mk_or(ptr,unsigned,ptr const*);void Z3_solver_assert(ptr,ptr,ptr);
int Z3_solver_check(ptr,ptr);ptr Z3_solver_get_model(ptr,ptr);void Z3_model_inc_ref(ptr,ptr);
void Z3_model_dec_ref(ptr,ptr);bool Z3_model_eval(ptr,ptr,ptr,bool,ptr*);int Z3_get_bool_value(ptr,ptr);
}
constexpr int N=4680,K=24576,E=4096;
using edge=pair<int,int>;
struct Search{
 array<int,2048> left;array<int,1024> right;array<int,2*(N-1)> tree;array<int,K> base,flip{};
 array<int,E> baseline,destination; array<array<int,12>,E> route;
 vector<edge> skeleton[N];vector<edge> graph[N];ptr ctx,solver;array<ptr,K> pos,neg;
 set<vector<int>> cyclekeys; int nrows=0;
 void read(){
   ifstream in("flag-input.bin",ios::binary);auto get=[&](auto&v){in.read((char*)v.data(),v.size()*sizeof(v[0]));assert(in.good());};
   get(left);get(right);get(tree);get(base);get(baseline);
   for(int i=0;i<N-1;++i){int a=tree[2*i],b=tree[2*i+1];skeleton[a].push_back({b,-1});skeleton[b].push_back({a,-1});}
   auto cfg=Z3_mk_config();ctx=Z3_mk_context(cfg);Z3_del_config(cfg);solver=Z3_mk_solver(ctx);Z3_solver_inc_ref(ctx,solver);
   auto sort=Z3_mk_bool_sort(ctx);
   for(int i=0;i<K;++i){pos[i]=Z3_mk_const(ctx,Z3_mk_int_symbol(ctx,i),sort);neg[i]=Z3_mk_not(ctx,pos[i]);}
 }
 void build(int iter){
    for(int i=0;i<N;++i)graph[i]=skeleton[i];
    for(int input=0;input<E;++input){
      int word=input,z=1,off=0,j=0;
      for(int r:{4,2,4,2,4,2}){
        int bits=(r==4?2:1),idx=((word>>(z+bits))<<z)+(word&((1<<z)-1));int digit=(word>>z)&(r-1);
        for(int k=0;k<(r==4?3:1);++k){
          int step=(k==1?2:1),sub=(r==2?0:2*k+(step==1?(digit>>1):(digit&1)));
          int id=off+(r==4?6:1)*idx+sub;route[input][j++]=id;
          if(base[id]^flip[id])digit^=step;
        }
        word=(word&~((r-1)<<z))|(digit<<z);z+=bits;off+=E/r*(r==4?6:1);
      }
      assert(j==12 && off==K);destination[input]=word;
      if(!iter)assert(word==baseline[input]);
      int a=left[input>>1],b=right[word&1023];graph[a].push_back({b,input});graph[b].push_back({a,input});
    }
 }
 void cut(vector<int> crossings,int horizon){
   vector<int> ids;
   for(int u:crossings)for(int j=0;j<horizon;j++) ids.push_back(route[u][j]);
   sort(ids.begin(),ids.end());ids.erase(unique(ids.begin(),ids.end()),ids.end());assert(!ids.empty());
   vector<ptr> clause; for(int id:ids)clause.push_back(flip[id]?neg[id]:pos[id]);
   Z3_solver_assert(ctx,solver,Z3_mk_or(ctx,clause.size(),clause.data()));++nrows;
 }
 int grids(){
   int seen[32*32*32];fill(begin(seen),end(seen),-1);int found=0;
   for(int v=0;v<2048;v++){
     int u=2*v;assert((destination[u]&1)==0 && (destination[u+1]&1)==1);
     int code=((v>>6)*32+((destination[u]>>1)&31))*32+((destination[u+1]>>1)&31);
     if(seen[code]<0){seen[code]=v;continue;}
     int w=2*seen[code];cut({u,u+1,w,w+1},7);found++;
   }
   return found;
 }
 int prefix(int a,int b,bool onleft){
    int widths[8]={2,1,2,1,2,1,2,1},bits=onleft?12:0;
    for(int h=0;h<7;h++){
      int w=widths[onleft?h:7-h];if(onleft)bits-=w;
      if(((a^b)>>bits)&((1<<w)-1))return h;
      if(!onleft)bits+=w;
    }return 7;
 }
 void shortcut(const vector<pair<int,bool>>& seq){
    const int cumulative[9]={0,0,3,4,7,8,11,12,12};
    int n=seq.size();vector<int> ad(n),bd(n),ids;
    for(int i=0;i<n;i++){
       int j=(i+1)%n;int a=seq[i].first,b=seq[j].first;
       bool connectA=!seq[i].second;
       assert(seq[j].second!=seq[i].second);
       int h=prefix(connectA?a:destination[a],connectA?b:destination[b],connectA);
       (connectA?ad:bd)[i]=(connectA?ad:bd)[j]=h+1;
    }
    for(int i=0;i<n;i++)for(int k=cumulative[8-ad[i]];k<cumulative[bd[i]];k++)ids.push_back(route[seq[i].first][k]);
    sort(ids.begin(),ids.end());ids.erase(unique(ids.begin(),ids.end()),ids.end());
    assert(!ids.empty());vector<ptr> clause;
    for(int id:ids)clause.push_back(flip[id]?neg[id]:pos[id]);
    Z3_solver_assert(ctx,solver,Z3_mk_or(ctx,clause.size(),clause.data()));++nrows;
 }
 int cycles(int it,int limit){
   int added=0;cyclekeys.clear();
   for(int ii=0;ii<N;ii++){
     int s=(ii*71+it*239)%N;
     int level[N],parent[N],how[N],queue[N],hd=0,tl=0;fill(level,level+N,-1);
     queue[tl++]=s;level[s]=0;parent[s]=-1;how[s]=-1;
     while(hd<tl){
       int a=queue[hd++];if(level[a]>=7)continue;
       for(auto [b,e]:graph[a]){
         if(level[b]<0){level[b]=level[a]+1;parent[b]=a;how[b]=e;queue[tl++]=b;continue;}
         if(parent[a]==b||parent[b]==a||level[a]+level[b]+1>14)continue;
         int x=a,y=b;vector<pair<int,bool>> leftpart,rightpart,seq;
         if(e>=0)seq.push_back({e,a==left[e>>1]});
         auto up=[&](int&v,vector<pair<int,bool>>&part){int ed=how[v];if(ed>=0)part.push_back({ed,v==left[ed>>1]});v=parent[v];};
         while(level[x]>level[y])up(x,leftpart);
         while(level[y]>level[x])up(y,rightpart);
         while(x!=y){up(x,leftpart);up(y,rightpart);}
         seq.insert(seq.end(),rightpart.begin(),rightpart.end());
         for(auto i=leftpart.rbegin();i!=leftpart.rend();++i)seq.push_back({i->first,!i->second});
         vector<int> ids;for(auto item:seq)ids.push_back(item.first);
         sort(ids.begin(),ids.end());assert(ids.size()>=4);if(!cyclekeys.insert(ids).second)continue;
         shortcut(seq);if(++added>=limit)return added;
       }
     }
   }
   return added;
 }
 void run(int rounds){
   for(int it=0;it<rounds;it++){
      build(it);int g=grids(),c=cycles(it,1000);
      if(!it){assert(g==1024 && c==0);}
      if(it<6||it%20==0)cout<<"iteration "<<it<<" repeated triples "<<g<<" short cycle cuts "<<c<<" cumulative clauses "<<nrows<<endl;
      if(!g&&!c){cout<<"candidate reconstruction saved"<<endl;ofstream f("flag-candidate.bin",ios::binary);f.write((char*)destination.data(),E*4);return;}
      int sat=Z3_solver_check(ctx,solver);if(sat!=1){cout<<"Z3 result "<<sat<<endl;return;}
      auto model=Z3_solver_get_model(ctx,solver);Z3_model_inc_ref(ctx,model);
      for(int i=0;i<K;i++){ptr out;assert(Z3_model_eval(ctx,model,pos[i],true,&out));flip[i]=(Z3_get_bool_value(ctx,out)==1);}
      Z3_model_dec_ref(ctx,model);
   }cout<<"reached "<<rounds<<" candidates without classification; total clauses "<<nrows<<endl;
 }
};
int main(int argc,char**argv){static Search s;s.read();s.run(stoi(argv[1]));}
