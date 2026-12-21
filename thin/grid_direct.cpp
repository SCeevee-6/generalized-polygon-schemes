// A separate C++20 replay of the grid lemma. No input files required.
// See grid_path_closure.md for the metric tests.
#ifdef NDEBUG
#error This program requires assertions
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Line=array<int,3>;
using Mask=uint64_t;
using Batch=vector<pair<int,int>>;

// Only hints. Every requested path is checked to be forced at insertion.
// The following batches are from grid_path_certificates.json.
map<string,vector<Batch>> hints={
    {"000000000",{{{0,73}}}},
    {"000000002",{{{45,74},{49,70}}}},
    {"000000022",{{{18,73},{26,67}}}},
    {"000000111",{{{0,71}}}},
    {"000000222",{{{38,66},{41,79}}}},
    {"000001220",{{{60,80}}}},
    {"000002002",{{{37,78},{40,65}}}},
    {"000011011",{{{60,71}}}},
    {"000011022",{{{4,67}}}},
    {"000012102",{{{56,78}}}},
    {"001001222",{{{26,67}},{{37,17},{37,47}},{{33,41}}}},
    {"001002111",{{{15,74},{26,63}},{{0,67},{0,73}}}},
    {"001010100",{{{62,64}}}},
    {"001010102",{{{58,63}}}},
    {"001010122",{{{54,67}}}},
    {"001010200",{{{46,65}}}},
    {"001010202",{{{0,67}}}},
    {"001010211",{{{0,67}}}},
    {"001010222",{{{42,72}}}},
    {"001012102",{{{44,29},{44,54},{44,69}}}},
    {"001020120",{{{61,68}}}},
    {"001021120",{{{62,74}}}},
    {"001110221",{{{22,68},{27,74},{35,68},{36,64},{37,80},{50,72},{52,75},{60,75}},{{0,72}}}},
    {"002002002",{{{14,75},{14,77},{20,65}},{{27,57}},{{45,29},{45,88}}}},
    {"002002111",{{{58,67}}}},
    {"002012102",{{{52,67},{56,78}}}},
};

struct Square {
    int d[4][4]{}; // Three points first, then their line. Incidence units.
    Square(int h,int a,int b,Line pi) {
        d[3][3]=2*h;
        for (int i=0;i<3;++i) {
            d[i][3]=h==0?1:h==4?7:2*h-1+2*(i!=a);
            d[3][i]=h==0?1:h==4?7:2*h-1+2*(i!=b);
            for (int j=0;j<3;++j) {
                if (h==0 || h==4) d[i][j]=2*((h==4?3:0)+(pi[i]!=j));
                else d[i][j]=2*((h-1)+(i!=a)+(j!=b));
            }
        }
    }
};
vector<Square> squares;
Mask joined[39][39], cells[3][3][5];
constexpr Mask full=(Mask(1)<<39)-1;

// Inspect every triangle and every four-vertex subset of three lines.
// Distinct labels in different blocks are allowed to have distance zero.
bool compatible(int ab,int bc,int ac) {
    int D[12][12];
    for (int i=0;i<12;++i) for (int j=i;j<12;++j) {
        int a=i/4,b=j/4;
        int id=a==b?0:a==1?bc:b==1?ab:ac;
        D[i][j]=D[j][i]=squares[id].d[i%4][j%4];
    }
    for (int i=0;i<12;++i) for (int j=0;j<i;++j) for (int k=0;k<j;++k) {
        int x=D[i][j],y=D[j][k],z=D[k][i];
        if (x+y+z<2*max({x,y,z})) return false;
        for (int l=0;l<k;++l) {
            int a=x+D[k][l],b=y+D[i][l],c=z+D[j][l];
            if (a>b) swap(a,b);
            if (b>c) swap(b,c);
            if (a+b<16 && max(a,b)<c) return false;
        }
    }
    return true;
}

void tables() {
    Line pi={0,1,2};
    do {
        squares.emplace_back(0,0,0,pi);
        squares.emplace_back(4,0,0,pi);
    } while (next_permutation(pi.begin(),pi.end()));
    for (int h=1;h<=3;++h) for (int a=0;a<3;++a) for (int b=0;b<3;++b)
        squares.emplace_back(h,a,b,pi);
    assert(squares.size()==39);
    for (int a=0;a<39;++a) {
        for (int i=0;i<3;++i) for (int j=0;j<3;++j)
            cells[i][j][squares[a].d[i][j]/2]|=Mask(1)<<a;
        for (int b=0;b<39;++b) for (int c=0;c<39;++c)
            if (compatible(a,b,c)) joined[a][b]|=Mask(1)<<c;
    }
}

struct Network {
    // Bit d represents point distance d. New labels may coincide.
    vector<vector<unsigned>> dist;
    vector<Line> lines;
    int add() {
        int n=dist.size();
        for (auto& r:dist) r.push_back(31);
        dist.emplace_back(n+1,31);
        dist[n][n]=1;
        return n;
    }
    void fix(int i,int j,int d) {
        dist[i][j]&=1u<<d;
        dist[j][i]&=1u<<d;
        assert(dist[i][j]);
    }
    bool possible() {
        int n=lines.size();
        vector<vector<Mask>> M(n,vector<Mask>(n,full));
        for (int i=0;i<n;++i) M[i][i]=1; // identity order on this line
        bool change=true;
        while (change) {
            change=false;
            for (int a=0;a<n;++a) for (int b=0;b<n;++b) {
                Mask& m=M[a][b];
                Mask old=m;
                for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
                    int x=lines[a][i],y=lines[b][j];
                    Mask allow=0;
                    for (int d=0;d<=4;++d)
                        if (dist[x][y] & (1u<<d)) allow|=cells[i][j][d];
                    m&=allow;
                    if (!m) return false;
                    unsigned keep=0;
                    for (int d=0;d<=4;++d) if (m&cells[i][j][d]) keep|=1u<<d;
                    if (keep!=dist[x][y]) {
                        dist[x][y]=dist[y][x]=keep;
                        change=true;
                    }
                }
                if (old!=m) change=true;
            }
            for (int b=0;b<n;++b) for (int a=0;a<n;++a) for (int c=0;c<n;++c) {
                Mask& ac=M[a][c];
                Mask keep=0;
                for (Mask x=M[a][b]; x && (keep&ac)!=ac; x&=x-1)
                    for (Mask y=M[b][c]; y && (keep&ac)!=ac; y&=y-1)
                        keep|=joined[countr_zero(x)][countr_zero(y)];
                if (!(ac&keep)) return false;
                if ((ac&keep)!=ac) {
                    ac&=keep;
                    change=true;
                }
            }
        }
        return true;
    }
    void extend(const Batch& todo) {
        const auto before=dist;
        int n=before.size();
        set<pair<int,int>> edges;
        for (Line l:lines) for (int x:l) for (int y:l) if (x<y) edges.emplace(x,y);
        for (auto [a,b]:todo) {
            assert(a>=0 && a<n && b>=0 && b<n);
            assert(before[a][b]==4 || before[a][b]==8);
            int d=before[a][b]==4 ? 2 : 3;
            vector<int> path={a};
            for (int i=1;i<d;++i) {
                int x=0;
                while (x<n && (before[a][x]!=(1u<<i) || before[b][x]!=(1u<<(d-i)))) ++x;
                path.push_back(x==n ? add() : x);
            }
            path.push_back(b);
            for (int i=0;i<d;++i) {
                int x=path[i],y=path[i+1];
                if (edges.insert(minmax(x,y)).second) lines.push_back({x,y,add()});
                for (int j=i+1;j<=d;++j) fix(x,path[j],j-i);
            }
        }
    }
};

int cell_relation(int x,int y) {
    return x/3==y/3 ? 0 : x%3==y%3 ? 1 : 2;
}

// Build the point distances to the tips using only the initial directions.
// For each of the 18 remaining middle lines obtain its third point by
// completing each distance triple on the line.
bool seed(Network& g,const string& word) {
    int next[9][9]{},mate[9][9]{};
    vector<array<int,9>> profile(81);
    for (int i=0;i<81;++i) g.add();
    for (int x=0;x<9;++x) {
        profile[x].fill(3);
        profile[x][x]=0;
        int row=9+2*x,col=10+2*x;
        g.lines.push_back({x,row,col});
        profile[row].fill(4);
        profile[col].fill(4);
        profile[row][x]=profile[col][x]=1;
        vector<int> other;
        for (int y=0;y<9;++y) if (x!=y) {
            int t=cell_relation(x,y);
            if (t==2) other.push_back(y);
            else {
                profile[row][y]=2+t;
                profile[col][y]=3-t;
            }
        }
        assert(other.size()==4);
        // In row-major order the three partners have indices i XOR 1,2,3.
        for (int i=0;i<4;++i) {
            int j=i^(1+word[x]-'0');
            int y=other[i],z=other[j],p=27+4*x+i;
            assert(cell_relation(y,z)==word[x]-'0');
            next[x][y]=p;
            mate[x][y]=z;
            profile[p].fill(4);
            profile[p][x]=1;
            profile[p][y]=2;
            profile[p][z]=3;
            if (j<i) g.lines.push_back({x,p,27+4*x+j});
        }
    }
    for (int i=0;i<3;++i) {
        g.lines.push_back({9+6*i,11+6*i,13+6*i});
        g.lines.push_back({10+2*i,16+2*i,22+2*i});
    }
    int u=63;
    for (int x=0;x<9;++x) for (int y=x+1;y<9;++y) if (cell_relation(x,y)==2) {
        int a=next[x][y],b=next[y][x];
        g.lines.push_back({a,b,u});
        int twos=0;
        for (int t=0;t<9;++t) {
            int m=profile[a][t],n=profile[b][t];
            assert(abs(m-n)<=1);
            profile[u][t]=m==n ? m-1 : max(m,n);
            if (profile[u][t]==2) ++twos;
        }
        assert((twos==3)==(mate[x][y]==mate[y][x]));
        if (twos>2) return false;
        ++u;
    }
    assert(u==81 && g.lines.size()==51);
    for (int i=0;i<81;++i) {
        for (int j=0;j<i;++j) {
            assert(profile[i]!=profile[j]);
            g.dist[i][j]&=30;
            g.dist[j][i]&=30;
        }
        for (int t=0;t<9;++t) g.fix(i,t,profile[i][t]);
    }
    return true;
}

// Generate extra path hints by changing cell names. Only path requests
// are transported. Each of the 19,683 labelled seeds is tested afresh.
void expand_hints() {
    auto original=hints;
    for (const auto& [s,recipe]:original) {
        Network source;
        bool valid=seed(source,s);
        assert(valid);
        Line rows={0,1,2};
        do {
            Line cols={0,1,2};
            do {
                for (bool flip:{false,true}) {
                    string t=s;
                    int image[9];
                    for (int i=0;i<9;++i) {
                        int a=rows[i/3],b=cols[i%3];
                        if (flip) swap(a,b);
                        image[i]=3*a+b;
                        t[image[i]]=(flip && s[i]!='2') ? char('1'-(s[i]-'0')) : s[i];
                    }
                    if (hints.count(t)) continue;
                    Network target;
                    bool good=seed(target,t);
                    assert(good);
                    auto rename=[&](int x) {
                        if (x>=81) return x;
                        for (int y=0;y<81;++y) {
                            int i=0;
                            while (i<9 && source.dist[x][i]==target.dist[y][image[i]]) ++i;
                            if (i==9) return y;
                        }
                        throw "no image of seed point";
                    };
                    auto copy=recipe;
                    for (auto& batch:copy) for (auto& [a,b]:batch) {
                        a=rename(a);
                        b=rename(b);
                    }
                    hints[t]=copy;
                }
            } while (next_permutation(cols.begin(),cols.end()));
        } while (next_permutation(rows.begin(),rows.end()));
    }
}

int main() {
    tables();
    expand_hints();
    int labelled[3]={};
    for (int k=0;k<19683;++k) {
        string s(9,'0');
        int z=k;
        for (int i=8;i>=0;--i,z/=3) s[i]+=z%3;
        Network g;
        int reason=0;
        if (seed(g,s)) {
            reason=1;
            if (g.possible()) {
                reason=2;
                bool excluded=false;
                for (const auto& batch:hints.at(s)) {
                    g.extend(batch);
                    if (!g.possible()) { excluded=true; break; }
                }
                assert(excluded);
            }
        }
        ++labelled[reason];
    }
    string label[]={"Three tips at distance two","Seed contradiction","Forced path contradiction"};
    for (int i=0;i<3;++i) cout<<label[i]<<": "<<labelled[i]<<" words.\n";
    cout<<"All 19683 labelled words excluded. A centered transversal exists.\n";
}
