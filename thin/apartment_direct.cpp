// Independent verification of the seventh-point lemma. C++17, standard library.
// Run with apartment_weights.txt on standard input. Keep assertions enabled.
#ifdef NDEBUG
#error This program requires assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;

using Int = int64_t;
using Mask = uint64_t;
using Triple = array<int,3>;
using Cycle = array<int,8>;
using Weights = array<Int,57>;
using Lines = vector<Triple>;
Int anchor;
map<Triple,Int> pattern;
map<char,map<string,Weights>> weights;

// A word lists distances to points. On each line the third distance
// is forced by any two. A negative result means that the pair is illegal.
int third(int x, int y) {
    if (abs(x-y)>1) return -1;
    return x==y ? x-1 : max(x,y);
}

Lines fan(int n) {
    Lines lines;
    for (int a=2; a<2+7*n; a+=7) {
        lines.push_back({0,a,a+3});
        lines.push_back({a,a+1,a+4});
        lines.push_back({a+1,a+2,a+5});
        lines.push_back({a+2,1,a+6});
    }
    return lines;
}
Lines theta() {
    Lines lines = {{0,7,14},{3,10,17}};
    for (int a : {0,7,14})
        for (int i=a; i<a+3; ++i) lines.push_back({i,i+1,i+4});
    return lines;
}

// Append distances to line vertices, converting everything to incidence units.
vector<int> heights(const string& x, const Lines& lines) {
    vector<int> v;
    for (char c:x) v.push_back(2*(c-'0'));
    for (auto [a,b,c]:lines) v.push_back(1+min({v[a],v[b],v[c]}));
    return v;
}

// Construct an apartment or the opposite-line diagram. Determine the core
// metric by shortest paths. Fill third points by the projection rule twice.
struct Diagram {
    int n;
    Lines lines;
    vector<vector<int>> d;
    Diagram(int n, Lines lines, int first_spare_line): n(n), lines(lines) {
        int m=n+lines.size();
        d.assign(m,vector<int>(m,100));
        for (int i=0;i<n;++i) d[i][i]=0;
        for (auto [a,b,c]:lines)
            for (int i:{a,b,c}) for (int j:{a,b,c}) if (i!=j) d[i][j]=1;
        for (int k=0;k<n;++k) for (int i=0;i<n;++i) for (int j=0;j<n;++j)
            d[i][j]=min(d[i][j],d[i][k]+d[k][j]);
        vector<bool> core(n,true);
        for (int j=first_spare_line;j<int(lines.size());++j) core[lines[j][2]]=false;
        for (bool flag : {true,false}) for (int i=0;i<n;++i) if (core[i]==flag)
            for (int j=first_spare_line;j<int(lines.size());++j) {
                auto [a,b,c]=lines[j];
                d[c][i]=d[i][c]=third(d[i][a],d[i][b]);
                assert(0<=d[i][c] && d[i][c]<=4);
            }
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) d[i][j]*=2;
        for (int i=0;i<m;++i) for (int j=n;j<m;++j) {
            auto [a,b,c]=lines[j-n];
            d[i][j]=d[j][i]=i==j ? 0 : 1+min({d[i][a],d[i][b],d[i][c]});
        }
    }
    bool possible(const string& x) const {
        auto h=heights(x,lines);
        int m=h.size();
        vector<int> incoming(n);
        for (int j=n;j<m;++j)
            for (int i:lines[j-n]) if (h[i]<8 && h[j]<h[i] && ++incoming[i]>1)
                return false;
        for (int i=0;i<m;++i) for (int j=0;j<i;++j) {
            if (h[i]+h[j]<d[i][j] || abs(h[i]-h[j])>d[i][j]) return false;
            for (int k=0;k<j;++k) {
                int a=h[i]+d[j][k], b=h[j]+d[i][k], c=h[k]+d[i][j];
                if (min({a+b,b+c,c+a})<16) {
                    int z=max({a,b,c});
                    if ((a==z)+(b==z)+(c==z)<2) return false;
                }
            }
        }
        return true;
    }
};

// All fillings of one arm, including its spare points.
vector<string> arms(int a,int b,bool point) {
    vector<string> answer;
    for (int i=0;i<=4;++i) for (int j=0;j<=4;++j)
        for (int k=0;k<=(point?4:0);++k) {
            vector<int> v={a,i,j};
            if (point) v.push_back(k);
            v.push_back(b);
            string x;
            for (int t:v) x+=char('0'+t);
            if (point) x=x.substr(1,3);
            for (size_t t=1;t<v.size();++t) {
                int r=third(v[t-1],v[t]);
                if (r<0) break;
                x+=char('0'+r);
            }
            if (x.size()==7) answer.push_back(x);
        }
    return answer;
}

vector<string> point_words() {
    Diagram cycle(16,fan(2),0);
    vector<string> answer;
    for (int a=0;a<=4;++a) for (int b=0;b<=4;++b) {
        string ends={char('0'+a),char('0'+b)};
        auto arm=arms(a,b,true);
        int n=arm.size();
        vector<vector<bool>> ok(n,vector<bool>(n));
        for (int i=0;i<n;++i) for (int j=0;j<n;++j)
            ok[i][j]=cycle.possible(ends+arm[i]+arm[j]);
        vector<int> choice;
        auto visit=[&](auto&& self,int left,int right)->void {
            if (choice.size()==5) {
                if ((a>0 && a<4 && left!=1) || (b>0 && b<4 && right!=1)) return;
                string word=ends;
                for (int i:choice) word+=arm[i];
                answer.push_back(word);
                return;
            }
            for (int i=0;i<n;++i) {
                if (any_of(choice.begin(),choice.end(),[&](int j){return !ok[j][i];}))
                    continue;
                choice.push_back(i);
                self(self,left+(arm[i][0]<=ends[0]),right+(arm[i][2]<=ends[1]));
                choice.pop_back();
            }
        };
        visit(visit,0,0);
    }
    return answer;
}
vector<string> line_words() {
    Diagram diagram(21,theta(),2);
    vector<string> answer;
    vector<Triple> ends;
    for (int a=0;a<4;++a) for (int i=0;i<3;++i) {
        Triple t={a+1,a+1,a+1};
        t[i]=a;
        ends.push_back(t);
    }
    for (auto a:ends) for (auto b:ends) {
        auto u=arms(a[0],b[0],false),v=arms(a[1],b[1],false),w=arms(a[2],b[2],false);
        for (auto& i:u) for (auto& j:v) for (auto& k:w) {
            string x=i+j+k;
            bool seventh=true;
            for (int t:{4,6,11,13,18,20}) if (x[t]!='3') seventh=false;
            if (!seventh && diagram.possible(x)) answer.push_back(x);
        }
    }
    return answer;
}

struct Observer {
    Triple ids;
    array<Mask,3> inward{};
};

vector<Observer> triples(const vector<string>& words,const Lines& lines,bool point) {
    int n=words.size(),m=words[0].size();
    unordered_map<string,int> index;
    vector<vector<int>> h;
    for (int i=0;i<n;++i) {
        index[words[i]]=i;
        h.push_back(heights(words[i],point ? lines : Lines{}));
    }
    assert(int(index.size())==n);
    vector<Observer> out;
    string z(m,'0');
    for (int i=0;i<n;++i) for (int j=i;j<n;++j) {
        int t=0;
        for (;t<m;++t) {
            int a=third(words[i][t]-'0',words[j][t]-'0');
            if (a<0) break;
            z[t]=char('0'+a);
        }
        if (t<m) continue;
        auto pos=index.find(z);
        if (pos==index.end() || pos->second<j) continue;
        int k=pos->second;
        Observer H{{i,j,k}};
        bool good=true;
        for (int a=0;a<int(h[i].size());++a) {
            int x=h[i][a],y=h[j][a],w=h[k][a];
            int d=min({x,y,w})+1;
            if (x==1 && y==1 && w==1) d=0; // the target line itself
            if (d>8 || (x<d)+(y<d)+(w<d)!=(d==0?0:d==8?3:1)) {
                good=false;
                break;
            }
            for (int r=0;r<3;++r) {
                int e=h[H.ids[r]][a];
                if (d<e && e<8) H.inward[r] |= Mask(1)<<a;
            }
        }
        if (good) out.push_back(H);
    }
    return out;
}

// A point is incident with five lines. Each target strictly between
// distance zero and eight must be covered by exactly one of them.
bool cover(const vector<Mask>& sets,Mask remaining,int slots) {
    if (!remaining) return !slots || (!sets.empty() && sets.front()==0);
    if (!slots) return false;
    Mask bit=remaining & -remaining;
    for (Mask s:sets) if ((s&bit) && (s&remaining)==s)
        if (cover(sets,remaining^s,slots-1)) return true;
    return false;
}
void prune(const vector<string>& words,const Lines& lines,bool point,vector<Observer>& all) {
    int n=words.size();
    vector<Mask> active(n);
    for (int i=0;i<n;++i) {
        auto h=heights(words[i],point ? lines : Lines{});
        for (int a=0;a<int(h.size());++a)
            if (0<h[a] && h[a]<8) active[i]|=Mask(1)<<a;
    }
    while (true) {
        vector<vector<Mask>> choices(n);
        for (auto& H:all) for (int r=0;r<3;++r)
            choices[H.ids[r]].push_back(H.inward[r]);
        vector<bool> bad(n);
        for (int i=0;i<n;++i) {
            auto& c=choices[i];
            sort(c.begin(),c.end());
            c.erase(unique(c.begin(),c.end()),c.end());
            bad[i]=!cover(c,active[i],5);
        }
        auto it=remove_if(all.begin(),all.end(),[&](const Observer& H) {
            auto [i,j,k]=H.ids;
            return bad[i] || bad[j] || bad[k];
        });
        if (it==all.end()) {
            cout << n-count(bad.begin(),bad.end(),true) << " supported words, "
                 << all.size() << " surviving triples." << endl;
            return;
        }
        all.erase(it,all.end());
    }
}

// These permutations are only a compact way of specifying integer weights.
// Every named word and every unordered triple is checked individually.
void load_weights() {
    string line;
    getline(cin,line);
    anchor=stoll(line);
    assert(anchor==5000000);
    while (getline(cin,line)) {
        istringstream in(line);
        char kind=0;
        in>>kind;
        if (kind=='T') {
            Triple key;
            Int v;
            in>>key[0]>>key[1]>>key[2]>>v;
            assert(in && -40000000000LL<=v && v<=40000000000LL);
            pattern[key]=v;
            continue;
        }
        assert(kind=='P' || kind=='L');
        bool point=kind=='P';
        string word;
        in>>word;
        assert(word.size()==(point?37u:21u));
        Weights w{};
        int a;
        while (in>>a) {
            assert(0<=a && a<(point?57:21));
            in>>w[a];
            assert(in && -40000000000LL<=w[a] && w[a]<=40000000000LL);
        }
        vector<int> pi(point?5:3);
        iota(pi.begin(),pi.end(),0);
        do {
            for (int flip=0;flip<=(point?0:1);++flip) {
                array<int,57> g;
                iota(g.begin(),g.end(),0);
                for (int i=0;i<int(pi.size());++i) {
                    for (int j=0;j<7;++j) {
                        int t=flip ? (j<4 ? 3-j : 10-j) : j;
                        int offset=point?2:0;
                        g[offset+7*i+j]=offset+7*pi[i]+t;
                    }
                    if (point) for (int j=0;j<4;++j) g[37+4*i+j]=37+4*pi[i]+j;
                }
                string name=word;
                for (int j=0;j<int(word.size());++j) name[j]=word[g[j]];
                auto& v=weights[kind][name];
                for (int j=0;j<57;++j) {
                    v[j]+=(point?1:10)*w[g[j]];
                    assert(-4800000000000LL<=v[j] && v[j]<=4800000000000LL);
                }
            }
        } while (next_permutation(pi.begin(),pi.end()));
    }
}

vector<Cycle> cycles(bool point) {
    vector<Cycle> result;
    int n=point?5:3;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (i!=j) {
        int a=7*i,b=7*j;
        if (point) result.push_back({0,a+2,a+3,a+4,1,b+4,b+3,b+2});
        else {
            result.push_back({a,a+1,a+2,a+3,b+3,b+2,b+1,b});
            result.push_back({a+3,a+2,a+1,a,b,b+1,b+2,b+3});
        }
    }
    return result;
}

Int check(bool point) {
    auto words=point ? point_words() : line_words();
    auto lines=point ? fan(5) : theta();
    auto all=triples(words,lines,point);
    cout<<(point?"Point":"Line")<<" diagram: "<<words.size()<<" words, "
        <<all.size()<<" triples before pruning."<<endl;
    prune(words,lines,point,all);
    vector<Weights> beta;
    vector<Int> base;
    auto marked=cycles(point);
    vector<vector<int>> row;
    for (const string& x:words) {
        auto h=heights(x,point ? lines : Lines{});
        auto v=weights[point?'P':'L'][x];
        Int c=point && x[0]=='0' ? 120*anchor : 0;
        for (int j=0;j<57;++j) if (v[j]) {
            assert(j<int(h.size()) && 0<h[j] && h[j]<8);
            c-=v[j];
        }
        base.push_back(c);
        beta.push_back(v);
        row.emplace_back();
        for (auto& cycle:marked) {
            int t=0;
            for (int k:cycle) t=10*t+(x[k]-'0');
            row.back().push_back(t);
        }
    }
    // Each inward weight contributes 4 times on the unique inward line
    // and -1 times on each of the other four lines.
    Int largest=INT64_MIN;
    for (const auto& H:all) {
        Int score=0;
        for (int r=0;r<3;++r) {
            int i=H.ids[r];
            score+=base[i];
            for (int a=0;a<57;++a) if (H.inward[r] & (Mask(1)<<a))
                score+=5*beta[i][a];
        }
        auto [i,j,k]=H.ids;
        for (int t=0;t<int(marked.size());++t) {
            Triple key={row[i][t],row[j][t],row[k][t]};
            sort(key.begin(),key.end());
            auto it=pattern.find(key);
            if (it!=pattern.end()) score+=(point?600:-1000)*it->second;
        }
        largest=max(largest,score);
    }
    assert(!all.empty());
    cout<<"Largest individual line score: "<<largest<<endl;
    return largest;
}

int main() {
    load_weights();
    Int a=check(true), b=check(false);
    assert(-1000000000000000LL<=a && a<=1000000000000000LL);
    assert(-1000000000000000LL<=b && b<=1000000000000000LL);
    cout<<"Required total: "<<600*anchor<<". Upper bound: "<<2925*(a+b)<<"."<<endl;
    assert(2925*(a+b)<600*anchor);
    cout<<"An opposite-line pair admits a seventh point."<<endl;
}
