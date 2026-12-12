// Development check only. No assembly code calls this program.
#include "../common.hpp"
vector<string> load(string path){
    ifstream f(path);vector<string> out;string s;
    while(getline(f,s)){
        if(s.empty()) continue;
        if(s[0]=='>') out.emplace_back(); else out.back()+=s;
    }
    return out;
}
int N50(vector<int> x,long goal=0){
    if(!goal) goal=accumulate(x.begin(),x.end(),0l);
    sort(x.rbegin(),x.rend());
    for(int v:x) if((goal-=2*v)<=0)return v;
    return 0;
}
const int K=21;
struct Slot{U key; int ref,pos;};
vector<Slot> tbl(1<<26);
Slot* get(U k){
    I h=mix(k)&(tbl.size()-1);
    while(tbl[h].key && tbl[h].key!=k) h=(h+1)&(tbl.size()-1);
    return &tbl[h];
}
template<class F>void scan_k(const string& s,F f){
    U h=0;int valid=0;
    for(int p=0;p<s.size();p++){
        I c=nt[(B)s[p]]; if(c>3)valid=0;else valid++;
        h=((h<<2)|c)&((1ull<<(2*K))-1);
        if(valid>=K) f(p-K+1,h);
    }
}
struct Block {int ref,st,en,d,e,k;};
int edit(string a,string b){
    if(a==b) return 0;
    vector<int> d(b.size()+1);iota(d.begin(),d.end(),0);
    for(char c:a){int m=d[0]++;for(int j=1;j<d.size();j++){
        int k=d[j];d[j]=min({1+k,1+d[j-1],m+(c!=b[j-1])});m=k;
    }}
    return d.back();
}
int main(int argc,char**argv){setbuf(stdout,nullptr);
    if(argc<3){cerr<<"usage: check reference_directory contigs.fa...\n";return 2;}
    init_dna();vector<string> ref,title;
    long size=0;
    for(auto& path:fs::directory_iterator(argv[1])){
        if(path.path().extension()!=".fna")continue;
        for(auto &s:load(path.path())){
            title.push_back(path.path().stem());
            size+=s.size();
            ref.push_back(s);ref.push_back(rc(s));
        }
    }
    for(int i=0;i<ref.size();i+=2) scan_k(ref[i],[&](int p,U k){
        U y=revcode(k,K);if(!k||!y)return;
        auto e=get(min(k,y));if(e->key)e->ref=-1;
        else *e=(k<y)?Slot{k,i,p}:Slot{y,i+1,int(ref[i].size())-K-p};
    });
    for(int z=2;z<argc;z++){
        vector<vector<B>> seen;
        for(I i=0;i<ref.size();i+=2) seen.emplace_back(ref[i].size());
        long mis=0,extensive=0,mismatch=0,aligned=0,assemble=0,correct=0,unaligned=0;
        vector<int> lengths,blocks;
        ofstream errlog(string(argv[z])+".breaks");
        for(auto&s:load(argv[z])){
            int n=s.size();if(n<500)continue;
            lengths.push_back(n); assemble+=n;
            vector<Block> chain;
            scan_k(s,[&](int p,U k){
                if(!k || p%7)return;
                U rev=revcode(k,K);bool flip=k>rev;
                auto e=get(min(k,rev));if(!e->key || e->ref<0)return;
                int j=e->ref^flip;
                int x=(e->ref==j)?e->pos:int(ref[j].size())-e->pos-K;
                int d=x-p;
                if(!chain.empty()&&chain.back().d==d&&chain.back().ref==j&&chain.back().en>=p){
                    chain.back().en=p+K;chain.back().k++;
                }else chain.push_back({j,p,p+K,d,d,1});
            });
            vector<Block> comb;
            int nm=0,lastY=0;
            for(int k=0;k<chain.size();k++){
                auto a=chain[k];int x=a.st,y=a.en;auto &r=ref[a.ref];
                if(y<=lastY)continue;
                if(a.k<2 && k+1<chain.size() && a.ref!=chain[k+1].ref)continue;
                while(x>lastY && x+a.d>0 && s[x-1]==r[x+a.d-1])x--;
                x=max(x,lastY);
                int err=0;
                for(int q=k+1;q<chain.size();q++){
                    auto b=chain[q];
                    if(b.st-y>12000)break;
                    if(b.st<y || b.ref!=a.ref || b.st+b.d<y+a.e)continue;
                    int p=b.st-y,z=p+b.d-a.e;
                    if(p>12000)break;
                    if(abs(p-z)>max(18,p/10))continue;
                    int d=0;
                    if(p==z && s.compare(y,p,r,y+a.e,z)==0)d=0;
                    else {
                        string_view u(s.data()+y,p),v(r.data()+y+a.e,z);
                        while(!u.empty() && !v.empty() && u.front()==v.front()){
                            u.remove_prefix(1);v.remove_prefix(1);
                        }
                        while(!u.empty() && !v.empty() && u.back()==v.back()){
                            u.remove_suffix(1);v.remove_suffix(1);
                        }
                        d=edit(string(u),string(v));
                    }
                    if(d>max(8,p/8))continue;
                    err+=d;y=b.en;a.e=b.d;k=q;
                }
                while(y<n && y+a.e<r.size() && s[y]==r[y+a.e])y++;
                if(x<60 && a.d>=0 && !lastY){err+=edit(s.substr(0,x),r.substr(a.d,x));x=0;}
                if(y+60>n && n+a.e<=r.size()){err+=edit(s.substr(y),r.substr(y+a.e,n-y));y=n;}
                if(y-x<90)continue;
                int l=y-x;
                blocks.push_back(l);lastY=y;
                if(l>=2000) correct+=long(l)*min(l,50000);
                if(l>=160) nm++;
                aligned+=l;mismatch+=err;
                for(int p=x+a.d;p<y+a.e;p++)seen[a.ref/2][a.ref%2 ? r.size()-1-p:p]=1;
                comb.push_back({a.ref,x,y,a.d,a.e,a.k});
            }
            if(nm>=2){
                mis+=nm-1;
                Block prev{-1};
                for(auto &b:comb) if(b.en-b.st>=160){
                    if(prev.ref>=0 && (prev.ref!=b.ref || abs(b.d-prev.e)>1000))extensive++;
                    prev=b;
                }
                errlog<<lengths.size()<<" "<<n;
                for(auto x:comb)errlog<<" ["<<x.ref<<" "<<x.d<<" "<<x.st<<".."<<x.en<<"]";
                errlog<<endl;
            }
            if(!nm)unaligned++;
        }
        long cover=0;
        for(int i=0;i<seen.size();i++){
            long c=count(seen[i].begin(),seen[i].end(),1);cover+=c;
            if(getenv("DETAIL"))cerr<<i*2<<" "<<title[i]<<" "<<seen[i].size()<<" "<<c<<" "<<100.*c/seen[i].size()<<endl;
        }
        double cc=correct/50000./assemble, frac=double(cover)/size, dup=double(aligned)/cover, per=1e5*mismatch/aligned;
        printf("%s n=%lu bp=%ld N50=%d max=%d NG50=%d aligned=%ld unaligned=%ld splits=%ld large=%ld cov=%.4f dup=%.4f err=%.2f CC=%.5f est=%.5f\n",argv[z],lengths.size(),assemble,N50(lengths),lengths.empty()?0:*max_element(lengths.begin(),lengths.end()),N50(blocks,size),aligned,unaligned,mis,extensive,frac,dup,per,cc,frac*cc*max(0.,1-abs(dup-1))*pow(10,-per/5000)/(1+extensive*1e5/aligned));
    }
}
