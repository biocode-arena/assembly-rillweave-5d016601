#pragma once
namespace shortreads {
constexpr int K=29, S=13, W=K-S;
constexpr U MASK=(1ull<<(2*K))-1, MULT=0x9e3779b97f4a7c15ULL;
constexpr int CB=64-2*K;
constexpr U CM=(1ull<<CB)-1;
// Multiplication modulo 4^K gives reversible keys, leaving CB count bits.
constexpr U inverse(U a){ U b=a; for(int i=0;i<6;i++) b*=2-a*b; return b; }
inline U hashkey(U x){return (x*MULT)<<CB;}
inline U unkey(U h){return ((h>>CB)*inverse(MULT))&MASK;}
constexpr int PART=256;

// Closed syncmers. Both ends count on a tie, including in low complexity sequence.
template<typename F> inline void scan(const string &s,F func){
    I ring[32]={},low=~0u;
    U x=0; int lastN=-1,best=-1; I r=0;
    for(int i=0;i<(int)s.size();i++){
        I b=nt[(B)s[i]]; if(b==4) lastN=i;
        x=((x<<2)|(b&3))&MASK;
        r=(r>>2)|((3-(b&3))<<(2*S-2));
        I a=min((I)x & ((1<<(2*S))-1),r);
        I z=(a*2654435769u); z=(z^(z>>16))*0x7feb352du;
        ring[i&31]=z;
        if(z<=low){low=z;best=i;}
        else if(best<i-W){
            low=z; best=i;
            for(int j=i-1;j>=i-W;j--) if(ring[j&31]<low){low=ring[j&31];best=j;}
        }
        if(i-lastN>=K && (z==low || ring[(i-W)&31]==low)){
            U y=revcode(x,K); func(i-K+1,hashkey(min(x,y)),x>y);
        }
    }
}
struct Raw {string s,q;};
// Try a gapless overlap of the inward-facing mates using short exact seeds.
static bool mergepair(Raw& a,Raw& b){
    int m=a.s.size(),n=b.s.size();
    if(min(m,n)<28 || max(m,n)>600) return false;
    char t[604]; for(int i=0;i<n;i++) t[i]=comp[(B)b.s[n-1-i]];
    H where[512]={}; I h=0;
    for(int i=0;i<m;i++){
        h=((h<<2)+nt[(B)a.s[i]])&65535;
        if(i>=7) where[(h*2654435769u)>>23]=i;
    }
    int last=-10000;
    h=0;
    for(int i=0;i<n;i++){
        h=((h<<2)+nt[(B)t[i]])&65535;
        if(i<7 || (i%4)!=3) continue;
        int j=where[(h*2654435769u)>>23];
        if(!j || j-i==last || memcmp(a.s.data()+j-7,t+i-7,8)) continue;
        last=j-i;
        int lo=max(0,last), hi=min(m,last+n), len=hi-lo;
        if(len<24 || hi<28) continue;
        int miss=0, lim=1+len/15, high=0;
        for(int k=lo;k<hi;k++){
            if(a.s[k]!=t[k-last]){
                miss++;
                if(min(a.q[k],b.q[n-1-k+last])>=53) high++;
                if(miss>lim || high>len/25) break;
            }
        }
        if(miss>lim || high>len/25) continue;
        int end=last+n;
        a.s.resize(end);
        for(int k=lo;k<hi;k++) if(a.s[k]!=t[k-last]){
            if(a.q[k]<b.q[end-1-k] || a.s[k]=='N') a.s[k]=t[k-last];
        }
        if(end>hi) memcpy(a.s.data()+hi,t+hi-last,end-hi);
        b.s.clear(); return true;
    }
    return false;
}
static void trim(Raw& a){
    int n=a.s.size();
    int score=0,best=0;
    for(int i=n-1;i>=0;i--){
        score+=(a.s[i]=='N'?18:51-int(a.q[i]));
        if(score<0)break;
        if(score>best){best=score;n=i;}
    }
    while(n>0 && (a.s[n-1]=='N'||a.q[n-1]<43))n--;
    a.s.resize(n);
}
// One writer per encoding worker. The variable-length record holds the
// length, encoded position byte count, mean quality, two-bit DNA and
// delta-coded syncmer offsets. Read pairs stay adjacent in the spool.
struct Temp {
    vector<U> bin[PART];
    vector<B> data;
    void encode(const Raw &read){
        const string &s=read.s;
        int n=s.size(); if(n>65535) throw runtime_error("unexpected short read length");
        size_t p=data.size();
        data.resize(p+5+(n+3)/4,0);
        int quality=0;
        int qlen=min(n,int(read.q.size()));
        for(int i=0;i<qlen;i++)quality+=clamp(int(read.q[i])-33,0,50);
        data[p+4]=qlen?quality*5/qlen:0;
        H L=n;
        memcpy(data.data()+p,&L,2);
        B* d=data.data()+p+5;
        for(int j=0;j<n;j++) d[j/4]|=(nt[(B)s[j]]&3)<<(6-2*(j%4));
        int prev=-1;
        scan(s,[&](int j,U key,int){
            bin[key>>56].push_back(key);
            int step=j-prev; prev=j;
            while(step>=255){data.push_back(255);step-=255;}
            data.push_back(step);
        });
        H count=data.size()-p-5-(n+3)/4;
        memcpy(data.data()+p+2,&count,2);
    }
};
struct Read {
    const B *base,*beg,*end;
    int n;B quality;
    void load(const B*& p){
        H len,num; memcpy(&len,p,2);memcpy(&num,p+2,2);
        n=len; quality=p[4];base=p+5; beg=base+(n+3)/4; p=end=beg+num;
    }
    U get(int i)const{
        U x; memcpy(&x,base+i/4,8);
        return (__builtin_bswap64(x)>>(64-2*K-2*(i&3)))&MASK;
    }
    char at(int i)const{return "ACGT"[(base[i>>2]>>(6-2*(i&3)))&3];}
    string sub(int i,int l)const{
        string a(l,'A'); for(int j=0;j<l;j++) a[j]=at(i+j);return a;
    }
    template<typename F> void each(F func)const{
        int i=-1;
        for(auto p=beg;p!=end;p++){
            i+=*p; if(*p==255) continue;
            U x=get(i),y=revcode(x,K); func(i,hashkey(min(x,y)),x>y);
        }
    }
};
struct Library{
    Spool reads,parts[PART];
    vector<I> chunks;
    U pairs=0,bases=0,merged=0;
    void ingest(vector<Job>& jobs){
        vector<Temp> tmp(threads);
        const int batch=65536;
        vector<Raw> a(batch),b(batch),first(batch),second(batch);
        for(auto &j:jobs){
            if(j.paths.size()!=2) throw runtime_error("expected two Illumina files");
            Fastq r(j.paths[0]),l(j.paths[1]);
            int n=0;
            U libpairs=0,libmerged=0;
            for(;;){
                int nr=0,nl=0;
                U mb=0,mg=0;
                // Fill one pair of buffers while encoding the preceding block.
                #pragma omp parallel reduction(+:mb,mg)
                {
                    int id=omp_get_thread_num(),workers=omp_get_num_threads();
                    if(id==0)while(nr<batch && r.read(first[nr].s,&first[nr].q))++nr;
                    if(id==1 || workers==1)
                        while(nl<batch && l.read(second[nl].s,&second[nl].q))++nl;
                    int reserved=(workers>=5 && n==batch)?2:0;
                    if(id>=reserved){
                        int rank=id-reserved,total=workers-reserved;
                        auto &t=tmp[id];
                        int begin=(U(n)*rank)/total,end=(U(n)*(rank+1))/total;
                        for(int i=begin;i<end;i++){
                            mb+=a[i].s.size()+b[i].s.size();
                            if((libpairs<65536 || libmerged*100>=libpairs) && mergepair(a[i],b[i])) mg++;
                            else {trim(a[i]);trim(b[i]);}
                            t.encode(a[i]); t.encode(b[i]);
                        }
                    }
                }
                if(nr!=nl) throw runtime_error("mates differ in record count");
                #pragma omp parallel for schedule(static)
                for(int i=0;i<PART;i++) for(auto &t:tmp){
                    parts[i].append(t.bin[i].data(),t.bin[i].size()*8,8u<<20);
                    t.bin[i].clear();
                }
                pairs+=n; merged+=mg; bases+=mb;
                libpairs+=n;libmerged+=mg;
                for(auto &t:tmp) if(!t.data.empty()){
                    chunks.push_back(t.data.size());
                    reads.append(t.data.data(),t.data.size(),512u<<20); t.data.clear();
                }
                if(!nr)break;
                n=nr; a.swap(first);b.swap(second);
            }
        }
        logmsg("Illumina %lu pairs, %lu bases, %lu merged",pairs,bases,merged);
    }
    template<class F> void pass(F process, function<void()> flush={}){
        reads.rewind_all();
        vector<vector<B>> data(threads*4);
        for(I k=0;k<chunks.size();k+=data.size()){
            I m=min<size_t>(data.size(),chunks.size()-k);
            for(I j=0;j<m;j++){
                auto &d=data[j];d.resize(chunks[k+j]+8); reads.read(d.data(),chunks[k+j]);
            }
            #pragma omp parallel for schedule(dynamic,1)
            for(I j=0;j<m;j++){
                const B* p=data[j].data(), *end=p+chunks[k+j];
                while(p<end){
                    Read a,b; a.load(p); b.load(p);
                    process(a,b,omp_get_thread_num());
                }
            }
            if(flush)flush();
        }
    }
};
static void sortkeys(vector<U> &a){
    if(a.size()<16384){sort(a.begin(),a.end());return;}
    vector<U> b(a.size());
    for(int s=CB;s<56;s+=10){
        I count[1024]={};
        for(U x:a) ++count[(x>>s)&1023];
        I pos=0;
        for(I& c:count){I old=c;c=pos;pos+=old;}
        for(U x:a) b[count[(x>>s)&1023]++]=x;
        a.swap(b);
    }
}
// Hash-prefix directory into buckets of counted, sorted full keys.
struct Index{
    vector<U> key;
    vector<I> offset;
    int shift=0;
    I lookup(U h)const{
        I b=h>>shift;
        for(I p=offset[b],e=offset[b+1];p<e;p++) if((key[p]&~CM)==h) return p;
        return ~0u;
    }
    I depth(I x)const{return key[x>>1]&CM;}
    U code(I x)const{U v=unkey(key[x>>1]); return (x&1)?revcode(v,K):v;}
    void build(Library& lib){
        vector<vector<U>> groups(PART);
        U total=0;
        #pragma omp parallel for schedule(dynamic) reduction(+:total)
        for(int i=0;i<PART;i++){
            auto &part=lib.parts[i]; part.rewind_all();
            vector<U> a(part.bytes/8);
            part.read(a.data(),part.bytes);
            part.close();
            sortkeys(a);
            auto &out=groups[i];
            for(size_t j=0,k;j<a.size();j=k){
                for(k=j+1;k<a.size()&&a[k]==a[j];k++);
                if(k-j>=2) out.push_back(a[j]|min<U>(k-j,CM));
            }
            out.shrink_to_fit();
            total+=out.size();
        }
        if(total>=1ull<<31) throw runtime_error("too many distinct solid anchors");
        key.reserve(total);
        for(auto &a:groups){key.insert(key.end(),a.begin(),a.end()); release(a);}
        shift=56; while((1ull<<(64-shift))<total/4) --shift;
        offset.resize((1ull<<(64-shift))+1);
        size_t p=0;
        for(I i=0;i<offset.size();i++){
            while(p<key.size() && (key[p]>>shift)<i) ++p;
            offset[i]=p;
        }
        logmsg("%lu solid syncmers",total);
    }
};
struct Link {
    I to;
    H ol;
    H count;
};
inline I dest(U e){return (I)e;}
inline I step(U e){return (e>>32)&255;}
inline I weight(U e){return (e>>40)&65535;}
inline U edge(I to, I delta,I cnt=1){
    return to | (U(delta)<<32) | (U(min(65535u,cnt))<<40);
}
struct More {I from,to,dist;};
// Directed id 2*i is the canonical strand of node i, 2*i+1 its reverse.
// Each x -> y has a twin y^1 -> x^1. Most sides have only one neighbor,
// so store one packed link inline. FLAG refers to the overflow map and
// FREE (assigned after pruning) contains a compact dead-end index.
struct Sparse {
    vector<U> first;
    unordered_map<I,vector<U>> multi;
    static constexpr U FLAG=1ull<<63;
    void add(I x,I y,I d,vector<More> &extra){
        U* p=&first[x]; U v=edge(y,d);
        U a=__atomic_load_n(p,__ATOMIC_RELAXED);
        for(;;){
            if(a && (dest(a)!=y || step(a)!=d)){extra.push_back({x,y,d});return;}
            if(weight(a)==65535) return;
            if(__atomic_compare_exchange_n(p,&a,a?a+(1ull<<40):v,false,__ATOMIC_RELAXED,__ATOMIC_RELAXED))return;
        }
    }
    void build(Library &lib,const Index& idx){
        first.resize(idx.key.size()*2);
        vector<vector<More>> extra(threads);
        lib.pass([&](const Read& a,const Read& b,int tid){
            auto link=[&](const Read &r){
                int last=-100000; I prev=0;
                r.each([&](int pos,U h,bool rev){
                    I id=idx.lookup(h); if(id==~0u) return;
                    I y=(id<<1)|rev;
                    int d=pos-last;
                    if(d<=K && y!=(prev^1)){
                        add(prev,y,d,extra[tid]); add(y^1,prev^1,d,extra[tid]);
                    }
                    last=pos; prev=y;
                });
            };
            link(a); link(b);
        });
        for(auto &chunk:extra){
            for(auto e:chunk){
                auto &v=multi[e.from];
                if(v.empty()) v.push_back(first[e.from]);
                bool found=false;
                for(U &a:v) if(dest(a)==e.to && step(a)==e.dist){
                    if(weight(a)<65535) a+=1ull<<40;
                    found=true;break;
                }
                if(!found) v.push_back(edge(e.to,e.dist));
                first[e.from]=FLAG;
            }
            release(chunk);
        }
        logmsg("%lu branching sides",multi.size());
    }
    template<class F> inline void each(I x,F f)const{
        U a=first[x]; if(!a || (a&FREE))return;
        if(a==FLAG){ for(U e:multi.at(x)) f(e); }
        else f(a);
    }
    inline U unique(I x)const{
        U a=first[x]; if(!a || (a&FREE) || a==FLAG || first[dest(a)^1]==FLAG) return 0;
        return a;
    }
    void erase(I x,I y,I d){
        if(first[x]!=FLAG){if(dest(first[x])==y && step(first[x])==d)first[x]=0; return;}
        auto &v=multi[x];
        for(I k=0;k<v.size();k++) if(dest(v[k])==y && step(v[k])==d){
            v[k]=v.back();v.pop_back();break;
        }
        if(v.size()==1) {first[x]=v[0];multi.erase(x);}
    }
    unordered_map<I,string> spans;
    vector<string> tails;
    static constexpr U FREE=1ull<<62;
    struct Gap { I x,y; string seq; B quality; };
    struct Tail {I x; string s;};
    // A read may span a stretch without any other solid syncmer. Bridge
    // free sides only if both endpoints agree and competing overhangs fit.
    void bridge(Library& lib,const Index& idx){
        vector<vector<Gap>> bucket(threads);
        vector<vector<Tail>> ends(threads);
        I count=0;
        for(auto &a:first) if(!a) a=FREE|count++;
        // A small presence filter saves two index probes for each anchor
        // on reads that cannot extend a dead end.
        vector<U> possible;
        int skip=0;
        if(count*8ull<idx.key.size()){
            skip=46;
            while(skip>32 && (1ull<<(64-skip))<U(count)*128)--skip;
            possible.resize(1ull<<(58-skip));
            for(I x=0;x<first.size();x++)if(first[x]&FREE){
                I bit=idx.key[x>>1]>>skip;
                possible[bit>>6]|=1ull<<(bit&63);
            }
        }
        tails.resize(count);
        vector<B> clips(count,255);
        auto summarize=[&](){
            for(auto &chunk:ends){
                for(auto &t:chunk){
                    auto &s=tails[t.x];
                    int n=min(s.size(),t.s.size());
                    for(int j=0;j<n;j++) if(t.s[j]!=s[j]){
                        clips[t.x]=min<int>(j,clips[t.x]);break;
                    }
                    if(t.s.size()>s.size() || (t.s.size()==s.size() && t.s<s)) s=move(t.s);
                }
                chunk.clear();
            }
        };
        lib.pass([&](const Read &a,const Read &b,int tid){
            auto find=[&](const Read&r){
                if(skip){
                    bool some=false;
                    r.each([&](int,U h,bool){
                        I bit=h>>skip;
                        some|=bool(possible[bit>>6]&(1ull<<(bit&63)));
                    });
                    if(!some)return;
                }
                int last=-1;I prev=0;
                r.each([&](int pos,U h,bool rev){
                    I id=idx.lookup(h); if(id==~0u) return;
                    I y=(id<<1)|rev;
                    int d=pos-last;
                    if(last>=0 && d>K && (prev>>1)!=(y>>1) && (first[prev]&FREE) && (first[y^1]&FREE)){
                        string seq=r.sub(last+K,d-K);
                        if(prev<(y^1)) bucket[tid].push_back({prev,y,move(seq),r.quality});
                        else bucket[tid].push_back({y^1,prev^1,rc(seq),r.quality});
                    }else{
                        if(pos && (first[y^1]&FREE)){
                            int l=min(pos,last<0?190:W+3);
                            ends[tid].push_back({dest(first[y^1]),rc(r.sub(pos-l,l))});
                        }
                        if(last>=0 && (first[prev]&FREE))
                            ends[tid].push_back({dest(first[prev]),r.sub(last+K,min(r.n-last-K,W+3))});
                    }
                    last=pos;prev=y;
                });
                if(last>=0 && last+K<r.n && (first[prev]&FREE))
                    ends[tid].push_back({dest(first[prev]),r.sub(last+K,min(190,r.n-last-K))});
            };
            find(a);find(b);
        },summarize);
        release(ends);
        release(possible);
        vector<I> proposal(count,~0u);
        vector<B> common(count,255);
        auto offer=[&](I x,I y,const string& seq,bool rev){
            I t=dest(first[x]);
            I &p=proposal[t];
            if(p!=~0u && p!=y)p=~1u;
            auto& s=tails[t];
            int n=min<int>(s.size(),K);
            if(n){
                U v=idx.code(y);
                int miss=0,firstdiff=n;
                for(int j=0;j<n;j++){
                    int k=j-int(seq.size());
                    char a=k<0?(rev?comp[(B)seq[seq.size()-j-1]]:seq[j]):"ACGT"[(v>>(2*(K-1-k)))&3];
                    if(a!=s[j]){miss++;firstdiff=min(firstdiff,j);}
                }
                common[t]=min<int>(common[t],firstdiff);
                if(miss>=2 || (miss==1 && int(s.size())>n && n-firstdiff<3)){p=~1u;return;}
            }
            if(p==~0u)p=y;
        };
        for(auto &v:bucket) for(auto &g:v){
            offer(g.x,g.y,g.seq,false);offer(g.y^1,g.x^1,g.seq,true);
        }
        // Multiple sequences for the same gap can survive if the reads
        // disagree inside it. Select by read quality and break ties by sequence.
        vector<Gap*> best(count,nullptr);
        for(auto &v:bucket) for(auto &g:v){
            I a=dest(first[g.x]),b=dest(first[g.y^1]);
            if(proposal[a]!=g.y || proposal[b]!=(g.x^1))continue;
            auto &cur=best[a];
            if(!cur || tie(g.quality,g.seq)>tie(cur->quality,cur->seq))cur=&g;
        }
        for(auto p:best)if(p){
            auto &g=*p;
            first[g.x]=edge(g.y,K+1);
            first[g.y^1]=edge(g.x^1,K+1);
            spans[g.x]=move(g.seq);

        }
        for(I i=0;i<count;i++){
            if(proposal[i]!=~0u && tails[i].size()>common[i]) tails[i].resize(common[i]);
            if(tails[i].size()>clips[i]) tails[i].resize(clips[i]);
        }
        logmsg("spanned %lu gaps, %u open ends",spans.size(),count);
    }
    void prune(const Index &idx){
        vector<More> del;
        for(auto &it:multi){
            I best=0;
            for(auto e:it.second) best=max(best,weight(e));
            for(auto e:it.second){
                I y=dest(e),w=weight(e);
                if((w==1 && best>=6) || (w<=2 && w*6<=best) ||
                   (w<=4 && w*8<=best) || (w<=8 && w*11<=best && idx.depth(y)*3<best))
                    del.push_back({it.first,y,step(e)});
            }
        }
        for(auto e:del){
            erase(e.from,e.to,e.dist);erase(e.to^1,e.from^1,e.dist);
        }
        logmsg("trimmed %lu weak branches",del.size());
    }
};
struct Unit {
    string seq;
    float cov;
    vector<Link> adj[2];
};
// The compact graph stores base overlaps (ol) instead of anchor strides.
struct Graph{
    vector<Unit> unit;
    vector<Link>& adj(I x){return unit[x>>1].adj[x&1];}
    const vector<Link>& adj(I x)const{return unit[x>>1].adj[x&1];}
    int len(I x)const{return unit[x>>1].seq.size();}
    float cov(I x)const{return unit[x>>1].cov;}
    string seq(I x)const{return (x&1)?rc(unit[x>>1].seq):unit[x>>1].seq;}
    inline bool next(I x)const{return adj(x).size()==1 && adj(adj(x)[0].to^1).size()==1;}
    void condense(Sparse& g,const Index& idx){
        // Only branching sides and their twins need boundary-to-unitig
        // translation. Rank in a bit vector replaces a full array of ids.
        vector<U> mask((g.first.size()+63)/64);
        auto mark=[&](I x){mask[x>>6]|=1ull<<(x&63);};
        for(auto &it:g.multi){
            mark(it.first);
            for(auto e:it.second)mark(dest(e)^1);
        }
        vector<I> offsets(mask.size());
        I boundaries=0;
        for(I j=0;j<mask.size();j++){
            offsets[j]=boundaries;
            boundaries+=__builtin_popcountll(mask[j]);
        }
        vector<I> term(boundaries,~0u);
        auto boundary=[&](I x){return mask[x>>6]&(1ull<<(x&63));};
        auto rank=[&](I x){
            U prior=(1ull<<(x&63))-1;
            return offsets[x>>6]+__builtin_popcountll(mask[x>>6]&prior);
        };
        vector<bool> used(idx.key.size());
        unit.reserve((boundaries+g.tails.size()-2*g.spans.size())/2);
        auto walk=[&](I x){
            I y=x;
            string s=unpack(idx.code(x),K); double c=idx.depth(x); int n=1;
            used[y>>1]=1;
            while(U a=g.unique(y)){
                I z=dest(a);
                if(used[z>>1]) break;
                if(step(a)>K){
                    I k=min(y,z^1);
                    auto &t=g.spans.at(k);
                    if(k==y)s+=t;else s+=rc(t);
                    release(t);
                }
                y=z; used[y>>1]=1;
                U h=idx.code(y); int d=min(K,(int)step(a));
                for(int j=d-1;j>=0;j--) s+="ACGT"[(h>>(j*2))&3];
                c+=idx.depth(y);n++;
            }
            if(g.first[x^1]&Sparse::FREE){
                auto &t=g.tails[dest(g.first[x^1])];s=rc(t)+s;release(t);
            }
            if(g.first[y]&Sparse::FREE){
                auto &t=g.tails[dest(g.first[y])];s+=t;release(t);
            }
            I id=unit.size()*2;
            if(boundary(x^1))term[rank(x^1)]=id^1;
            if(boundary(y))term[rank(y)]=id;
            unit.emplace_back();
            unit.back().seq=move(s);
            unit.back().cov=c/n;
        };
        for(I x=0;x<g.first.size();x++){
            if(used[x>>1] || (!boundary(x^1) && !(g.first[x^1]&Sparse::FREE)))continue;
            if((g.first[x]&Sparse::FREE)&&(g.first[x^1]&Sparse::FREE)) {used[x>>1]=1;continue;}
            walk(x);
        }
        for(I i=0;i<used.size();i++) if(!used[i]) walk(i*2);
        for(auto &it:g.multi){
            I x=it.first,src=term[rank(x)];
            for(auto e:it.second){
                I z=dest(e)^1;
                if(g.first[z]==Sparse::FLAG && z<x)continue;
                I dst=term[rank(z)];
                if(src!=~0u && dst!=~0u)connect(src,dst^1,K-step(e),weight(e));
            }
        }
        for(auto &u:unit)for(auto &v:u.adj)if(v.size()>1)
            sort(v.begin(),v.end(),[](auto &a,auto &b){return tie(a.to,a.ol)<tie(b.to,b.ol);});
        logmsg("compacted graph %lu unitigs",unit.size());
    }
    void connect(I x,I y,int ol,H n){
        adj(x).push_back({y,H(ol),n});adj(y^1).push_back({x^1,H(ol),n});
    }
    void remove(I x,I y){
        auto erase=[&](I i,I j){
            auto &a=adj(i);
            a.erase(remove_if(a.begin(),a.end(),[&](const Link& e){return e.to==j;}),a.end());
        };
        erase(x,y);erase(y^1,x^1);
    }
    void compact(){
        Graph result;
        vector<I> terminal(unit.size()*2,~0u);
        vector<B> used(unit.size());
        vector<pair<I,I>> ends;
        auto walk=[&](I x){
            I y=x;
            used[y>>1]=1;
            string s=seq(x);
            double coverage=cov(x)*s.size();
            while(next(y)){
                auto e=adj(y)[0];
                if(used[e.to>>1]) break;
                y=e.to;used[y>>1]=1;
                coverage+=double(cov(y))*(len(y)-e.ol);
                if(y&1)s.append(rc(unit[y>>1].seq),e.ol);
                else s.append(unit[y>>1].seq,e.ol);
            }
            I id=2*result.unit.size();
            terminal[x^1]=id^1; terminal[y]=id;
            result.unit.emplace_back();auto &u=result.unit.back();
            u.cov=coverage/s.size();u.seq=move(s);
            ends.emplace_back(y,x^1);
        };
        for(I x=0;x<unit.size()*2;x++)
            if(!used[x>>1] && len(x)>0 && !next(x^1)) walk(x);
        for(I x=0;x<unit.size()*2;x+=2)
            if(!used[x>>1] && len(x)>0) walk(x);
        for(I j=0;j<ends.size();j++) for(I z:{0u,1u}){
            I x=z?ends[j].second:ends[j].first;
            for(auto e:adj(x)){
                I t=terminal[e.to^1];
                if(t!=~0u) result.adj(2*j+z).push_back({t^1,e.ol,e.count});
            }
        }
        unit.swap(result.unit);
    }
    int scrub(int round){
        vector<B> drop(unit.size());
        vector<pair<I,I>> cuts;
        for(I x=0;x<unit.size()*2;x++){
            auto &v=adj(x);
            if(v.size()<2 || v.size()>200) continue;
            int strongest=0,extent=0;
            for(auto e:v){
                strongest=max<int>(strongest,e.count);
                extent=max(extent,adj(e.to).empty()?len(e.to)-e.ol:100000);
            }
            for(auto e:v){
                I y=e.to;
                if((x>>1)==(y>>1)) continue;
                if(adj(y^1).size()>1){
                    int other=0;
                    for(auto f:adj(y^1)) other=max<int>(other,f.count);
                    if(e.count*3<=min(other,strongest) && e.count<=3) cuts.emplace_back(x,y);
                    continue;
                }
                int l=len(y)-e.ol;
                if(adj(y).empty()){
                    if(l<extent && ((l<45 && e.count<strongest) ||
                        (l<(round?180:110) && (e.count*2<strongest && cov(y)<cov(x)*.6)) ||
                        (l<310 && e.count*4<=strongest && cov(y)<cov(x)*.35)))
                        drop[y>>1]=1;
                }else if(adj(y).size()==1 && l<450){
                    auto b=adj(y)[0];I end=b.to;
                    if((end>>1)==(y>>1)||(end>>1)==(x>>1))continue;
                    for(auto f:v) if(f.to!=y){
                        I z=f.to;
                        bool direct=z==end;
                        if(!direct && (adj(z).size()!=1 || adj(z)[0].to!=end))continue;
                        int d1=l-b.ol,d2=direct?-int(f.ol):len(z)-f.ol-adj(z)[0].ol;
                        if(abs(d1-d2)>min(65,15+int(.15*l)) && e.count*4>f.count) continue;
                        float a1=min(e.count,b.count)+.4f*cov(y);
                        float a2=direct?1.4f*f.count:min(f.count,adj(z)[0].count)+.4f*cov(z);
                        if(a1*2.6f<a2)drop[y>>1]=1;
                    }
                }
            }
        }
        for(auto [x,y]:cuts) remove(x,y);
        int n=cuts.size();
        for(I x=0;x<unit.size();x++) if(drop[x]){
            ++n;
            for(I k:{2*x,2*x+1}) while(!adj(k).empty()) remove(k,adj(k).back().to);
            unit[x].seq.clear();
        }
        if(n)compact();
        return n;
    }
    void clean(){
        for(int i=0;i<5;i++) if(!scrub(i)) break;
        logmsg("clean graph %lu unitigs",unit.size());
    }
    void overlap(){
        constexpr int SEED=17;
        struct Word{U seed; I x;};
        vector<Word> start;
        for(I x=0;x<unit.size()*2;x++) if(len(x)>=90 && adj(x^1).empty()){
            U h=0;auto &s=unit[x>>1].seq;
            for(int j=0;j<SEED;j++) h=(h<<2)|nt[(B)((x&1)?comp[(B)s[s.size()-1-j]]:s[j])];
            start.push_back({h,x});
        }
        if(start.empty())return;
        sort(start.begin(),start.end(),[](const Word&a,const Word&b){return a.seed<b.seed;});
        int shift=2*SEED-8;
        while((1ull<<(2*SEED-shift))<start.size()/3) --shift;
        vector<I> offsets((1ull<<(2*SEED-shift))+1);
        I p=0;
        for(I j=0;j<offsets.size();j++){
            while(p<start.size() && (start[p].seed>>shift)<j) p++;
            offsets[j]=p;
        }
        struct Choice{I to=~0u;H l=0;};
        vector<Choice> choices(unit.size()*2);
        #pragma omp parallel for schedule(dynamic,256)
        for(size_t j=0;j<start.size();j++){
            I x=start[j].x^1;
            auto &s=unit[x>>1].seq;
            auto get=[](const string& a,I z,int i){return (z&1)?comp[(B)a[a.size()-1-i]]:a[i];};
            U h=0;
            int limit=max(1,len(x)-210);
            int minimum=unit.size()>300000?22:18;
            for(int k=limit;k<=len(x)-(minimum-SEED)-1;k++){
                h=((h<<2)|nt[(B)get(s,x,k)])&((1ull<<(SEED*2))-1);
                if(k-limit+1<SEED)continue;
                int l=len(x)-k+SEED-1;
                I id=h>>shift;
                if(offsets[id+1]-offsets[id]>96)continue;
                for(I q=offsets[id];q<offsets[id+1];q++){
                    if(start[q].seed!=h)continue;
                    I y=start[q].x;
                    if((x>>1)==(y>>1)|| l>=len(y)) continue;
                    auto &b=unit[y>>1].seq;
                    int diff=0;
                    for(int m=SEED;m<l;m++)if(get(s,x,len(x)-l+m)!=get(b,y,m)){
                        if(++diff>l/55) break;
                    }
                    if(diff>l/55)continue;
                    if(choices[x].l==l)choices[x].to=~0u;
                    else choices[x]={y,H(l)};
                }
                if(choices[x].l) break;
            }
        }
        I joins=0;
        for(auto a:start){
            I x=a.x^1,y=choices[x].to;
            if(y==~0u || x>=(y^1) || choices[y^1].to!=(x^1) || choices[y^1].l!=choices[x].l)continue;
            connect(x,y,choices[x].l,1);joins++;
        }
        if(joins) compact();
        logmsg("%u dovetail joins",joins);
    }
#include "threading.hpp"
};
void assemble(vector<Job>& jobs, Output& out){
    Library lib; lib.ingest(jobs);
    Graph g;
    {
        Index idx;idx.build(lib);
        Sparse sparse;sparse.build(lib,idx);
        sparse.prune(idx);
        sparse.bridge(lib,idx);
        g.condense(sparse,idx);
    }
    g.clean();g.overlap();
    g.resolve(lib);
    for(auto &u:g.unit) out.write(u.seq);
}
}
