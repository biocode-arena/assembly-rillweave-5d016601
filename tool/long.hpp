#pragma once
namespace longreads {
struct Seq {
    const B *data;
    int n;
    B quality;
    char at(int j) const{return "ACGT"[(data[j/4]>>(6-2*(j%4)))&3];}
    string decode(bool rev,int a,int b) const {
        string s(b-a,'A');
        if(!rev) for(int i=a;i<b;i++)s[i-a]=at(i);
        else for(int i=a;i<b;i++)s[i-a]=comp[(B)at(n-1-i)];
        return s;
    }
};
struct Reads {
    bool ont;
    vector<Seq> seq;
    vector<unique_ptr<B[]>> blocks;
    static constexpr int BLOCK=1<<23;
    int tail=BLOCK;
    U bases=0; double qsum=0;
    int size()const{return seq.size();}
    int len(I x)const{return seq[x>>1].n;}
    string slice(I x,int a,int b)const{return seq[x>>1].decode(x&1,a,b);}
    void append(const char* s,int n,int quality){
        if(tail+(n+3)/4>BLOCK){
            tail=0;blocks.emplace_back(new B[BLOCK]);
        }
        B *d=blocks.back().get()+tail;
        for(int k=0;k<n;k+=4){
            I b=0;
            for(int j=k;j<k+4;j++)b=(b<<2)|(j<n?(nt[(B)s[j]]&3):0);
            d[k/4]=b;
        }
        tail+=(n+3)/4;
        seq.push_back({d,n,B(quality)});
        bases+=n;qsum+=quality*double(n);
    }
    void read(const vector<string>& paths,bool isont){
        ont=isont;
        for(auto &p:paths){
            Fastq f(p);string s,q;
            while(f.read(s,&q)){
                int n=s.size();
                if(n<500)continue;
                long quality=0;
                for(char c:q)quality+=max(0,int(c)-33);
                quality/=max<int>(1,q.size());
                if(n>125000){
                    for(int i=0;i<n;){
                        int end=min(i+115000,n);
                        append(s.data()+i,end-i,quality);
                        if(end==n)break;
                        i=end-8000;
                    }
                }else append(s.data(),n,quality);
            }
        }
        logmsg("loaded %d %s reads, %lu bases, average quality %.1f",size(),ont?"ONT":"HiFi",bases,qsum/max<U>(1,bases));
    }
};
// A minimizer is keyed by a 32-bit fingerprint of its canonical sequence.
// Collisions between unrelated seeds are rejected by collinear chaining.
struct Seeds {
    static constexpr int BP=10,NB=1<<BP,TB=32-BP,LB=64-TB,PB=17;
    static constexpr U locmask=(1ull<<LB)-1;
    static constexpr I posmask=(1u<<PB)-1;
    int k,w,ibits,cap;
    bool hp;
    struct Bin{vector<U> v;vector<I> start;};
    vector<Bin> bin;
    void configure(const Reads& r){
        hp=r.ont;
        double qual=r.qsum/max<U>(1,r.bases);
        k=hp?(qual<16?17:19):23;
        w=hp?(qual<16?17:25):69;
        if(r.bases>12000000000ull) w=max<int>(w,r.bases/650000000ull);
        w=min(240,w);
        ibits=8;
        while(ibits<17 && ((1ull<<(ibits+BP))*8)<r.bases*2/(w+1))++ibits;
        bin.resize(NB);
        cap=hp?350:220;
        if(r.size()>=1<<(LB-PB-1))throw runtime_error("too many long reads");
        logmsg("minimizers k=%d w=%d compressed=%d",k,w,hp);
    }
    template<class F> inline void sample(const Seq& r,F emit)const{
        I h[256],loc[256],centers[32];
        I prev=5;int j=-1,low=-1,last=-1;
        U code=0,rev=0,mask=(1ull<<(2*k))-1;
        for(int p=0;p<r.n;p++){
            I b=(r.data[p/4]>>(6-2*(p%4)))&3;
            if(hp && prev==b)continue;
            prev=b;++j;centers[j&31]=p;
            code=((code<<2)|b)&mask;rev=(rev>>2)|(U(3-b)<<(2*k-2));
            if(j+1<k)continue;
            I z=mix(min(code,rev))>>32;
            h[j&255]=z;
            int center=(code>rev) ? centers[(j-k/2+1)&31]-1 : centers[(j-k/2)&31];
            loc[j&255]=2*center+(code>rev);
            if(low<0 || z<=h[low&255])low=j;
            else if(low<=j-w){
                low=j;
                for(int i=j-1;i>j-w;i--)if(h[i&255]<h[low&255])low=i;
            }
            if(j+2>=k+w && low!=last){
                emit(h[low&255],loc[low&255]);last=low;
            }
        }
    }
    void build(const Reads& r,vector<B>& excluded){
        configure(r);
        using Buffer=array<vector<U>,NB>;
        vector<Buffer> buffers(threads);
        // Use a deterministic fraction of the fingerprints as depth probes.
        // Very deep libraries otherwise lose most of their true seeds to
        // the high-frequency filter and generate isolated duplicate reads.
        int batch=clamp<int>(96000000ull/max<U>(1,r.bases/max(1,r.size())),500,100000);
        vector<vector<I>> probe(batch);
        vector<B> depth(1u<<26,0);
        int omitted=0;
        excluded.assign(r.size(),0);
        for(int b=0;b<r.size();b+=batch){
            int end=min(r.size(),b+batch);
            #pragma omp parallel for schedule(static)
            for(int i=b;i<end;i++){
                auto &t=buffers[omp_get_thread_num()];
                sample(r.seq[i],[&](I h,I pos){
                    t[h>>TB].push_back((U(h)<<LB)|(U(i)<<(PB+1))|pos);
                    if(!(h&7))probe[i-b].push_back((h>>3)&((1u<<26)-1));
                });
            }
            int saturated=0;
            for(int i=b;i<end;i++){
                auto &v=probe[i-b];
                int high=0;
                for(I h:v)high+=depth[h]>=(hp?40:52);
                if(high>=9 && high*100>=int(v.size())*(hp?40:60)){
                    excluded[i]=1;++saturated;
                }else{
                    for(I h:v)if(depth[h]<250)depth[h]++;
                }
                v.clear();
            }
            omitted+=saturated;
            #pragma omp parallel for
            for(int j=0;j<NB;j++){
                auto &v=bin[j].v;
                for(auto &t:buffers){
                    if(!saturated)v.insert(v.end(),t[j].begin(),t[j].end());
                    else for(auto seed:t[j])if(!excluded[(seed&locmask)>>(PB+1)])v.push_back(seed);
                    t[j].clear();
                }
            }
        }
        release(buffers);release(depth);release(probe);
        if(omitted)logmsg("omitted %d high-depth reads",omitted);
        U total=0,kept=0;
        #pragma omp parallel for schedule(dynamic,2) reduction(+:total,kept)
        for(int i=0;i<NB;i++){
            auto &v=bin[i].v;total+=v.size();
            sort(v.begin(),v.end());
            I p=0;
            for(I j=0,q;j<v.size();j=q){
                for(q=j+1;q<v.size() && v[j]>>LB==v[q]>>LB;q++);
                if(q-j<2 || q-j>(I)cap)continue;
                for(I t=j;t<q;t++)v[p++]=v[t];
            }
            kept+=p;v.resize(p);
            if(v.size()<v.capacity()*.78)v.shrink_to_fit();
            auto &s=bin[i].start;
            s.resize((1<<ibits)+1);p=0;
            for(I j=0;j<s.size();j++){
                while(p<v.size() && (v[p]>>(64-ibits))<j)++p;
                s[j]=p;
            }
        }
        logmsg("retained %lu of %lu long-read minimizers",kept,total);
    }
    template<class F> void lookup(I h,F hit)const{
        auto &b=bin[h>>TB];
        I j=(h&((1u<<TB)-1))>>(TB-ibits);
        U start=U(h)<<LB;
        for(I i=b.start[j];i<b.start[j+1];i++){
            U v=b.v[i];
            if(v<start)continue;
            if((v^start)>locmask)break;
            hit(v&locmask);
        }
    }
};
struct Hit { I y;int a,b; };
struct Match { I x,y;int a,b; H score,span; };
// Center coordinates of the shared seed in the two directed reads.
struct Arc {I y;int a,b;H score,span;};
struct Overlaps {
    const Reads& r;
    vector<U> start;
    vector<Arc> edges;
    vector<B> excluded;
    Overlaps(const Reads& r):r(r){}
    struct Scratch{
        vector<Hit> hits,sortbuf;
        vector<Match> accepted;
        vector<I> count;
        void order(int n){
            const int bits=10;
            if(hits.size()<160){
                sort(hits.begin(),hits.end(),[](auto a,auto b){return tie(a.y,a.a)<tie(b.y,b.a);});
                return;
            }
            sortbuf.resize(hits.size());
            for(int s=0;(n>>s);s+=bits){
                I counts[1<<bits]={};
                for(auto &h:hits)counts[(h.y>>s)&1023]++;
                I p=0;for(I &c:counts){I q=c;c=p;p+=q;}
                for(auto &h:hits)sortbuf[counts[(h.y>>s)&1023]++]=h;
                hits.swap(sortbuf);
            }
        }
    };
    void chain(I x,Hit* h,int m,const Seeds& seeds,vector<Match>& out){
        I y=h[0].y;
        int l=r.len(x),t=r.len(y);
        bool ont=r.ont;
        // Mask opposite repeat copies using a dense band of diagonals.
        int dmin=h[0].a-h[0].b,dmax=dmin;
        for(int i=1;i<m;i++){
            int d=h[i].a-h[i].b;
            dmin=min(dmin,d);dmax=max(dmax,d);
        }
        int radius=ont?80+min(l,t)/44:18+min(l,t)/300;
        int diagonal=(dmin+dmax)/2;
        if(dmax-dmin>radius){
            vector<int> diag(m);
            for(int i=0;i<m;i++)diag[i]=h[i].a-h[i].b;
            sort(diag.begin(),diag.end());
            int opt=0;
            for(int i=0,j=0;i<m;i++){
                while(diag[i]-diag[j]>radius)j++;
                if(i-j+1>opt){opt=i-j+1;diagonal=diag[(i+j)/2];}
            }
        }
        int longest=0,maxgap=0;
        for(int i=0;i<m;i++){
            int d=h[i].a-h[i].b;
            if(abs(d-diagonal)>radius)continue;
            if(longest){
                auto &p=h[longest-1];
                if(p.a==h[i].a){
                    if(abs(p.a-p.b-diagonal)>abs(d-diagonal) &&
                       (longest<2 || h[longest-2].b<h[i].b))p=h[i];
                    continue;
                }
                if(p.b>=h[i].b)continue;
            }
            h[longest++]=h[i];
        }
        if(longest<4)return;
        auto left=h[0],right=h[longest-1];
        int d0=min(left.a,left.b),d1=min(l-1-right.a,t-1-right.b);
        int span=min(right.a-left.a,right.b-left.b);
        int len=span+d0+d1+1;
        int cutoff=min(ont?1250:720,min(l,t)*2/3);
        if(len<max(410,cutoff) || span<len*(ont?.47:.57))return;
        int slack=ont?min(1100,len/3+80):min(540,len/4+50);
        if(max(d0,d1)>slack)return;
        int center=0,mid=(left.a+right.a)/2;
        for(int i=1;i<longest;i++){
            maxgap=max(maxgap,h[i].a-h[i-1].a);
            if(abs(h[i].a-mid)<abs(h[center].a-mid))center=i;
        }
        float score=longest*(seeds.w+1)*.5f/len;
        if(score<(ont?(seeds.k<=17?.022:.045):.26))return;
        if(maxgap>(ont?max(1700,len/3):max(750,len/5)))return;
        auto c=h[center];
        out.push_back({x,y,c.a,c.b,H(min(65535,int(1000*score))),H(min(65535,span/2))});
    }
    void find(){
        vector<Scratch> worker(threads);
        {
            Seeds seeds;
            seeds.build(r,excluded);
            #pragma omp parallel for schedule(dynamic,32)
            for(int i=0;i<r.size();i++){
                if(excluded[i])continue;
                auto &s=worker[omp_get_thread_num()];
                s.hits.clear();
                seeds.sample(r.seq[i],[&](I h,I p){
                    if(s.hits.size()>400000)return;
                    seeds.lookup(h,[&](U z){
                        I j=z>>(Seeds::PB+1);
                        if(j<=I(i))return;
                        I rev=(p^z)&1;
                        int b=(z>>1)&Seeds::posmask;
                        if(rev)b=r.seq[j].n-1-b;
                        s.hits.push_back({j*2+rev,int(p>>1),b});
                    });
                });
                s.order(r.size()*2);
                auto &v=s.hits;
                for(I j=0,q;j<v.size();j=q){
                    for(q=j+1;q<v.size() && v[j].y==v[q].y;q++);
                    if(q-j>=4)chain(i*2,v.data()+j,q-j,seeds,s.accepted);
                }
            }
        }
        start.assign(r.size()+1,0);
        for(auto &s:worker)for(auto &a:s.accepted){
            start[(a.x>>1)+1]++;start[(a.y>>1)+1]++;
        }
        partial_sum(start.begin(),start.end(),start.begin());
        edges.resize(start.back());
        vector<U> cursor=start;
        for(auto &s:worker){
            for(auto &a:s.accepted){
                edges[cursor[a.x>>1]++]={a.y,a.a,a.b,a.score,a.span};
                if(a.y&1) edges[cursor[a.y>>1]++]={a.x^1,r.len(a.y)-1-a.b,r.len(a.x)-1-a.a,a.score,a.span};
                else edges[cursor[a.y>>1]++]={a.x,a.b,a.a,a.score,a.span};
            }
            release(s.accepted);
        }
        logmsg("overlaps %lu",edges.size()/2);
    }
    template<class F> void each(I x,F fn) const{
        for(U i=start[x>>1];i<start[(x>>1)+1];i++){
            auto e=edges[i];
            if(x&1){e.a=r.len(x)-1-e.a;e.b=r.len(e.y)-1-e.b;e.y^=1;}
            fn(e);
        }
    }
};
#include "layout.hpp"
#include "polish.hpp"
void assemble(const vector<string>& paths,bool ont,Output& out){
    Reads r;r.read(paths,ont);
    if(!r.size())return;
    Overlaps ov(r);ov.find();
    Layout layout(ov);
    layout.build();
    emit(layout,out);
}
}
