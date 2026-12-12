// Unit-cost wavefront extension from a shared interior seed. Re-start in
// blocks so sparse errors cost little and memory does not grow quadratically.
struct Extension {
    static constexpr int D=100,DIM=D*2+5;
    int16_t reach[D+1][DIM];
    char op[D+1][DIM];
    static inline int exact(const char *a,const char *b,int l){
        int p=0;
        while(p+8<=l){
            U x,y;memcpy(&x,a+p,8);memcpy(&y,b+p,8);
            U d=x^y;
            if(d)return p+__builtin_ctzll(d)/8;
            p+=8;
        }
        while(p<l && a[p]==b[p])p++;
        return p;
    }
    int extend(const char *s,int n,const char *t,int m,bool ont,vector<char>& trace,int &used,int &other){
        constexpr int mid=D+2;
        int errors=0;
        used=other=0;
        while(n>0 && m>0){
            int N=min(n,ont?205:480),M=min(m,N+D);
            int a=exact(s,t,min(N,M)),b=a;
            reach[0][mid]=a;
            if(a==N || b==M){
                trace.insert(trace.end(),a,'M');
            }else{
                int kbest=0,dist=0;
                int cutoff=ont?D:60;
                for(int d=1;d<=cutoff;d++){
                    auto prev=reach[d-1]+mid, row=reach[d]+mid;
                    prev[-d-1]=prev[-d]=prev[d]=prev[d+1]=-2000;
                    int best=-1;
                    for(int k=-d;k<=d;k++){
                        int i=prev[k]+1;char o='M';
                        if(i<prev[k-1]+1){i=prev[k-1]+1;o='D';}
                        if(i<prev[k+1]){i=prev[k+1];o='I';}
                        int j=i-k;
                        if(i<0 || j<0 || i>N || j>M){row[k]=-2000;continue;}
                        i+=exact(s+i,t+j,min(N-i,M-j));
                        j=i-k;
                        row[k]=i;op[d][mid+k]=o;
                        if((i==N||j==M) && i+j>best){
                            best=i+j;a=i;b=j;kbest=k;dist=d;
                        }
                    }
                    if(best>=0)break;
                }
                if(!dist)break;
                int k=kbest;
                auto initial=trace.size();
                for(int d=dist;d>0;d--){
                    char o=op[d][mid+k];
                    int prev=k+(o=='I')-(o=='D');
                    int z=reach[d][mid+k]-reach[d-1][mid+prev]-(o!='I');
                    trace.insert(trace.end(),z,'M');trace.push_back(o);
                    k=prev;
                }
                trace.insert(trace.end(),reach[0][mid],'M');
                reverse(trace.begin()+initial,trace.end());
                errors+=dist;
            }
            n-=a;m-=b;s+=a;t+=b;used+=a;other+=b;
        }
        return errors;
    }
};
struct Voter {
    struct Column {H count[5]={};};
    struct Insert {int pos;U allele;};
    Extension wf;
    vector<Column> votes;
    vector<Insert> ins;
    vector<char> trace;
    string back1,back2;
    bool locate(const string &s,const string &t,int &i,int &j,int radius,bool ont){
        // Look for an exact short word near the predicted diagonal.
        int n=s.size(),m=t.size(),w=ont?10:15;
        if(i>=w/2 && j>=w/2 && i+w<=n && j+w<=m &&
            !memcmp(s.data()+i-w/2,t.data()+j-w/2,w))return true;
        int best=0,x=0,y=0;
        for(int d=0;d<=min(170,n);d+=w){
            for(int sign:{-1,1}){
                int a=i+d*sign-w/2;
                if(a<0 || a+w>n)continue;
                int lo=max(0,j+d*sign-w/2-radius),hi=min(m,j+d*sign+w/2+radius);
                if(hi-lo<w)continue;
                string_view region(t.data()+lo,hi-lo),word(s.data()+a,w);
                int p=region.find(word);
                if(p<0)continue;
                int b=lo+p;
                int score=w+Extension::exact(s.data()+a+w,t.data()+b+w,min({n-a-w,m-b-w,65}));
                for(int k=1;k<=min({a,b,50})&&s[a-k]==t[b-k];k++)score++;
                if(score>best){best=score;x=a+w/2;y=b+w/2;}
                if(best>=28)break;
            }
            if(best>=28)break;
        }
        if(!best)return false;
        i=x;j=y;return true;
    }
    void add(const string &s,const string &t,int a,int b,bool ont){
        int n=s.size(),m=t.size();
        trace.clear();
        int xl,yl,xr,yr;
        back1.assign(s.rend()-a,s.rend());back2.assign(t.rend()-b,t.rend());
        int edits=wf.extend(back1.data(),a,back2.data(),b,ont,trace,xl,yl);
        reverse(trace.begin(),trace.end());
        edits+=wf.extend(s.data()+a,n-a,t.data()+b,m-b,ont,trace,xr,yr);
        if(edits>(xl+xr)*(ont?.31:.078)+4 || xl+xr<30)return;
        int i=a-xl,j=b-yl;
        // Normalize homopolymer indels to the same end of the run.
        for(int h=0;h<(int)trace.size();h++){
            char op=trace[h];
            if(op!='M'){
                int p=h;
                while(p && trace[p-1]=='M' && j>h-p && i>h-p &&
                    s[i-1-(h-p)]==t[j-1-(h-p)] &&
                    (op=='I'?t[j-(h-p)]==t[j-1-(h-p)]:s[i-(h-p)]==s[i-1-(h-p)])){
                    swap(trace[p-1],trace[p]);--p;
                }
            }
            i+=op!='I';j+=op!='D';
        }
        i=a-xl;j=b-yl;
        for(I h=0;h<trace.size();){
            char o=trace[h++];
            if(o=='I'){
                U allele=4+nt[(B)t[j++]];
                while(h<trace.size()&&trace[h]=='I'){
                    ++h;allele=(allele<<2)|nt[(B)t[j++]];
                }
                if(i>0 && i<n && allele>=4)ins.push_back({i,allele});
            }else if(o=='D')votes[i++].count[4]++;
            else votes[i++].count[nt[(B)t[j++]]]++;
        }
    }
    string polish(const Layout &l,const Part &p){
        auto &r=l.r;
        I x=p.x;int n=r.len(x);
        int left=max(0,p.a-65),right=min(n,p.b+65);
        string s=r.slice(x,left,right);
        votes.clear();votes.resize(s.size());ins.clear();
        vector<Arc> near;
        l.ov.each(x,[&](Arc e){
            int d=e.a-e.b;
            if(d>=right-42 || d+r.len(e.y)<=left+42 || !l.reliable(x,e) || l.skip[e.y>>1]==2)return;
            near.push_back(e);
        });
        if(near.empty()) return s.substr(p.a-left,p.b-p.a);
        if(near.size()>80){
            nth_element(near.begin(),near.begin()+80,near.end(),[&](Arc e,Arc f){
                auto priority=[&](Arc a){
                    int d=a.a-a.b;
                    return min(p.b,d+r.len(a.y))-max(p.a,d)+min(300,int(a.score));
                };
                return make_pair(priority(e),e.y)>make_pair(priority(f),f.y);
            });
            near.resize(80);
        }
        for(auto e:near){
            int d=e.a-e.b,m=r.len(e.y);
            int extra=r.ont?(100+n/60):(28+n/320);
            int start=max(0,left-d-extra),end=min(m,right-d+extra);
            if(end<=start+30)continue;
            string t=r.slice(e.y,start,end);
            int pos=e.a;
            int lo=max(left,d),hi=min(right,d+m);
            if(pos<lo+14 || pos>=hi-14)pos=(lo+hi)/2;
            int i=pos-left,j=pos-d-start;
            if(!locate(s,t,i,j,extra,r.ont)) continue;
            add(s,t,i,j,r.ont);
        }
        sort(ins.begin(),ins.end(),[](auto &a,auto &b){return tie(a.pos,a.allele)<tie(b.pos,b.allele);});
        string result;result.reserve(s.size());
        I k=0;
        for(int i=p.a-left;i<p.b-left;i++){
            I base=nt[(B)s[i]];
            auto &v=votes[i].count;
            ++v[base];
            I best=base,total=0;
            for(I b=0;b<5;b++){
                if(v[b]>v[best])best=b;
                total+=v[b];
            }
            while(k<ins.size() && ins[k].pos<i)k++;
            U topAllele=0;
            I top=0,runner=0;
            while(k<ins.size() && ins[k].pos==i){
                U allele=ins[k].allele;I a=k;
                do{k++;}while(k<ins.size() && ins[k].pos==i && ins[k].allele==allele);
                if(k-a>top){runner=top;top=k-a;topAllele=allele;}
                else runner=max(runner,k-a);
            }
            if(top>runner && top>=2 && (top*2>total || (r.ont && top*5>=total*2)))
                result+=unpack(topAllele,(63-__builtin_clzll(topAllele))/2);
            if(r.ont && v[4]>=2 && 5*v[4]>=total*2)best=4;
            else if(best==4 && 2*v[best]<=total)best=base;
            if(best!=4)result+="ACGT"[best];
        }
        return result;
    }
};
void emit(const Layout& l,Output& out){
    vector<Voter> vote(threads);
    for(size_t j=0;j<l.paths.size();){
        vector<Part> group;
        size_t start=j;
        U size=0;
        while(j<l.paths.size() && size<(1ull<<25)){
            for(auto p:l.paths[j]){group.push_back(p);size+=p.b-p.a;}
            ++j;
        }
        vector<string> pieces(group.size());
        #pragma omp parallel for schedule(dynamic,4)
        for(I i=0;i<group.size();i++)
            pieces[i]=vote[omp_get_thread_num()].polish(l,group[i]);
        size_t k=0;
        for(size_t i=start;i<j;i++){
            string contig;
            for(size_t q=0;q<l.paths[i].size();q++)contig+=pieces[k++];
            out.write(contig);
        }
    }
}
