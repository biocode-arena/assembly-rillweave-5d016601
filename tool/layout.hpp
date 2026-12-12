struct Part {I x; int a,b;};
struct Layout {
    const Overlaps &ov;
    const Reads &r;
    vector<vector<Part>> paths;
    vector<B> skip;
    vector<H> typical;
    vector<vector<Arc>> adj;
    Layout(const Overlaps& o):ov(o),r(ov.r){}
    int fuzz(int n)const {return r.ont?max(145,n/100):max(55,n/500);}
    bool reliable(I x,const Arc& e)const{
        int standard=min(typical[x>>1],typical[e.y>>1]);
        return r.ont ? e.score>=min(standard*.60,510.):e.score>=min(standard*.64,640.);
    }
    int overlap(I x,const Arc& e)const{return r.len(x)-e.a+e.b;}
    void classify(){
        skip.resize(r.size());typical.resize(r.size());
        #pragma omp parallel for schedule(dynamic,256)
        for(int i=0;i<r.size();i++){
            vector<H> scores;
            ov.each(2*i,[&](Arc e){if(e.span>700)scores.push_back(e.score);});
            if(scores.empty())continue;
            auto mid=scores.begin()+scores.size()/2;
            nth_element(scores.begin(),mid,scores.end());
            typical[i]=*mid;
        }
        U contained=0,broken=0;
        #pragma omp parallel for schedule(dynamic,256) reduction(+:contained,broken)
        for(int i=0;i<r.size();i++){
            if(ov.excluded[i]){skip[i]=1;continue;}
            I x=2*i;int n=r.len(x);
            int left=0,right=n,lc=0,rc=0;
            ov.each(x,[&](Arc e){
                if(!reliable(x,e))return;
                int m=r.len(e.y),d=e.a-e.b;
                if(d<=fuzz(n) && m+d>=n-fuzz(n) &&
                    (m>n || (m==n && (e.y>>1)<I(i))))skip[i]=1;
                if(d<0){lc++;left=max(left,d+m);}
                if(d>0){rc++;right=min(right,d);}
            });
            if(!skip[i] && lc>=5 && rc>=5 && right-left>max(650,n/10)){
                skip[i]=2;broken++;
            }
            contained+=skip[i]==1;
        }
        logmsg("contained %lu discontinuous %lu",contained,broken);
    }
    void reduce(){
        adj.resize(r.size()*2);
        #pragma omp parallel for schedule(dynamic,128)
        for(I x=0;x<adj.size();x++){
            if(skip[x>>1])continue;
            auto &v=adj[x];
            ov.each(x,[&](Arc e){
                if(skip[e.y>>1] || !reliable(x,e))return;
                int d=e.a-e.b;
                if(d>0 && d+r.len(e.y)>r.len(x)) v.push_back(e);
            });
            sort(v.begin(),v.end(),[](Arc a,Arc b){return make_pair(a.a-a.b,a.y)<make_pair(b.a-b.b,b.y);});
        }
        // A direct edge is redundant if a two-edge route places the same
        // oriented read at almost the same coordinate.
        vector<vector<Arc>> reduced(adj.size());
        #pragma omp parallel for schedule(dynamic,128)
        for(I x=0;x<adj.size();x++){
            auto &v=adj[x];
            if(v.empty())continue;
            vector<B> redundant(v.size());
            for(I j=0;j+1<v.size();j++){
                if(redundant[j] && v.size()>65)continue;
                auto b=v[j];
                int start=b.a-b.b;
                for(auto e:adj[b.y]){
                    int d=start+e.a-e.b;
                    int delta=r.ont?max(250,d/18):max(75,d/100);
                    if(d>r.len(x)+delta)break;
                    for(I k=j+1;k<v.size();k++)if(v[k].y==e.y && abs(v[k].a-v[k].b-d)<delta)redundant[k]=1;
                }
            }
            for(I j=0;j<v.size();j++) if(!redundant[j])reduced[x].push_back(v[j]);
        }
        adj.swap(reduced);
    }
    // Require the chosen extension to dominate other non-transitive edges.
    void choose(){
        vector<I> preferred(adj.size(),~0u);
        #pragma omp parallel for schedule(dynamic,512)
        for(I x=0;x<adj.size();x++){
            auto &v=adj[x];
            if(v.empty())continue;
            auto a=v[0];
            int l=overlap(x,a);
            bool ok=true;
            for(I j=1;j<v.size();j++){
                auto b=v[j];
                int m=overlap(x,b);
                if((m>.70*l && l-m<3000) || a.score<.65*b.score){ok=false;break;}
            }
            if(ok) preferred[x]=a.y;
        }
        U links=0;
        for(I x=0;x<adj.size();x++){
            auto &v=adj[x];I y=preferred[x];
            if(y==~0u || preferred[y^1]!=(x^1)) v.clear();
            else{v.resize(1);++links;}
        }
        logmsg("%lu mutual layout edges",links/2);
    }
    void extract(){
        vector<B> used(r.size());
        auto walk=[&](I x){
            vector<Part> path;
            int left=0;
            while(!used[x>>1]){
                used[x>>1]=1;
                if(adj[x].empty()){path.push_back({x,left,r.len(x)});break;}
                auto e=adj[x][0];
                if(used[e.y>>1]){
                    if(path.size() && e.y==path[0].x && e.b<path[0].b && left<e.a){
                        path[0].a=e.b;path.push_back({x,left,e.a});
                    }else path.push_back({x,left,r.len(x)});
                    break;
                }
                if(e.a<=left){
                    path.push_back({x,left,r.len(x)});paths.push_back(move(path));path.clear();left=0;
                }else{
                    path.push_back({x,left,e.a});
                    left=e.b;
                }
                x=e.y;
            }
            if(!path.empty()) paths.push_back(move(path));
        };
        for(I x=0;x<adj.size();x++)if(!skip[x>>1] && !used[x>>1] && adj[x^1].empty())walk(x);
        for(I x=0;x<adj.size();x+=2)if(!skip[x>>1] && !used[x>>1])walk(x);
        release(adj);
        logmsg("long-read paths %lu",paths.size());
    }
    void build(){classify();reduce();choose();extract();}
};
