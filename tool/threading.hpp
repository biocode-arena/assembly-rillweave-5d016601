// Methods of the compact short-read graph. Thread reads and inward-facing
// pairs back onto sequence near each end before choosing routes through repeats.
    struct Position {U h; I x,pos;};
    struct Loc {I x; int offset;};
    // For one-read links, distance is the observed gap. For a pair it is
    // the part of the insert accounted for by the two aligned flanks.
    struct Evidence {U ends; int distance; bool pair;};
    struct EvidenceIndex {
        vector<Evidence> votes;
        int median=380,sd=70,low=200,high=620;
        static U key(I x,I z){return (U(min(x,z))<<32)|max(x,z);}
        template<typename F> void get(I x,I z,F f)const{
            U k=key(x,z);
            auto it=lower_bound(votes.begin(),votes.end(),k,[](const Evidence& a,U k){return a.ends<k;});
            for(;it!=votes.end() && it->ends==k;it++) f(*it);
        }
    };
    void evidence(Library &lib,EvidenceIndex &idx){
        vector<Position> points;
        for(I i=0;i<unit.size();i++){
            auto &s=unit[i].seq;
            if(s.size()<38)continue;
            int end=s.size()-K,prev=-100;
            scan(s,[&](int p,U h,bool rev){
                if(min(p,end-p)>780) return;
                if(p-prev<14 && p+14<end) return;
                prev=p;
                points.push_back({h,2*i+rev,I(p)});
            });
        }
        if(points.empty())return;
        sort(points.begin(),points.end(),[](auto&a,auto&b){return a.h<b.h;});
        I kept=0;
        for(I j=0,k;j<points.size();j=k){
            for(k=j+1;k<points.size() && points[j].h==points[k].h;k++);
            if(j+1==k)points[kept++]=points[j];
        }
        points.resize(kept);
        int shift=56;
        while((1ull<<(64-shift))<points.size()/3)shift--;
        vector<I> offsets((1ull<<(64-shift))+1);
        I p=0;
        for(I i=0;i<offsets.size();i++){
            while(p<points.size() && (points[p].h>>shift)<i)p++;
            offsets[i]=p;
        }
        vector<vector<Evidence>> all(threads);
        vector<vector<int>> ins(threads,vector<int>(3000));
        lib.pass([&](const Read& a,const Read& b,int tid){
            Loc hit[2][32];int n[2]={};
            auto map=[&](const Read& r,int t){
                r.each([&](int pos,U h,bool rev){
                    I bin=h>>shift;
                    for(I j=offsets[bin];j<offsets[bin+1];j++){
                        if(points[j].h!=h)continue;
                        I x=points[j].x^I(rev);
                        int off=((x&1)?len(x)-K-int(points[j].pos):int(points[j].pos))-pos;
                        if(n[t]==32)return;
                        for(int k=0;k<n[t];k++)if(hit[t][k].x==x)return;
                        hit[t][n[t]++]={x,off};
                    }
                });
                for(int j=0;j<n[t];j++){
                    auto h=hit[t][j];
                    if(adj(h.x).empty())continue;
                    for(int k=j+1;k<n[t];k++){
                        auto g=hit[t][k];
                        if(adj(g.x^1).empty() || (h.x>>1)==(g.x>>1)) continue;
                        int gap=h.offset-g.offset-len(h.x);
                        if(gap>=-K) all[tid].push_back({idx.key(h.x,g.x^1),gap,false});
                    }
                }
            };
            map(a,0);map(b,1);
            if(!n[0]||!n[1])return;
            for(int i=0;i<n[0];i++)for(int j=0;j<n[1];j++){
                auto h=hit[0][i],g=hit[1][j];
                if(h.x==(g.x^1)){
                    int span=len(h.x)-h.offset-g.offset;
                    if(span>=100 && span<3000 && len(h.x)>1200) ++ins[tid][span];
                }else if((h.x>>1)!=(g.x>>1)){
                    int used=len(h.x)+len(g.x)-h.offset-g.offset;
                    if(used<2100) all[tid].push_back({idx.key(h.x,g.x),used,true});
                }
            }
        });
        release(points);release(offsets);
        for(int i=1;i<threads;i++) for(I j=0;j<ins[i].size();j++)ins[0][j]+=ins[i][j];
        U count=accumulate(ins[0].begin(),ins[0].end(),0ull);
        auto quant=[&](double q){int j=0;U k=0;while(j<2999 && (k+=ins[0][j])<count*q)j++;return j;};
        if(count>50){idx.median=quant(.5);idx.sd=clamp((quant(.84)-quant(.16))/2,12,250);idx.low=quant(.005);idx.high=quant(.995);}
        U total=0;
        for(auto &v:all)total+=v.size();
        idx.votes.reserve(total);
        for(auto &v:all){idx.votes.insert(idx.votes.end(),v.begin(),v.end());release(v);}
        sort(idx.votes.begin(),idx.votes.end(),[](auto&a,auto&b){return tie(a.ends,a.pair,a.distance)<tie(b.ends,b.pair,b.distance);});
        logmsg("read links %lu, fragment median %d, spread %d (%lu observations)",total,idx.median,idx.sd,count);
    }
    struct Route {
        I to=~0u;
        int gap=0;
        float score=0,second=0;
        vector<Link> path;
    };
    Route explore(I x,int threshold,const EvidenceIndex &idx,const vector<B> &locked){
        int budget=260;
        Route result;
        vector<Link> path;
        int distance_limit=min(1900,max(250,idx.median+3*idx.sd-68));
        auto visit=[&](auto&&self,I p,int end)->void{
            if(path.size()>22 || --budget<0 || adj(p).size()>24) return;
            for(auto e:adj(p)){
                I y=e.to;
                if((y>>1)==(x>>1))continue;
                int gap=end-e.ol;
                if(gap>distance_limit)continue;
                int visits=0;
                for(auto a:path) if(a.to==y)visits++;
                if(visits>=3)continue;
                path.push_back(e);
                if((len(y)<threshold && !locked[y>>1]) || (locked[y>>1]&9)){
                    if(!adj(y).empty()) self(self,y,gap+len(y));
                }else if(!(locked[y>>1]&((y&1)?2:4))){
                    int spans=0,pairs=0,bad=0,wrong=0;
                    float quality=0;
                    idx.get(x,y^1,[&](const Evidence &v){
                        if(!v.pair){
                            if(abs(gap-v.distance)<=3)spans++;else wrong++;
                        }else{
                            int size=v.distance+gap;
                            int d=abs(size-idx.median);
                            if(size<idx.low-10 || size>idx.high+12)bad++;
                            if(d<=4*idx.sd){pairs++;quality+=1.f/(1.f+.14f*d*d/(idx.sd*idx.sd));}
                        }
                    });
                    float support=2*spans+quality;
                    if(spans<wrong || (bad>=2 && bad*4>pairs && !spans))support*=.08f;
                    if((spans || pairs>=2) && support>=1.05f){
                        // Score internal alternatives by their own links to both flanks.
                        float factor=1.f;
                        if(path.size()>1){
                            int pos=0,known=0;
                            double trust=0;
                            for(int i=0;i+1<(int)path.size();i++){
                                I mid=path[i].to;
                                pos-=path[i].ol;
                                if(len(mid)>=38){
                                    int link=0;
                                    auto vote=[&](I p,I q,int g){
                                        idx.get(p,q,[&](const Evidence &v){
                                            if(v.pair){
                                                if(v.distance+g>=idx.low-10 && v.distance+g<=idx.high+12)link++;
                                            }else if(abs(g-v.distance)<=3) link+=2;
                                        });
                                    };
                                    vote(x,mid^1,pos);
                                    vote(mid,y^1,gap-pos-len(mid));
                                    trust+=min(1.f,link/max(1.f,.60f*support));
                                    known++;
                                }
                                pos+=len(mid);
                            }
                            if(known)factor=.18f+.82f*pow(trust/known,2);
                        }
                        support*=factor;
                        if(support>result.score){
                            result.second=result.score;result.score=support;
                            result.path=path;result.gap=gap;result.to=y;
                        }else result.second=max(result.second,support);
                    }
                }
                path.pop_back();
                if(budget<0)return;
            }
        };
        visit(visit,x,0);
        if(budget<0 || result.second*2.35f>result.score ||
           (result.score<2.1f && min(cov(x),result.to==~0u?0.f:cov(result.to))>13)) result.to=~0u;
        return result;
    }
    int close_pairs(const EvidenceIndex &idx, vector<B>& locked){
        // Try short end overlaps only when inward-facing fragments support
        // the proposed placement. Never manufacture a gap sequence.
        struct Offer {I target=~0u;H length=0;float score=0,next=0;};
        vector<Offer> best(unit.size()*2);
        auto eligible=[&](I x){
            return !(locked[x>>1]&((x&1)?5:3)) && adj(x).empty() && len(x)>=110;
        };
        auto propose=[&](I x,I z,H l,float score){
            auto &a=best[x];
            if(score>a.score)a={z,l,score,a.score};
            else a.next=max(a.next,score);
        };
        for(U i=0,j;i<idx.votes.size();i=j){
            auto key=idx.votes[i].ends;
            for(j=i+1;j<idx.votes.size() && idx.votes[j].ends==key;j++);
            I x=key>>32,z=I(key);
            if(!eligible(x)||!eligible(z))continue;
            int n=0,max_size=0;
            for(U h=i;h<j;h++) if(idx.votes[h].pair){
                n++;max_size=max(max_size,idx.votes[h].distance);
            }
            if(!n || max_size+12<idx.low)continue;
            int found=-1,err=0;
            int limit=min({len(x)-25,len(z)-25,200,max_size-idx.low+16});
            auto at=[&](I id,int pos){
                auto &s=unit[id>>1].seq;
                return (id&1)?comp[(B)s[s.size()-pos-1]]:s[pos];
            };
            for(int l=limit;l>=(n>=3?7:n==2?10:14);l--){
                int dif=0;
                for(int k=0;k<l;k++)if(at(x,len(x)-l+k)!=at(z^1,k) && ++dif>l/24)break;
                if(dif<=l/24){found=l;err=dif;break;}
            }
            if(found<0)continue;
            int agree=0;
            for(U h=i;h<j;h++)if(idx.votes[h].pair){
                int expected=idx.votes[h].distance-found;
                if(idx.low-10<=expected && expected<=idx.high+15)agree++;
            }
            if(!agree || 2*agree<n || (found<14 && agree<2))continue;
            float score=agree+.05f*(found-err*9);
            propose(x,z,found,score);propose(z,x,found,score);
        }
        int n=0;
        for(I x=0;x<best.size();x++){
            auto a=best[x];I z=a.target;
            if(z==~0u || x>=z || a.next*2>a.score || best[z].target!=x || best[z].next*2>a.score)continue;
            connect(x,z^1,a.length,1);++n;
        }
        logmsg("paired overlaps %d",n);return n;
    }
    void resolve(Library& lib){
        EvidenceIndex idx;
        evidence(lib,idx);
        // Bits 1 and 2 reserve the forward and reverse exits. Bit 0 marks
        // consumed interior nodes. Bit 3 limits a repeat to interior use.
        vector<B> locked(unit.size());
        // A repeat with several supported predecessors and successors
        // cannot be an independent placement anchor.
        auto branching=[&](I x){
            int side=0;
            for(auto e:adj(x))if(e.count>=2 || !adj(e.to).empty() || len(e.to)>155)side++;
            return side>=2;
        };
        for(I i=0;i<unit.size();i++)
            if(branching(i*2) && branching(i*2+1))locked[i]=8;
        vector<pair<I,Route>> joins;
        int limit=min(1600,max(310,idx.median+3*idx.sd));
        for(int threshold:{limit,225,110,52}){
            vector<I> ends;
            for(I x=0;x<unit.size()*2;x++){
                if(len(x)<threshold || (locked[x>>1]&8) || (locked[x>>1]&((x&1)?5:3)) || adj(x).empty())continue;
                ends.push_back(x);
            }
            vector<Route> candidates(ends.size());
            #pragma omp parallel for schedule(dynamic,128)
            for(I i=0;i<ends.size();i++)
                candidates[i]=explore(ends[i],threshold,idx,locked);
            for(I i=0;i<ends.size();i++){
                I x=ends[i],y=candidates[i].to;
                if(y==~0u || x>=(y^1))continue;
                auto it=lower_bound(ends.begin(),ends.end(),y^1);
                if(it==ends.end()||*it!=(y^1)) continue;
                auto &r=candidates[it-ends.begin()];
                auto &s=candidates[i];
                if(r.to!=(x^1) || s.gap!=r.gap || s.path.size()!=r.path.size()) continue;
                bool same=true;
                for(I k=0;k+1<s.path.size();k++)
                    if(s.path[k].to!=(r.path[s.path.size()-2-k].to^1))same=false;
                if(!same)continue;
                auto conflicted=[&](I x,I y,int count){
                    for(auto e:adj(x)){
                        if(e.to==y || (adj(e.to).empty() && len(e.to)-e.ol<106))continue;
                        if(e.count*2>=count && (e.count>=2 || count<=1) && cov(x)>cov(y)*1.2)return true;
                    }
                    return false;
                };
                if(conflicted(x,s.path.front().to,s.path.front().count) ||
                    conflicted(y^1,s.path.size()<2?x^1:s.path[s.path.size()-2].to^1,s.path.back().count))continue;
                locked[x>>1]|=(x&1)?4:2;locked[y>>1]|=(y&1)?2:4;
                for(I k=0;k+1<s.path.size();k++)locked[s.path[k].to>>1]|=1;
                joins.emplace_back(x,move(s));
            }
        }
        vector<B> unavailable=locked;
        for(I i=0;i<unit.size();i++){
            auto &u=unit[i];
            if(!u.adj[0].empty())unavailable[i]|=2;
            if(!u.adj[1].empty())unavailable[i]|=4;
            u.adj[0].clear();u.adj[1].clear();
        }
        int rescued=close_pairs(idx,unavailable);
        for(auto &j:joins){
            I x=j.first,y=j.second.to;
            for(I z:{x,y^1})while(!adj(z).empty())remove(z,adj(z).back().to);
            int gap=j.second.gap;
            if(gap>0){
                string t;
                auto &v=j.second.path;
                for(I i=0;i+1<v.size();i++)t.append(seq(v[i].to),v[i].ol);
                t.resize(gap);
                auto &s=unit[x>>1].seq;
                if(x&1)s=rc(t)+s;else s+=t;
            }
            connect(x,y,max(0,-gap),1);
        }
        for(I i=0;i<unit.size();i++) if(locked[i]&1){
            for(I x:{2*i,2*i+1})while(!adj(x).empty())remove(x,adj(x).back().to);
            unit[i].seq.clear();
        }
        if(rescued || !joins.empty())compact();
        logmsg("%lu paths threaded through graph",joins.size());
    }
