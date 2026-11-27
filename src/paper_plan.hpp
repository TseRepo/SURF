#pragma once
#include "multisam.hpp"
#include <cmath>
#include <map>
namespace study {
enum class ReuseMode { ParentOnly, Ancestor };
struct Plan {
    std::vector<int> parent,pick,role,path_of,version,owner;
    std::vector<std::vector<int>> child,paths;
    std::vector<uint64_t> weight,skip,anchor,inside;
    double alpha=0.3;
    ReuseMode reuse_mode=ReuseMode::Ancestor;
    size_t active_nodes=0,owner_contexts=0,max_filter_hops=0,ancestor_filter_states=0;
    size_t breakpoint_events_created=0,breakpoint_peak_live=0,breakpoint_migrations=0,max_active_depth=0;
    void compute(const std::vector<int>&par,const std::vector<uint64_t>&w,double a,
                 ReuseMode mode=ReuseMode::Ancestor){
        if(mode==ReuseMode::ParentOnly)compute_parent_only(par,w,a);
        else if(mode==ReuseMode::Ancestor)compute_ancestor(par,w,a);
        else throw std::invalid_argument("invalid reuse mode");
    }
    void compute_parent_only(const std::vector<int>&par,const std::vector<uint64_t>&w,double a){
        initialize(par,w,a,ReuseMode::ParentOnly);size_t n=w.size();
        if(n==0||w[0]==0)return;
        std::vector<int> order{0};for(size_t i=0;i<order.size();++i)for(int v:child[order[i]])order.push_back(v);
        for(size_t i=order.size();i;){int u=order[--i];uint64_t sum=0,best=0;
            for(int v:child[u]){skip[u]+=anchor[v];uint64_t mu=anchor[v];
                if(double(w[v])>=a*double(w[u]))mu=std::min(mu,skip[v]);
                sum+=mu;uint64_t saving=mu-inside[v];
                if(pick[u]<0||saving>best){pick[u]=v;best=saving;}}
            inside[u]=sum-best;anchor[u]=w[u]+inside[u];
        }
        struct Task{int u,r,path;};std::vector<Task>todo{{0,1,-1}};
        while(!todo.empty()){Task t=todo.back();todo.pop_back();int u=t.u;role[u]=t.r;
            if(t.r==1){t.path=int(paths.size());paths.push_back({});}
            path_of[u]=t.path;owner[u]=t.r==0?parent[u]:u;
            if(t.r!=0)paths[t.path].push_back(u);
            for(int v:child[u]){
                if(t.r==0)todo.push_back({v,1,-1});
                else if(v==pick[u])todo.push_back({v,2,t.path});
                else if(double(w[v])>=a*double(w[u])&&skip[v]<anchor[v])todo.push_back({v,0,t.path});
                else todo.push_back({v,1,-1});
            }
        }
        for(size_t p=0;p<paths.size();++p){auto&seq=paths[p];
            for(size_t j=0;j<seq.size();++j)version[seq[j]]=int(seq.size()-1-j);
        }
        for(int u:order)if(role[u]==0)version[u]=version[owner[u]];
        collect_filter_stats(order);
    }
    void compute_ancestor(const std::vector<int>&par,const std::vector<uint64_t>&w,double a){
        initialize(par,w,a,ReuseMode::Ancestor);
        if(w.empty()||w[0]==0)return;
        std::vector<BreakpointRow>rows;rows.reserve(active_nodes);rows.emplace_back();rows[0].node=0;
        for(size_t i=0;i<rows.size();++i){
            int u=rows[i].node;rows[i].begin=rows.size();
            for(int v:child[u]){
                BreakpointRow r;r.node=v;r.depth=rows[i].depth+1;
                max_active_depth=std::max(max_active_depth,size_t(r.depth));rows.push_back(std::move(r));
            }
            rows[i].end=rows.size();
        }
        size_t live_events=0;
        for(size_t at=rows.size();at;){
            size_t i=--at;BreakpointRow&r=rows[i];int u=r.node;
            double threshold=a*double(w[u]);uint64_t sum=0,best=0;
            size_t heavy=rows.size();r.subtree_size=1;
            for(size_t j=r.begin;j<r.end;++j){
                BreakpointRow&v=rows[j];r.subtree_size+=v.subtree_size;
                while(!v.events.empty()&&double(v.events.begin()->first)<threshold){
                    auto it=v.events.begin();v.base=add_cost(v.base,it->second);
                    v.future-=it->second;v.events.erase(it);--live_events;
                }
                uint64_t mu=v.base;require(mu>=inside[v.node],"negative path saving");
                sum=add_cost(sum,mu);uint64_t saving=mu-inside[v.node];
                if(saving>best){best=saving;pick[u]=v.node;}
                if(heavy==rows.size()||v.subtree_size>rows[heavy].subtree_size)heavy=j;
                r.future=add_cost(r.future,v.future);
            }
            inside[u]=sum-best;anchor[u]=add_cost(w[u],inside[u]);skip[u]=sum;r.base=sum;
            require(anchor[u]>sum,"ancestor step function must have a positive final jump");
            if(heavy!=rows.size())r.events=std::move(rows[heavy].events);
            for(size_t j=r.begin;j<r.end;++j)if(j!=heavy){
                auto&source=rows[j].events;
                while(!source.empty()){
                    auto it=source.begin(),where=r.events.lower_bound(it->first);
                    if(where!=r.events.end()&&where->first==it->first){
                        where->second=add_cost(where->second,it->second);source.erase(it);--live_events;
                    }else{
                        auto node=source.extract(it);r.events.insert(where,std::move(node));
                    }
                    ++breakpoint_migrations;
                }
            }
            require(r.events.empty()||r.events.rbegin()->first<=w[u],"breakpoint exceeds subtree weight");
            uint64_t cap=anchor[u]-r.base;
            while(r.future>cap){
                auto it=std::prev(r.events.end());uint64_t excess=r.future-cap;
                if(it->second<=excess){r.future-=it->second;r.events.erase(it);--live_events;}
                else{it->second-=excess;r.future-=excess;}
            }
            if(r.future<cap){
                uint64_t delta=cap-r.future;auto it=r.events.find(w[u]);
                if(it==r.events.end()){
                    r.events.emplace(w[u],delta);++breakpoint_events_created;++live_events;
                    breakpoint_peak_live=std::max(breakpoint_peak_live,live_events);
                }else it->second=add_cost(it->second,delta);
                r.future=cap;
            }
            require(!r.events.empty()&&add_cost(r.base,r.future)==anchor[u],"invalid ancestor step function");
            r.boundary=r.events.rbegin()->first;
        }
        struct Task{size_t row;int r,path,serving;};std::vector<Task>todo{{0,1,-1,-1}};
        while(!todo.empty()){
            Task t=todo.back();todo.pop_back();const BreakpointRow&r=rows[t.row];int u=r.node;role[u]=t.r;
            if(t.r==0){
                require(t.serving>=0,"missing filtering owner");owner[u]=rows[size_t(t.serving)].node;
                path_of[u]=path_of[owner[u]];
            }else{
                owner[u]=u;if(t.r==1){t.path=int(paths.size());paths.push_back({});}
                path_of[u]=t.path;paths[size_t(t.path)].push_back(u);
            }
            int serving=t.r==0?t.serving:int(t.row);double threshold=a*double(w[rows[size_t(serving)].node]);
            for(size_t j=r.begin;j<r.end;++j){
                int v=rows[j].node;
                if(t.r!=0&&v==pick[u])todo.push_back({j,2,t.path,-1});
                else if(threshold<=double(rows[j].boundary))todo.push_back({j,0,path_of[u],serving});
                else todo.push_back({j,1,-1,-1});
            }
        }
        finish_versions();std::vector<int>order;order.reserve(rows.size());
        for(const BreakpointRow&r:rows){int u=r.node;order.push_back(u);if(role[u]==0)version[u]=version[owner[u]];}
        collect_filter_stats(order);
    }

    void compute_ancestor_reference(const std::vector<int>&par,const std::vector<uint64_t>&w,double a){
        initialize(par,w,a,ReuseMode::Ancestor);
        if(w.empty()||w[0]==0)return;
        std::vector<ContextRow> rows(1);rows[0].node=0;
        for(size_t i=0;i<rows.size();++i){
            int u=rows[i].node;rows[i].begin=rows.size();
            for(int v:child[u]){
                ContextRow row;row.node=v;row.parent=int(i);row.depth=rows[i].depth+1;
                rows.push_back(std::move(row));
            }
            rows[i].end=rows.size();
        }
        for(size_t at=rows.size();at;){
            size_t i=--at;ContextRow&row=rows[i];int u=row.node;
            row.first_depth=row.depth;
            for(int j=row.parent;j>=0&&eligible(w[u],w[rows[j].node],a);j=rows[j].parent)
                row.first_depth=rows[j].depth;
            row.omit.assign(size_t(row.depth-row.first_depth),0);
            owner_contexts+=row.omit.size();
            for(int d=row.first_depth;d<row.depth;++d){
                uint64_t total=0;
                for(size_t j=row.begin;j<row.end;++j){
                    int v=rows[j].node;
                    total=add_cost(total,std::min(anchor[v],omit_cost(rows[j],d)));
                }
                row.omit[size_t(d-row.first_depth)]=total;
            }
            uint64_t sum=0,best=0;
            for(size_t j=row.begin;j<row.end;++j){
                int v=rows[j].node;
                uint64_t mu=std::min(anchor[v],omit_cost(rows[j],row.depth));
                require(mu>=inside[v],"negative path saving");
                sum=add_cost(sum,mu);uint64_t saving=mu-inside[v];
                if(saving>best){pick[u]=v;best=saving;}
            }
            inside[u]=sum-best;anchor[u]=add_cost(w[u],inside[u]);
            skip[u]=row.parent<0?0:omit_cost(row,row.depth-1);
        }
        struct Task{size_t row;int r,path,serving;};
        std::vector<Task>todo{{0,1,-1,-1}};
        while(!todo.empty()){
            Task t=todo.back();todo.pop_back();const ContextRow&r=rows[t.row];int u=r.node;
            role[u]=t.r;
            if(t.r==0){
                require(t.serving>=0,"missing filtering owner");
                owner[u]=rows[size_t(t.serving)].node;path_of[u]=path_of[owner[u]];
            }else{
                owner[u]=u;
                if(t.r==1){t.path=int(paths.size());paths.push_back({});}
                path_of[u]=t.path;paths[size_t(t.path)].push_back(u);
            }
            int serving=t.r==0?t.serving:int(t.row),d=rows[size_t(serving)].depth;
            for(size_t j=r.begin;j<r.end;++j){
                int v=rows[j].node;
                if(t.r!=0&&v==pick[u])todo.push_back({j,2,t.path,-1});
                else if(omit_cost(rows[j],d)<anchor[v])todo.push_back({j,0,path_of[u],serving});
                else todo.push_back({j,1,-1,-1});
            }
        }
        finish_versions();std::vector<int> order;order.reserve(rows.size());
        for(const ContextRow&r:rows){int u=r.node;order.push_back(u);if(role[u]==0)version[u]=version[owner[u]];}
        collect_filter_stats(order);
    }
    int depth(int u)const{int d=0;while(u>0){u=parent[u];++d;}return d;}
    void from_sam(const MultiSAM&sam,size_t threshold,double a,ReuseMode mode=ReuseMode::Ancestor){
        std::vector<int>p;std::vector<uint64_t>w;
        for(const auto&s:sam.st){p.push_back(s.link);w.push_back(s.ids.size()>threshold?s.ids.size():0);}
        compute(p,w,a,mode);
    }
    void uncompressed(const MultiSAM&sam){
        std::vector<int>p;std::vector<uint64_t>w;
        for(const auto&s:sam.st){p.push_back(s.link);w.push_back(s.ids.size());}
        initialize(p,w,0.3,ReuseMode::ParentOnly);size_t n=w.size();
        uint64_t total=0;
        for(size_t u=0;u<n;++u){
            parent[u]=sam.st[u].link;weight[u]=sam.st[u].ids.size();
            if(!weight[u])continue;
            role[u]=1;owner[u]=int(u);path_of[u]=int(paths.size());version[u]=0;
            paths.push_back({int(u)});anchor[u]=weight[u];total=add_cost(total,weight[u]);
        }
        if(n)anchor[0]=total;
        if(n&&weight[0]){
            std::vector<int>order{0};
            for(size_t i=0;i<order.size();++i)for(int v:child[size_t(order[i])])order.push_back(v);
            collect_filter_stats(order);
        }
    }
    uint64_t cost()const{return anchor.empty()?0:anchor[0];}

    void validate()const{
        validate_input(parent,weight,alpha);size_t n=weight.size();
        require(pick.size()==n&&role.size()==n&&path_of.size()==n&&version.size()==n&&
                owner.size()==n&&child.size()==n&&skip.size()==n&&anchor.size()==n&&inside.size()==n,
                "invalid planner array sizes");
        require(reuse_mode==ReuseMode::ParentOnly||reuse_mode==ReuseMode::Ancestor,"invalid reuse mode");
        std::vector<unsigned char>seen(n,0);
        for(size_t u=0;u<n;++u)for(int v:child[u]){
            require(v>0&&size_t(v)<n&&weight[size_t(v)]&&parent[size_t(v)]==int(u),"invalid active child");
            require(!seen[size_t(v)],"duplicate active child");seen[size_t(v)]=1;
        }
        for(size_t u=1;u<n;++u)require(bool(seen[u])==bool(weight[u]),"missing active child");
        std::fill(seen.begin(),seen.end(),0);uint64_t objective=0;
        for(size_t pi=0;pi<paths.size();++pi){
            const std::vector<int>&seq=paths[pi];require(!seq.empty(),"empty planner path");
            for(size_t j=0;j<seq.size();++j){
                int u=seq[j];require(u>=0&&size_t(u)<n&&weight[size_t(u)],"invalid path state");
                require(!seen[size_t(u)],"state appears in multiple paths");seen[size_t(u)]=1;
                require(role[size_t(u)]==(j?2:1),"invalid path role");
                require(path_of[size_t(u)]==int(pi)&&version[size_t(u)]==int(seq.size()-1-j),"invalid path version");
                if(j)require(parent[size_t(u)]==seq[j-1],"path compression crossed a skipped state");
            }
            objective=add_cost(objective,weight[size_t(seq.front())]);
        }
        for(size_t u=0;u<n;++u){
            if(!weight[u]){
                require(role[u]==3&&owner[u]==-1&&path_of[u]==-1&&version[u]==-1&&!seen[u],"invalid SCAN role");
            }else if(role[u]==1||role[u]==2){
                require(seen[u]&&owner[u]==int(u),"invalid retained owner");
            }else{
                require(role[u]==0&&!seen[u]&&u>0,"invalid active role");
                int p=parent[u],o=owner[u];
                require(o>=0&&size_t(o)<n&&(role[size_t(o)]==1||role[size_t(o)]==2),"owner has no logical index");
                int nearest=role[size_t(p)]==0?owner[size_t(p)]:p;
                require(o==nearest,"FILTER does not use nearest retained ancestor");
                require(reuse_mode!=ReuseMode::ParentOnly||o==p,"parent-only plan skipped multiple ancestors");
                require(eligible(weight[u],weight[size_t(o)],alpha),"FILTER/owner selectivity violates alpha");
                require(path_of[u]==path_of[size_t(o)]&&version[u]==version[size_t(o)],"FILTER refers to wrong logical version");
            }
        }
        require(objective==cost(),"planner objective differs from path-anchor replicas");
    }

private:
    struct BreakpointRow {
        int node=0,depth=0;
        size_t begin=0,end=0,subtree_size=1;
        uint64_t base=0,future=0,boundary=0;
        std::map<uint64_t,uint64_t> events;
    };
    struct ContextRow {
        int node=0,parent=-1,depth=0,first_depth=0;
        size_t begin=0,end=0;
        std::vector<uint64_t> omit;
    };
    static void require(bool ok,const char*message){if(!ok)throw std::invalid_argument(message);}
    static bool eligible(uint64_t target,uint64_t serving,double a){return double(target)>=a*double(serving);}
    static uint64_t add_cost(uint64_t x,uint64_t y){
        if(y>std::numeric_limits<uint64_t>::max()-x)throw std::overflow_error("planner cost overflow");
        return x+y;
    }
    static uint64_t omit_cost(const ContextRow&r,int owner_depth){
        if(owner_depth<r.first_depth||owner_depth>=r.depth)return std::numeric_limits<uint64_t>::max();
        return r.omit[size_t(owner_depth-r.first_depth)];
    }
    static void validate_input(const std::vector<int>&par,const std::vector<uint64_t>&w,double a){
        size_t n=w.size();require(par.size()==n&&n<=size_t(std::numeric_limits<int>::max()),"invalid planner input size");
        require(std::isfinite(a)&&a>=0.0&&a<=1.0,"alpha must be in [0,1]");
        if(!n)return;
        require(par[0]==-1,"planner root must be state zero");
        for(size_t u=1;u<n;++u){
            require(par[u]>=0&&size_t(par[u])<n&&par[u]!=int(u),"invalid planner parent");
            require(w[u]<=w[size_t(par[u])],"planner weights must decrease down the tree");
        }
        std::vector<unsigned char>color(n,0);color[0]=2;
        for(size_t u=1;u<n;++u){
            int v=int(u);
            while(!color[size_t(v)]){color[size_t(v)]=1;v=par[size_t(v)];}
            require(color[size_t(v)]==2,"cycle in planner parent tree");
            v=int(u);while(color[size_t(v)]==1){color[size_t(v)]=2;v=par[size_t(v)];}
        }
    }
    void initialize(const std::vector<int>&par,const std::vector<uint64_t>&w,double a,ReuseMode mode){
        validate_input(par,w,a);parent=par;weight=w;alpha=a;reuse_mode=mode;size_t n=w.size();
        child.assign(n,{});pick.assign(n,-1);role.assign(n,3);path_of.assign(n,-1);
        version.assign(n,-1);owner.assign(n,-1);paths.clear();
        skip.assign(n,0);anchor.assign(n,0);inside.assign(n,0);
        active_nodes=owner_contexts=max_filter_hops=ancestor_filter_states=0;
        breakpoint_events_created=breakpoint_peak_live=breakpoint_migrations=max_active_depth=0;
        for(size_t u=0;u<n;++u)if(w[u]){
            ++active_nodes;if(u)child[size_t(par[u])].push_back(int(u));
        }
    }
    void finish_versions(){
        for(size_t p=0;p<paths.size();++p){const auto&seq=paths[p];
            for(size_t j=0;j<seq.size();++j)version[size_t(seq[j])]=int(seq.size()-1-j);
        }
    }
    void collect_filter_stats(const std::vector<int>&order){
        std::vector<size_t>hops(order.size(),0),depths(order.size(),0);
        std::map<int,size_t>position;
        for(size_t i=0;i<order.size();++i){
            int u=order[i];position.emplace(u,i);
            if(u)depths[i]=depths[position.at(parent[size_t(u)])]+1;
            max_active_depth=std::max(max_active_depth,depths[i]);
            if(role[size_t(u)]!=0)continue;
            int p=parent[size_t(u)];hops[i]=1;
            if(role[size_t(p)]==0)hops[i]+=hops[position.at(p)];
            max_filter_hops=std::max(max_filter_hops,hops[i]);
            if(owner[size_t(u)]!=p)++ancestor_filter_states;
        }
    }
};
}
