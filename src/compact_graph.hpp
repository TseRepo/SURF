#pragma once
#include "binary.hpp"
#include "hnswlib/hnswlib.h"
#include <memory>
#include <cstdlib>
#include <mutex>

namespace surfopt {
inline bool use_dirty_history(size_t versions,bool force_full=false){
    if(force_full)return false;
    const char* mode=std::getenv("SURF_HISTORY_MODE");
    if(mode){std::string m=mode;if(m=="dirty")return true;if(m=="full")return false;if(m!="auto")throw std::runtime_error("SURF_HISTORY_MODE must be auto, full or dirty");}
    return versions>8;
}


class CompactGraph {
public:
    struct Snapshot { uint32_t entry=0,n=0; int32_t level=-1; };
    struct Metrics { uint64_t distances=0,edge_tests=0,invisible=0; };
    const Matrix* data;
    std::unique_ptr<hnswlib::L2Space> space;
    hnswlib::DISTFUNC<float> distance;
    void* distance_param;
    std::vector<Id> labels;
    std::vector<uint32_t> node_offset,list_offset;
    std::vector<uint16_t> live_count;
    std::vector<uint32_t> links32;
    std::vector<uint64_t> links64;
    std::vector<Snapshot> snaps;
    uint32_t id_bits=1,edge_width=4;
    mutable std::vector<uint32_t> visited;
    mutable uint32_t stamp=0;
    explicit CompactGraph(const Matrix&a):data(&a),space(new hnswlib::L2Space(a.d)) {
        distance=space->get_dist_func();distance_param=space->get_dist_func_param();
    }
    uint64_t record(uint32_t at)const {return edge_width==4?links32[at]:links64[at];}
    uint32_t target(uint64_t r)const {return uint32_t(r&((uint64_t(1)<<id_bits)-1));}
    float dist(const float*q,Id u)const {return distance(q,data->row(labels[u]),distance_param);}
    size_t edges()const {return edge_width==4?links32.size():links64.size();}
    size_t final_edges()const {uint64_t n=0;for(uint16_t x:live_count)n+=x;return n;}
    size_t retired_edges()const {return edges()-final_edges();}
    size_t layers()const {return live_count.size();}
    size_t adjacency_bytes()const{return node_offset.size()*4+list_offset.size()*4+live_count.size()*2+edges()*edge_width;}
    size_t byte_size()const{return 16+6*8+labels.size()*4+adjacency_bytes()+4+snaps.size()*12;}
    size_t workspace_bytes()const{return visited.capacity()*4;}
    size_t resident_payload_bytes()const{return labels.capacity()*4+node_offset.capacity()*4+list_offset.capacity()*4+live_count.capacity()*2+links32.capacity()*4+links64.capacity()*8+snaps.capacity()*sizeof(Snapshot);}

    template<class Fn> inline void each_neighbor(Id u,int level,uint32_t ver,Fn fn)const {
        if(u>=snaps[ver].n||level<0||node_offset[u]+uint32_t(level)>=node_offset[u+1])return;
        uint32_t li=node_offset[u]+level,begin=list_offset[li],mid=begin+live_count[li],end=list_offset[li+1];
        // No history or birth checks are needed for the final version.
        if(ver+1==snaps.size()) { for(uint32_t i=begin;i<mid;++i)fn(uint32_t(record(i)),true);return; }
        uint32_t i=begin,j=mid,n=snaps[ver].n;
        while(i<mid||j<end){
            if(j==end||(i<mid&&uint32_t(record(i))<target(record(j)))){
                uint32_t to=uint32_t(record(i++));fn(to,to<n);
            }else{uint64_t r=record(j++);uint32_t to=target(r);fn(to,to<n&&ver<uint32_t(r>>id_bits));}
        }
    }
    std::vector<Id> neighbors(Id u,int lev,uint32_t ver)const {
        if(ver>=snaps.size())throw std::runtime_error("invalid graph version");
        std::vector<Id> out;each_neighbor(u,lev,ver,[&](Id to,bool visible){if(visible)out.push_back(to);});return out;
    }
    std::vector<Hit> search(const float*q,size_t k,size_t ef,uint32_t ver,Metrics*metrics=nullptr)const {
        if(ver>=snaps.size())throw std::runtime_error("invalid graph version");
        if(!k||!snaps[ver].n)return {};
        Metrics m;Id entry=snaps[ver].entry;float best=dist(q,entry);++m.distances;
        for(int lev=snaps[ver].level;lev>0;--lev){bool changed=true;while(changed){changed=false;
            each_neighbor(entry,lev,ver,[&](Id v,bool visible){++m.edge_tests;if(!visible){++m.invisible;return;}float dd=dist(q,v);++m.distances;if(dd<best){best=dd;entry=v;changed=true;}});
        }}
        if(visited.size()!=labels.size())visited.assign(labels.size(),0);
        if(++stamp==0){std::fill(visited.begin(),visited.end(),0);stamp=1;}
        ef=std::max(k,ef);using Local=std::pair<float,Id>;
        std::priority_queue<Local,std::vector<Local>,std::greater<Local>> todo;
        std::priority_queue<Local> pool;todo.push({best,entry});pool.push({best,entry});visited[entry]=stamp;
        while(!todo.empty()){Local cur=todo.top();if(pool.size()>=ef&&cur.first>pool.top().first)break;todo.pop();
            each_neighbor(cur.second,0,ver,[&](Id v,bool visible){++m.edge_tests;if(!visible){++m.invisible;return;}if(visited[v]==stamp)return;visited[v]=stamp;float dd=dist(q,v);++m.distances;
                if(pool.size()<ef||dd<pool.top().first){pool.push({dd,v});todo.push({dd,v});if(pool.size()>ef)pool.pop();}
            });
        }
        while(pool.size()>k)pool.pop();std::vector<Hit>r;
        while(!pool.empty()){auto h=pool.top();pool.pop();r.push_back({h.first,labels[h.second]});}std::sort(r.begin(),r.end());if(metrics)*metrics=m;return r;
    }
    void validate()const {
        check(edge_width==4||edge_width==8,"bad edge width");check(id_bits>=1&&id_bits<=32,"bad target bits");
        check(!snaps.empty()&&snaps.back().n==labels.size(),"bad snapshots");
        check(node_offset.size()==labels.size()+1&&!node_offset.empty()&&node_offset.front()==0,"bad node directory");
        check(node_offset.back()==live_count.size()&&list_offset.size()==live_count.size()+1&&list_offset.front()==0&&list_offset.back()==edges(),"bad list directory");
        check(edge_width==4?links64.empty():links32.empty(),"mixed widths");
        check(labels.size()<=uint64_t(1)<<id_bits,"insufficient target bits");
        for(Id id:labels)check(id<data->n,"graph label out of range");
        for(size_t u=0;u<labels.size();++u)check(node_offset[u]<node_offset[u+1],"missing level zero");
        for(size_t v=0;v<snaps.size();++v){auto s=snaps[v];check(s.n&&s.n<=labels.size()&&s.entry<s.n&&s.level>=0,"invalid entry point");check(uint32_t(s.level)<node_offset[s.entry+1]-node_offset[s.entry],"invalid entry layer");if(v)check(s.n>=snaps[v-1].n,"nonmonotone vertex birth");}
        for(size_t li=0;li<live_count.size();++li){check(list_offset[li]<=list_offset[li+1]&&live_count[li]<=list_offset[li+1]-list_offset[li],"invalid adjacency bounds");uint32_t mid=list_offset[li]+live_count[li];
            for(uint32_t j=list_offset[li];j<list_offset[li+1];++j){uint64_t r=record(j);Id to=j<mid?Id(r):target(r);check(to<labels.size(),"neighbor out of range");if(j>=mid)check((r>>id_bits)>0&&(r>>id_bits)<snaps.size(),"invalid death version");}
        }
        // Validate layer reachability before a search can dereference a neighbor.
        for(size_t u=0;u<labels.size();++u)for(uint32_t lev=0;lev<node_offset[u+1]-node_offset[u];++lev){uint32_t li=node_offset[u]+lev,mid=list_offset[li]+live_count[li];std::vector<Id> check_ids;
            for(uint32_t j=list_offset[li];j<list_offset[li+1];++j){Id to=j<mid?Id(record(j)):target(record(j));check(to!=u&&node_offset[to+1]-node_offset[to]>lev,"invalid neighbor layer");check_ids.push_back(to);}
            std::sort(check_ids.begin(),check_ids.end());check(std::adjacent_find(check_ids.begin(),check_ids.end())==check_ids.end(),"duplicate historical edge");
        }
    }
    void save(std::ostream&o)const {
        little_endian();put<uint32_t>(o,0x32475253);put<uint32_t>(o,2);put<uint32_t>(o,id_bits);put<uint32_t>(o,edge_width);
        putvec(o,labels);putvec(o,node_offset);putvec(o,list_offset);putvec(o,live_count);putvec(o,links32);putvec(o,links64);
        put<uint32_t>(o,snaps.size());for(auto s:snaps){put(o,s.entry);put(o,s.n);put(o,s.level);}
    }
    static std::shared_ptr<CompactGraph> load(std::istream&in,const Matrix&a){
        little_endian();check(get<uint32_t>(in)==0x32475253&&get<uint32_t>(in)==2,"unsupported graph format");auto g=std::make_shared<CompactGraph>(a);g->id_bits=get<uint32_t>(in);g->edge_width=get<uint32_t>(in);
        g->labels=getvec<Id>(in);g->node_offset=getvec<uint32_t>(in);g->list_offset=getvec<uint32_t>(in);g->live_count=getvec<uint16_t>(in);g->links32=getvec<uint32_t>(in);g->links64=getvec<uint64_t>(in);
        uint32_t n=get<uint32_t>(in);check(n&&n<10000000,"invalid version count");for(uint32_t i=0;i<n;++i)g->snaps.push_back({get<uint32_t>(in),get<uint32_t>(in),get<int32_t>(in)});
        g->validate();g->visited.assign(g->labels.size(),0);return g;
    }
};

class HistoryRecorder {
public:
    struct Dead {Id to;uint32_t death;};
    struct List {std::vector<Id> active;std::vector<Dead> retired;bool dirty=false;};
    std::vector<std::vector<List>> history;
    std::vector<std::pair<Id,int>> dirty;
    std::vector<Id> labels;
    std::vector<CompactGraph::Snapshot> snaps;
    std::vector<Id> capture_scratch;
    uint64_t notifications=0,captured_lists=0,retirements=0;
    std::mutex dirty_mutex;
    static void callback(void*ctx,hnswlib::tableint u,int lev){static_cast<HistoryRecorder*>(ctx)->touch(u,lev);}
    void touch(Id u,int lev){std::lock_guard<std::mutex> lock(dirty_mutex);++notifications;if(history.size()<=u)history.resize(size_t(u)+1);if(history[u].size()<=size_t(lev))history[u].resize(lev+1);auto&l=history[u][lev];if(!l.dirty){l.dirty=true;dirty.push_back({u,lev});}}
    void attach(hnswlib::HierarchicalNSW<float>&g){check(g.cur_element_count==0,"attach recorder before first insertion");g.surf_dirty_context_=this;g.surf_dirty_callback_=callback;}
    void detach(hnswlib::HierarchicalNSW<float>&g){g.surf_dirty_callback_=nullptr;g.surf_dirty_context_=nullptr;}
    void capture(const hnswlib::HierarchicalNSW<float>&g,bool full_scan=false){
        check(snaps.size()<UINT32_MAX,"too many state versions");uint32_t ver=snaps.size(),prev=snaps.empty()?0:snaps.back().n;size_t n=g.cur_element_count;
        check(n>0&&n<=UINT32_MAX,"empty or oversized graph snapshot");labels.resize(n);history.resize(n);
        for(size_t u=prev;u<n;++u){labels[u]=Id(g.getExternalLabel(u));history[u].resize(g.element_levels_[u]+1);}

        const auto capture_list = [&](Id u, int lev) {
            auto& l=history[u][lev];auto* ll=g.get_linklist_at_level(u,lev);
            auto* nb=reinterpret_cast<const hnswlib::tableint*>(ll+1);
            capture_scratch.assign(nb,nb+g.getListCount(ll));
            std::sort(capture_scratch.begin(),capture_scratch.end());
            size_t i=0,j=0;
            while(i<l.active.size()){
                while(j<capture_scratch.size()&&capture_scratch[j]<l.active[i])++j;
                if(j==capture_scratch.size()||capture_scratch[j]!=l.active[i]){l.retired.push_back({l.active[i],ver});++retirements;}
                ++i;
            }
            i=0;
            for(Id to:capture_scratch){
                while(i<l.active.size()&&l.active[i]<to)++i;
                if(i==l.active.size()||l.active[i]!=to)
                    check(u>=prev||to>=prev,"old-old edge creation violates insertion-only encoding");
            }
            l.active.swap(capture_scratch);l.dirty=false;++captured_lists;
        };
        if(full_scan){
            check(dirty.empty(),"full-scan capture unexpectedly has dirty callbacks");
            for(size_t u=0;u<n;++u)
                for(int lev=0;lev<=g.element_levels_[u];++lev)capture_list(Id(u),lev);
        }else{
            for(size_t i=0;i<dirty.size();++i)capture_list(dirty[i].first,dirty[i].second);
            dirty.clear();
        }
        snaps.push_back({g.enterpoint_node_,uint32_t(n),g.maxlevel_});
    }
    std::shared_ptr<CompactGraph> freeze(const Matrix&a,std::shared_ptr<CompactGraph> out={})const {
        check(!snaps.empty()&&dirty.empty(),"freeze requires a completed state boundary");
        if(!out)out=std::make_shared<CompactGraph>(a);
        check(out->data==&a&&out->labels.empty()&&out->snaps.empty()&&out->node_offset.empty(),"freeze requires a fresh output graph");out->labels=labels;out->snaps=snaps;out->id_bits=bits_needed(labels.size()-1);out->edge_width=out->id_bits+bits_needed(snaps.size()-1)<=32?4:8;
        out->node_offset.push_back(0);out->list_offset.push_back(0);uint64_t total=0;
        for(const auto&node:history){for(const auto&list:node){check(list.active.size()<=UINT16_MAX,"logical degree exceeds storage limit");out->live_count.push_back(uint16_t(list.active.size()));std::vector<Dead> d=list.retired;std::sort(d.begin(),d.end(),[](const Dead&a,const Dead&b){return a.to<b.to;});
                for(Id to:list.active){if(out->edge_width==4)out->links32.push_back(to);else out->links64.push_back(to);}
                for(auto e:d){uint64_t code=uint64_t(e.to)|(uint64_t(e.death)<<out->id_bits);if(out->edge_width==4)out->links32.push_back(uint32_t(code));else out->links64.push_back(code);}
                total+=list.active.size()+d.size();check(total<=UINT32_MAX,"graph edges exceed 32-bit offset capacity");out->list_offset.push_back(uint32_t(total));
            }out->node_offset.push_back(out->live_count.size());}
        out->visited.assign(labels.size(),0);return out;
    }
};
}
