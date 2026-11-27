#pragma once
#include "compact_graph.hpp"
#include "paper_plan.hpp"
#include "threading.hpp"
#include <atomic>
#include <exception>
#include <mutex>

namespace surfopt {
class Index {
public:
    enum Kind : uint8_t { SCAN=0, GRAPH=1, FILTER=2 };

    const Matrix& data;
    const std::vector<std::string>& strings;
    uint32_t threshold=200;
    std::vector<uint8_t> kind,characters;
    std::vector<uint32_t> count,ref,aux,trans_offset,destinations,small_ids;
    std::vector<std::shared_ptr<CompactGraph>> graphs;
    uint64_t fingerprint=0;
    mutable uint64_t retries=0,fallbacks=0,graph_calls=0,scan_distances=0;
    uint32_t build_threads_requested=1,build_threads_effective=0;
    uint64_t parallel_task_count=0;

    explicit Index(const Matrix& a,const std::vector<std::string>& s)
        :data(a),strings(s) {
        check(a.n==s.size(),"base/string mismatch");
        check(a.n<=size_t(std::numeric_limits<int>::max()),"too many base objects");
        check(a.d>0 && a.d<=UINT32_MAX,"invalid vector dimension");
    }

    void freeze_sam(const MultiSAM& sam,uint32_t t) {
        graphs.clear();threshold=t;fingerprint=data_hash(data,strings);
        size_t n=sam.st.size();
        check(n && n<=size_t(std::numeric_limits<int>::max()),"invalid state count");
        kind.assign(n,SCAN);ref.assign(n,0);aux.assign(n,0);
        count.clear();characters.clear();destinations.clear();trans_offset.clear();
        small_ids.clear();trans_offset.push_back(0);
        retries=fallbacks=graph_calls=scan_distances=0;
        build_threads_requested=1;build_threads_effective=0;parallel_task_count=0;
        for(size_t u=0;u<n;++u) {
            const auto& s=sam.st[u];count.push_back(uint32_t(s.ids.size()));
            auto transitions=s.next;std::sort(transitions.begin(),transitions.end());
            for(auto e:transitions) {characters.push_back(e.first);destinations.push_back(e.second);}
            check(destinations.size()<=UINT32_MAX,"too many transitions");
            trans_offset.push_back(uint32_t(destinations.size()));
            if(s.ids.size()>t)continue;
            check(small_ids.size()+s.ids.size()<=UINT32_MAX,"small posting overflow");
            ref[u]=uint32_t(small_ids.size());
            small_ids.insert(small_ids.end(),s.ids.begin(),s.ids.end());
        }
    }

    int state(const std::string& p)const {
        int u=0;
        for(unsigned char c:p) {
            uint32_t l=trans_offset[u],r=trans_offset[u+1];
            while(l<r) {
                uint32_t mid=l+(r-l)/2;
                if(characters[mid]<c)l=mid+1;else r=mid;
            }
            if(l==trans_offset[u+1] || characters[l]!=c)return -1;
            u=int(destinations[l]);
        }
        return u;
    }

    void apply_paper(const MultiSAM& sam,const Plan& plan,
                     uint32_t M,uint32_t efc,uint32_t seed,uint32_t build_threads=1) {
        check(M>=2 && M<=10000 && efc>=M,"invalid HNSW construction parameters");
        check(build_threads<=uint32_t(std::numeric_limits<int>::max()),"too many build threads");
        check(count.size()==sam.st.size() && plan.role.size()==count.size(),
              "prepare the matching automaton and plan before building graphs");
        plan.validate();
        for(size_t u=0;u<count.size();++u) {
            check(count[u]==sam.st[u].ids.size() && plan.parent[u]==sam.st[u].link,
                  "plan does not match the frozen automaton/link tree");
            check(plan.weight[u]==(count[u]>threshold?uint64_t(count[u]):0),
                  "plan does not match the frozen threshold/candidate counts");
        }
        graphs.clear();build_threads_requested=build_threads;
        build_threads_effective=0;parallel_task_count=plan.paths.size();
        uint32_t threads=build_threads?build_threads:automatic_build_threads();
        threads=uint32_t(std::min<uint64_t>(threads,plan.paths.size()));
        threads=std::min(threads,uint32_t(std::max(1,omp_get_thread_limit())));
        std::vector<std::unique_ptr<hnswlib::L2Space>> spaces;
        for(uint32_t worker=0;worker<threads;++worker)
            spaces.emplace_back(new hnswlib::L2Space(data.d));
        graphs.resize(plan.paths.size());
        for(auto& graph:graphs)graph=std::make_shared<CompactGraph>(data);
        std::vector<size_t> order(plan.paths.size());std::iota(order.begin(),order.end(),0);
        if(threads>1)std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b) {
            return count[plan.paths[a][0]]>count[plan.paths[b][0]];
        });
        const auto build_path=[&](size_t pi,uint32_t worker) {
            const auto& p=plan.paths[pi];
            check(!p.empty(),"empty compressed path");
            hnswlib::HierarchicalNSW<float> g(spaces[worker].get(),count[p[0]],data.x.data(),M,efc,seed);
            HistoryRecorder hr;
            bool dirty_mode=use_dirty_history(p.size());
            if(dirty_mode)hr.attach(g);
            std::vector<Id> prev;
            for(size_t jj=p.size();jj;) {
                int u=p[--jj];const auto& ids=sam.st[u].ids;size_t at=0;
                std::vector<Id> added;added.reserve(ids.size());
                for(Id id:ids) {
                    while(at<prev.size() && prev[at]<id)++at;
                    if(at==prev.size() || prev[at]!=id)added.push_back(id);
                }
                size_t first=0;
                if(g.cur_element_count==0 && !added.empty()) {
                    g.addPoint(data.x.data()+size_t(added[0])*data.d,added[0],false);
                    first=1;
                }
                if(added.size()-first>1 && omp_in_parallel() && omp_get_num_threads()>1) {
                    std::exception_ptr insert_failure;std::mutex insert_failure_mutex;
                    #pragma omp taskgroup
                    {
                        for(size_t ai=first;ai<added.size();++ai) {
                            Id id=added[ai];
                            #pragma omp task firstprivate(id) shared(g,insert_failure,insert_failure_mutex)
                            {
                                try {g.addPoint(data.x.data()+size_t(id)*data.d,id,false);}
                                catch(...) {std::lock_guard<std::mutex> lock(insert_failure_mutex);if(!insert_failure)insert_failure=std::current_exception();}
                            }
                        }
                    }
                    if(insert_failure)std::rethrow_exception(insert_failure);
                } else {
                    for(size_t ai=first;ai<added.size();++ai) {
                        Id id=added[ai];g.addPoint(data.x.data()+size_t(id)*data.d,id,false);
                    }
                }
                hr.capture(g,!dirty_mode);
                prev=ids;
            }
            if(dirty_mode)hr.detach(g);
            hr.freeze(data,graphs[pi]);
        };
        if(threads==1) {
            build_threads_effective=1;
            try {for(size_t pi:order)build_path(pi,0);}
            catch(...) {graphs.clear();throw;}
        } else if(threads>1) {
            std::exception_ptr failure;std::atomic<bool> failed(false);
            const int old_dynamic=omp_get_dynamic();omp_set_dynamic(0);
            #pragma omp parallel num_threads(threads)
            {
                const uint32_t worker=uint32_t(omp_get_thread_num());
                #pragma omp single
                build_threads_effective=uint32_t(omp_get_num_threads());
                #pragma omp for schedule(dynamic,1)
                for(int64_t task=0;task<int64_t(order.size());++task) {
                    if(failed.load(std::memory_order_relaxed))continue;
                    try {build_path(order[size_t(task)],worker);}
                    catch(...) {
                        #pragma omp critical(surf_parallel_build_failure)
                        {if(!failure)failure=std::current_exception();}
                        failed.store(true,std::memory_order_relaxed);
                    }
                }
            }
            omp_set_dynamic(old_dynamic);
            if(failure) {graphs.clear();std::rethrow_exception(failure);}
        }
        for(size_t u=0;u<count.size();++u)if(count[u]>threshold) {
            check(plan.path_of[u]>=0 && plan.version[u]>=0,"unplanned graph state");
            check(plan.role[u]>=0 && plan.role[u]<=2,"invalid paper plan role");
            kind[u]=plan.role[u]==0?FILTER:GRAPH;
            ref[u]=uint32_t(plan.path_of[u]);aux[u]=uint32_t(plan.version[u]);
        }
    }

    float dist(const float* q,Id id)const {
        return graphs.empty()?l2(q,data.row(id),data.d)
            :graphs[0]->distance(q,data.row(id),graphs[0]->distance_param);
    }

    std::vector<Hit> scan(const float* q,size_t off,size_t len,size_t k)const {
        if(!k || !len)return {};
        std::priority_queue<Hit> heap;scan_distances+=len;
        for(size_t i=off;i<off+len;++i) {
            Hit h{dist(q,small_ids[i]),small_ids[i]};
            if(heap.size()<k)heap.push(h);
            else if(h<heap.top()) {heap.pop();heap.push(h);}
        }
        std::vector<Hit> result(heap.size());
        for(size_t i=result.size();i;) {result[--i]=heap.top();heap.pop();}
        return result;
    }

    std::vector<Hit> query_state(const float* q,int u,const std::string& pattern,
                                 size_t k,size_t ef)const {
        if(!k)return {};
        if(kind[u]==SCAN)return scan(q,ref[u],count[u],k);
        if(kind[u]==GRAPH) {
            ++graph_calls;
            return graphs[ref[u]]->search(q,k,ef,aux[u]);
        }
        if(kind[u]!=FILTER)throw std::runtime_error("invalid query route");
        const auto& g=*graphs[ref[u]];uint32_t ver=aux[u];
        size_t want=std::min<size_t>(g.snaps[ver].n,std::max(k,ef));
        std::vector<Hit> result;
        while(true) {
            ++graph_calls;
            auto hits=g.search(q,want,std::max(ef,want),ver);result.clear();
            for(auto h:hits)if(strings[h.second].find(pattern)!=std::string::npos) {
                result.push_back(h);if(result.size()==k)break;
            }
            if(result.size()>=std::min<size_t>(k,count[u]))break;
            if(want>=g.snaps[ver].n) {
                ++fallbacks;result=exact_filtered(data,strings,q,pattern,k);break;
            }
            want=std::min<size_t>(g.snaps[ver].n,want*2);++retries;
        }
        return result;
    }

    std::vector<Id> query(const float* q,const std::string& p,size_t k,size_t ef)const {
        if(!k)return {};
        int u=state(p);if(u<0)return {};
        return ids_only(query_state(q,u,p,k,ef));
    }

    uint64_t graph_bytes()const {
        uint64_t b=0;for(const auto& g:graphs)b+=g->byte_size();return b;
    }
    uint64_t fixed_bytes()const {
        return 104+17ULL*count.size()+5ULL*characters.size()+4ULL*small_ids.size();
    }
    uint64_t byte_size()const {return fixed_bytes()+graph_bytes();}

    void save(const std::string& path)const {
        little_endian();
        std::ofstream out(path,std::ios::binary);check(bool(out),"cannot open index output");
        put<uint32_t>(out,0x33464953);put<uint32_t>(out,3);
        put<uint64_t>(out,data.n);put<uint32_t>(out,uint32_t(data.d));
        put<uint64_t>(out,fingerprint);put<uint32_t>(out,threshold);
        putvec(out,kind);putvec(out,count);putvec(out,ref);putvec(out,aux);
        putvec(out,trans_offset);putvec(out,characters);putvec(out,destinations);putvec(out,small_ids);
        put<uint32_t>(out,uint32_t(graphs.size()));
        for(const auto& g:graphs)g->save(out);
        check(uint64_t(out.tellp())==byte_size(),"serialized index accounting mismatch");
    }

    void validate()const {
        size_t n=count.size();
        check(n && n<=size_t(std::numeric_limits<int>::max()) && kind.size()==n &&
              ref.size()==n && aux.size()==n && trans_offset.size()==n+1,"bad state arrays");
        check(count[0]==data.n,"root candidate mismatch");
        check(characters.size()==destinations.size() && trans_offset.front()==0 &&
              trans_offset.back()==characters.size(),"bad transitions");
        std::vector<std::vector<uint8_t>> owned;
        owned.reserve(graphs.size());
        for(const auto& g:graphs) {
            check(bool(g) && !g->snaps.empty(),"empty logical graph");
            owned.emplace_back(g->snaps.size(),0);
        }
        for(size_t u=0;u<n;++u) {
            check(count[u]<=data.n,"invalid candidate count");
            check(trans_offset[u]<=trans_offset[u+1] && trans_offset[u+1]<=characters.size(),
                  "invalid transition offsets");
            for(uint32_t j=trans_offset[u];j<trans_offset[u+1];++j) {
                check(destinations[j]<n,"bad transition destination");
                if(j>trans_offset[u])check(characters[j-1]<characters[j],"unordered transitions");
            }
            if(kind[u]==SCAN) {
                check(count[u]<=threshold,"unbuilt large state");
                check(uint64_t(ref[u])+count[u]<=small_ids.size(),"bad scan range");
            } else {
                check((kind[u]==GRAPH || kind[u]==FILTER) && ref[u]<graphs.size(),"bad graph reference");
                check(count[u]>threshold,"small state routed to graph");
                check(aux[u]<graphs[ref[u]]->snaps.size(),"bad graph version");
                uint32_t gc=graphs[ref[u]]->snaps[aux[u]].n;
                check(kind[u]==GRAPH?gc==count[u]:gc>=count[u],"graph candidate count mismatch");
                if(kind[u]==GRAPH)owned[ref[u]][aux[u]]=1;
            }
        }
        for(const auto& versions:owned)for(uint8_t present:versions)
            check(present!=0,"graph snapshot has no retained GRAPH owner");
        for(Id i:small_ids)check(i<data.n,"bad scan ID");
    }

    void load(const std::string& path) {
        little_endian();std::ifstream in(path,std::ios::binary);check(bool(in),"cannot open index input");
        check(get<uint32_t>(in)==0x33464953 && get<uint32_t>(in)==3,
              "unsupported index format: rebuild with the paper-only code");
        check(get<uint64_t>(in)==data.n && get<uint32_t>(in)==data.d,"index shape mismatch");
        fingerprint=get<uint64_t>(in);
        check(fingerprint==data_hash(data,strings),"index/base fingerprint mismatch");
        threshold=get<uint32_t>(in);
        kind=getvec<uint8_t>(in);count=getvec<uint32_t>(in);ref=getvec<uint32_t>(in);aux=getvec<uint32_t>(in);
        trans_offset=getvec<uint32_t>(in);characters=getvec<uint8_t>(in);
        destinations=getvec<uint32_t>(in);small_ids=getvec<uint32_t>(in);
        uint32_t ng=get<uint32_t>(in);check(ng<=count.size(),"invalid graph count");
        graphs.clear();for(uint32_t i=0;i<ng;++i)graphs.push_back(CompactGraph::load(in,data));
        check(in.peek()==std::char_traits<char>::eof(),"trailing index data");
        validate();retries=fallbacks=graph_calls=scan_distances=0;
        build_threads_requested=1;build_threads_effective=0;parallel_task_count=0;
    }
};
}
