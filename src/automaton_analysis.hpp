#pragma once
#include "paper_plan.hpp"
#include "binary.hpp"
#include <iomanip>
#include <ostream>

namespace surfopt {

struct AutomatonMetrics {
    uint64_t states=0,transitions=0,postings=0,allocated_bytes=0;
    uint64_t scan_states=0,small_posting_ids=0,fixed_bytes=0;
};
inline AutomatonMetrics automaton_metrics(const MultiSAM& sam,size_t threshold) {
    AutomatonMetrics m;
    m.states=sam.st.size();m.postings=sam.postings();m.allocated_bytes=sam.bytes();
    for(const auto& s:sam.st) {
        m.transitions+=s.next.size();
        if(s.ids.size()<=threshold) {
            ++m.scan_states;m.small_posting_ids+=s.ids.size();
        }
    }
    m.fixed_bytes=104+17*m.states+5*m.transitions+4*m.small_posting_ids;
    return m;
}
inline void write_automaton_metrics(std::ostream& out,const AutomatonMetrics& m) {
    out<<"\"states\":"<<m.states<<",\"transitions\":"<<m.transitions
       <<",\"posting_ids\":"<<m.postings<<",\"sam_allocated_bytes\":"<<m.allocated_bytes
       <<",\"scan_states\":"<<m.scan_states<<",\"small_posting_ids\":"<<m.small_posting_ids
       <<",\"fixed_index_bytes\":"<<m.fixed_bytes;
}
struct PlannerMetrics {
    uint64_t objective=0,graphs=0,versions=0,anchor_states=0,internal_states=0;
    uint64_t filter_states=0,parent_filter_states=0,ancestor_filter_states=0;
    uint64_t scan_states=0,max_versions_per_graph=0,max_filter_hops=0;
    uint64_t active_nodes=0,max_active_depth=0,owner_contexts=0;
    uint64_t breakpoint_events_created=0,breakpoint_peak_live=0,breakpoint_migrations=0;
    study::ReuseMode reuse_mode=study::ReuseMode::Ancestor;
    double seconds=0;
};
inline PlannerMetrics planner_metrics(const Plan& plan) {
    PlannerMetrics m;m.objective=plan.cost();m.graphs=plan.paths.size();
    m.reuse_mode=plan.reuse_mode;m.active_nodes=plan.active_nodes;
    m.max_filter_hops=plan.max_filter_hops;m.max_active_depth=plan.max_active_depth;
    m.ancestor_filter_states=plan.ancestor_filter_states;m.owner_contexts=plan.owner_contexts;
    m.breakpoint_events_created=plan.breakpoint_events_created;
    m.breakpoint_peak_live=plan.breakpoint_peak_live;m.breakpoint_migrations=plan.breakpoint_migrations;
    uint64_t replicas=0;
    for(const auto& path:plan.paths) {
        check(!path.empty(),"empty planner path");
        replicas+=plan.weight[path.front()];m.versions+=path.size();
        m.max_versions_per_graph=std::max<uint64_t>(m.max_versions_per_graph,path.size());
    }
    check(replicas==m.objective,"planner objective disagrees with graph vertex replicas");
    for(int role:plan.role) {
        if(role==0)++m.filter_states;
        else if(role==1)++m.anchor_states;
        else if(role==2)++m.internal_states;
        else {check(role==3,"invalid planner role");++m.scan_states;}
    }
    m.parent_filter_states=m.filter_states-m.ancestor_filter_states;
    return m;
}
inline PlannerMetrics analyze_plan(const MultiSAM& sam,size_t threshold,double alpha,
                                   study::ReuseMode mode=study::ReuseMode::Ancestor) {
    double start=now();Plan plan;plan.from_sam(sam,threshold,alpha,mode);
    plan.validate();
    auto m=planner_metrics(plan);m.seconds=now()-start;return m;
}
inline void write_planner_metrics(std::ostream& out,const PlannerMetrics& m) {
    out<<"\"reuse_rule\":\""<<(m.reuse_mode==study::ReuseMode::Ancestor?"nearest_retained_ancestor":"direct_parent")<<"\""
       <<",\"algorithm\":\""<<(m.reuse_mode==study::ReuseMode::Ancestor?"monotone_breakpoint_meld":"original_three_state_dp")<<"\""
       <<",\"planner_objective\":"<<m.objective
       <<",\"planned_graph_vertex_replicas\":"<<m.objective
       <<",\"graphs\":"<<m.graphs<<",\"versions\":"<<m.versions
       <<",\"path_anchor_states\":"<<m.anchor_states
       <<",\"path_internal_states\":"<<m.internal_states
       <<",\"filter_states\":"<<m.filter_states
       <<",\"parent_filter_states\":"<<m.parent_filter_states
       <<",\"ancestor_filter_states\":"<<m.ancestor_filter_states
       <<",\"max_filter_hops\":"<<m.max_filter_hops
       <<",\"active_nodes\":"<<m.active_nodes
       <<",\"max_active_depth\":"<<m.max_active_depth
       <<",\"owner_contexts\":"<<m.owner_contexts
       <<",\"breakpoint_events_created\":"<<m.breakpoint_events_created
       <<",\"breakpoint_peak_live\":"<<m.breakpoint_peak_live
       <<",\"breakpoint_migrations\":"<<m.breakpoint_migrations
       <<",\"scan_states\":"<<m.scan_states
       <<",\"max_versions_per_graph\":"<<m.max_versions_per_graph
       <<",\"planner_seconds\":"<<m.seconds;
}

}
