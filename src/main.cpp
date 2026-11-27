#include "index.hpp"
#include "automaton_analysis.hpp"
#include <filesystem>
#include <set>
#include <omp.h>

using namespace surfopt;

static uint32_t u32(const std::string& s) {
    size_t used=0;unsigned long long v=std::stoull(s,&used);
    check(!s.empty() && s[0]!='-' && used==s.size() && v<=UINT32_MAX,"invalid 32-bit integer");
    return uint32_t(v);
}
static double ratio(const std::string& s) {
    size_t used=0;double v=std::stod(s,&used);
    check(used==s.size() && std::isfinite(v) && v>=0 && v<=1,"alpha must lie in [0,1]");
    return v;
}
static void prepare_output(const std::string& path) {
    auto parent=std::filesystem::path(path).parent_path();
    if(!parent.empty())std::filesystem::create_directories(parent);
}
static void require_distinct(const std::string& a,const std::string& b) {
    check(std::filesystem::weakly_canonical(a)!=std::filesystem::weakly_canonical(b),
          "output paths must differ from each other and from input paths");
}
struct BuildTimes {
    double data_load=0,sam=0,minimization=0,planner=0,freeze=0,graph=0;
    double validation=0,save=0,compute=0,wall=0;
};
static void build_meta(const Index& index,const Plan& plan,const std::string& path,
                       bool plain,uint32_t M,uint32_t efc,uint32_t seed,double alpha,
                       const BuildTimes& times,bool minimize,
                       const AutomatonMetrics& before,const AutomatonMetrics& after,
                       uint32_t automatic_threads) {
    std::ofstream out(path);check(bool(out),"cannot open build metadata");
    uint64_t retired=0,final=0,replicas=0,layers=0,versions=0,wide=0;
    uint64_t anchors=0,internal=0,filtered=0,scanned=0;
    for(const auto& g:index.graphs) {
        retired+=g->retired_edges();final+=g->final_edges();replicas+=g->labels.size();
        layers+=g->layers();versions+=g->snaps.size();wide+=g->edge_width==8;
    }
    for(size_t u=0;u<index.count.size();++u) {
        if(index.kind[u]==Index::SCAN)++scanned;
        else if(index.kind[u]==Index::FILTER)++filtered;
        else if(plan.role[u]==1)++anchors;
        else ++internal;
    }
    out<<std::setprecision(12)
       <<"{\"method\":\""<<(plain?"SURF":"ComSURF")<<"\",\"index_format\":3"
       <<",\"automaton\":\""<<(minimize?"output_minimal":"original_endpos")<<"\""
       <<",\"n\":"<<index.data.n<<",\"dimension\":"<<index.data.d
       <<",\"states\":"<<index.count.size()<<",\"threshold\":"<<index.threshold
       <<",\"M\":"<<M<<",\"ef_construction\":"<<efc<<",\"seed\":"<<seed
       <<",\"alpha\":"<<(plain?"null":std::to_string(alpha))
       <<",\"reuse_rule\":\""<<(plain?"none":plan.reuse_mode==study::ReuseMode::Ancestor?"nearest_retained_ancestor":"direct_parent")<<"\""
       <<",\"planner_cost_model\":\""<<(plain?"uncompressed_cardinality":"paper_cardinality_proxy")<<"\""
       <<",\"planner_objective\":"<<plan.cost()
       <<",\"data_load_seconds\":"<<times.data_load
       <<",\"sam_seconds\":"<<times.sam<<",\"planner_seconds\":"<<times.planner
       <<",\"minimization_seconds\":"<<times.minimization
       <<",\"freeze_seconds\":"<<times.freeze
       <<",\"validation_seconds\":"<<times.validation
       <<",\"save_seconds\":"<<times.save
       <<",\"build_compute_seconds\":"<<times.compute
       <<",\"build_wall_seconds\":"<<times.wall
       <<",\"build_compute_scope\":\"after_input_load_through_index_validation_excludes_save\""
       <<",\"build_threads_requested\":"<<index.build_threads_requested
       <<",\"build_threads_effective\":"<<index.build_threads_effective
       <<",\"automatic_build_threads\":"<<automatic_threads
       <<",\"parallel_task_count\":"<<index.parallel_task_count
       <<",\"parallel_build_policy\":\"independent_physical_paths_serial_insertion_within_path\""
       <<",\"original_states\":"<<before.states
       <<",\"original_transitions\":"<<before.transitions
       <<",\"original_posting_ids\":"<<before.postings
       <<",\"transitions\":"<<after.transitions
       <<",\"posting_ids\":"<<after.postings
       <<",\"sam_allocated_bytes\":"<<after.allocated_bytes
       <<",\"peak_rss_bytes\":"<<peak_rss()
       <<",\"graph_seconds\":"<<times.graph<<",\"graphs\":"<<index.graphs.size()
       <<",\"path_anchor_states\":"<<anchors<<",\"path_internal_states\":"<<internal
       <<",\"filter_states\":"<<filtered
       <<",\"parent_filter_states\":"<<filtered-plan.ancestor_filter_states
       <<",\"ancestor_filter_states\":"<<plan.ancestor_filter_states
       <<",\"max_filter_hops\":"<<plan.max_filter_hops
       <<",\"active_nodes\":"<<plan.active_nodes
       <<",\"breakpoint_events_created\":"<<plan.breakpoint_events_created
       <<",\"breakpoint_peak_live\":"<<plan.breakpoint_peak_live
       <<",\"breakpoint_migrations\":"<<plan.breakpoint_migrations
       <<",\"scan_states\":"<<scanned
       <<",\"graph_bytes\":"<<index.graph_bytes()<<",\"fixed_bytes\":"<<index.fixed_bytes()
       <<",\"index_file_bytes\":"<<index.byte_size()<<",\"small_posting_ids\":"<<index.small_ids.size()
       <<",\"graph_vertex_replicas\":"<<replicas<<",\"node_layers\":"<<layers
       <<",\"final_edges\":"<<final<<",\"retired_edges\":"<<retired
       <<",\"history_union_edges\":"<<final+retired
       <<",\"insertion_union_bound\":"<<2ULL*M*layers
       <<",\"hnsw_capacity_slots\":"<<uint64_t(M)*(replicas+layers)
       <<",\"versions\":"<<versions<<",\"wide_graphs\":"<<wide
       <<",\"history_policy\":\""<<(std::getenv("SURF_HISTORY_MODE")?std::getenv("SURF_HISTORY_MODE"):"auto")
       <<"\"}\n";
    check(bool(out),"build metadata write failed");
}

static int build(int argc,char** argv,bool plain,bool minimize,
                 study::ReuseMode mode=study::ReuseMode::Ancestor) {
    std::vector<std::string> positional;bool threads_set=false;uint32_t threads=0;
    for(int i=2;i<argc;++i) {
        const std::string option=argv[i];
        if(option=="--threads" || option.compare(0,10,"--threads=")==0) {
            check(!threads_set,"--threads specified more than once");threads_set=true;
            if(option=="--threads") {
                check(i+1<argc,"--threads requires a nonnegative integer");threads=u32(argv[++i]);
            } else threads=u32(option.substr(10));
        } else positional.push_back(option);
    }
    if(!threads_set)if(const char* value=std::getenv("SURF_BUILD_THREADS"))threads=u32(value);
    check(threads<=uint32_t(std::numeric_limits<int>::max()),"too many build threads");
    check(positional.size()>=2 && positional.size()<=(plain?6:8),plain
          ?"Usage: surf build-surf DATA OUTPUT.sfi [M EFC SEED [META.json]] [--threads=N]"
          :"Usage: surf build DATA OUTPUT.sfi [T M EFC SEED ALPHA [META.json]] [--threads=N]");
    std::string dir=positional[0],output=positional[1];
    uint32_t T=0,M=32,efc=256,seed=100;
    double alpha=0.3;std::string meta_path=output+".json";
    if(plain) {
        if(positional.size()>2)M=u32(positional[2]);
        if(positional.size()>3)efc=u32(positional[3]);
        if(positional.size()>4)seed=u32(positional[4]);
        if(positional.size()>5)meta_path=positional[5];
    } else {
        T=positional.size()>2?u32(positional[2]):200;
        if(positional.size()>3)M=u32(positional[3]);
        if(positional.size()>4)efc=u32(positional[4]);
        if(positional.size()>5)seed=u32(positional[5]);
        if(positional.size()>6)alpha=ratio(positional[6]);
        if(positional.size()>7)meta_path=positional[7];
    }
    check(M>=2 && M<=10000 && efc>=M,"require 2 <= M <= 10000 and EFC >= M");
    require_distinct(output,meta_path);
    for(const std::string& path:{dir+"/base.fvecs",dir+"/base.txt"}) {
        require_distinct(output,path);require_distinct(meta_path,path);
    }
    prepare_output(output);prepare_output(meta_path);
    const uint32_t automatic_threads=automatic_build_threads();
    BuildTimes times;const double build_start=now();
    Matrix a=read_fvecs(dir+"/base.fvecs");auto strings=read_strings(dir+"/base.txt");
    times.data_load=now()-build_start;const double compute_start=now();
    Index index(a,strings);
    std::cerr<<"Building original automaton for "<<strings.size()<<" strings...\n";
    MultiSAM sam;double start=now();sam.build(strings);times.sam=now()-start;
    check(sam.st.size()<=size_t(std::numeric_limits<int>::max()),"too many automaton states");
    auto before=automaton_metrics(sam,T);
    if(minimize) {
        std::cerr<<"Minimizing "<<before.states<<" states...\n";
        start=now();sam.minimize_outputs();times.minimization=now()-start;
    }
    auto after=automaton_metrics(sam,T);
    std::cerr<<"Planning "<<after.states<<" states (original "<<before.states<<")...\n";
    Plan plan;start=now();
    if(plain)plan.uncompressed(sam);else plan.from_sam(sam,T,alpha,mode);
    times.planner=now()-start;
    std::cerr<<"Building "<<plan.paths.size()<<" path graphs, "<<plan.cost()
             <<" planned vertex replicas, requested threads "<<(threads?threads:automatic_threads)<<"...\n";
    start=now();index.freeze_sam(sam,T);times.freeze=now()-start;
    start=now();index.apply_paper(sam,plan,M,efc,seed,threads);times.graph=now()-start;
    start=now();index.validate();times.validation=now()-start;
    times.compute=now()-compute_start;
    start=now();index.save(output);times.save=now()-start;times.wall=now()-build_start;
    build_meta(index,plan,meta_path,plain,M,efc,seed,alpha,times,
               minimize,before,after,automatic_threads);
    std::cerr<<"Graph build used "<<index.build_threads_effective<<" threads; compute "
             <<times.compute<<" s, save "<<times.save<<" s, index "<<index.byte_size()<<" bytes.\n";
    std::cerr<<(plain?"SURF":"ComSURF")<<" index saved: "<<output<<'\n';
    return 0;
}

static int analyze(int argc,char** argv,study::ReuseMode mode=study::ReuseMode::Ancestor) {
    check(argc>=4 && argc<=8,
          "Usage: surf analyze STRINGS.txt OUTPUT.json [T ALPHA LIMIT PATTERNS.txt] (LIMIT=0: all)");
    std::string input=argv[2],output=argv[3];require_distinct(input,output);
    uint32_t threshold=argc>4?u32(argv[4]):200;
    double alpha=argc>5?ratio(argv[5]):0.3;
    uint32_t limit=argc>6?u32(argv[6]):0;
    auto strings=read_strings(input,limit?size_t(limit):SIZE_MAX);
    check(!strings.empty(),"empty string dataset");
    check(strings.size()<=UINT32_MAX,"too many strings");
    std::set<std::string> patterns{std::string()};
    if(argc>7) {
        require_distinct(argv[7],output);
        for(const auto& p:read_strings(argv[7]))patterns.insert(p);
    }
    size_t characters=0,max_length=0;
    for(const auto& s:strings) {characters+=s.size();max_length=std::max(max_length,s.size());}
    patterns.insert(std::string(max_length+1,'a'));
    std::cerr<<"Building original automaton for "<<strings.size()<<" strings, "<<characters<<" characters...\n";
    double start=now();MultiSAM sam;sam.build(strings);double build_s=now()-start;
    auto original=automaton_metrics(sam,threshold);
    uint64_t sam_peak=peak_rss();
    std::vector<std::vector<Id>> expected;
    for(const auto& p:patterns) {
        int u=sam.query(p);expected.push_back(u<0?std::vector<Id>{}:sam.st[u].ids);
        size_t j=0;
        for(size_t id=0;id<strings.size();++id)if(strings[id].find(p)!=std::string::npos) {
            check(j<expected.back().size() && expected.back()[j]==id,
                  "original automaton disagrees with literal substring membership");++j;
        }
        check(j==expected.back().size(),"original automaton has extra candidate IDs");
    }
    std::cerr<<"Original: "<<original.states<<" states, "<<original.postings<<" posting IDs. Planning...\n";
    auto original_plan=analyze_plan(sam,threshold,alpha,mode);
    uint64_t original_plan_peak=peak_rss();
    std::cerr<<"Original planner replicas: "<<original_plan.objective<<". Minimizing with exact certificate...\n";
    auto result=sam.minimize_outputs(true);
    uint64_t minimum_peak=peak_rss();
    auto minimum=automaton_metrics(sam,threshold);
    size_t i=0;
    for(const auto& p:patterns) {
        int u=sam.query(p);
        check(u<0?expected[i].empty():sam.st[u].ids==expected[i],
              "minimized automaton changed a candidate set");++i;
    }
    expected.clear();expected.shrink_to_fit();
    std::cerr<<"Minimal: "<<minimum.states<<" states, "<<minimum.postings<<" posting IDs. Planning...\n";
    auto minimum_plan=analyze_plan(sam,threshold,alpha,mode);
    check(minimum.states<=original.states && minimum.transitions<=original.transitions
          && minimum.postings<=original.postings && minimum.fixed_bytes<=original.fixed_bytes,
          "automaton contraction increased a structural size");
    check(minimum_plan.objective<=original_plan.objective,"contraction increased the DP optimum");
    prepare_output(output);std::ofstream out(output);check(bool(out),"cannot open analysis output");
    out<<std::setprecision(12)<<"{\n\"analysis\":\"exact_strings_only\",\"index_format\":3"
       <<",\"n\":"<<strings.size()<<",\"total_characters\":"<<characters
       <<",\"threshold\":"<<threshold<<",\"alpha\":"<<alpha
       <<",\"sam_build_seconds\":"<<build_s<<",\"minimization_seconds\":"<<result.seconds
       <<",\"minimization_temporary_bytes_estimate\":"<<result.temporary_bytes
       <<",\"node_size_bytes\":"<<sizeof(MultiSAM::Node)
       <<",\n\"original\":{";write_automaton_metrics(out,original);
    out<<",\"plan\":{";write_planner_metrics(out,original_plan);
    out<<"}},\n\"minimal\":{";write_automaton_metrics(out,minimum);
    out<<",\"plan\":{";write_planner_metrics(out,minimum_plan);
    out<<"}},\n\"validation\":{\"all_state_exact_simulation_certificate\":true"
       <<",\"literal_membership_and_before_after_patterns\":"<<patterns.size()
       <<",\"planner_objective_nonincreasing\":true}"
       <<",\n\"rss_high_water_marks_bytes\":{\"after_sam\":"<<sam_peak
       <<",\"after_original_plan\":"<<original_plan_peak
       <<",\"after_minimization\":"<<minimum_peak<<",\"final\":"<<peak_rss()<<"}"
       <<",\n\"graph_bytes\":null,\"index_file_bytes\":null\n}\n";
    check(bool(out),"analysis output write failed");
    std::cerr<<"Analysis saved: "<<output<<'\n';return 0;
}

static int analyze_plans(int argc,char** argv,bool minimize=true) {
    check(argc>=4 && argc<=7,
          "Usage: surf analyze-plans STRINGS.txt OUTPUT.json [T ALPHA LIMIT] (LIMIT=0: all)");
    std::string input=argv[2],output=argv[3];require_distinct(input,output);
    uint32_t threshold=argc>4?u32(argv[4]):200;
    double alpha=argc>5?ratio(argv[5]):0.3;
    uint32_t limit=argc>6?u32(argv[6]):0;
    auto strings=read_strings(input,limit?size_t(limit):SIZE_MAX);
    check(!strings.empty() && strings.size()<=UINT32_MAX,"invalid string dataset size");
    uint64_t characters=0;for(const auto& s:strings)characters+=s.size();
    std::cerr<<"Building automaton for planner comparison: "<<strings.size()<<" strings...\n";
    double start=now();MultiSAM sam;sam.build(strings);double sam_s=now()-start;
    auto original=automaton_metrics(sam,threshold);double minimize_s=0;
    if(minimize)minimize_s=sam.minimize_outputs(true).seconds;
    auto metrics=automaton_metrics(sam,threshold);
    std::cerr<<"Planning the same "<<metrics.states<<" states with both reuse rules...\n";
    auto parent=analyze_plan(sam,threshold,alpha,study::ReuseMode::ParentOnly);
    auto ancestor=analyze_plan(sam,threshold,alpha,study::ReuseMode::Ancestor);
    check(ancestor.objective<=parent.objective,"ancestor relaxation increased the DP optimum");
    uint64_t saved=parent.objective-ancestor.objective;
    prepare_output(output);std::ofstream out(output);check(bool(out),"cannot open planner comparison");
    out<<std::setprecision(12)<<"{\n\"analysis\":\"exact_planner_comparison_strings_only\",\"index_format\":3"
       <<",\"automaton\":\""<<(minimize?"output_minimal":"original_endpos")<<"\""
       <<",\"n\":"<<strings.size()<<",\"total_characters\":"<<characters
       <<",\"threshold\":"<<threshold<<",\"alpha\":"<<alpha
       <<",\"sam_build_seconds\":"<<sam_s<<",\"minimization_seconds\":"<<minimize_s
       <<",\"original_states\":"<<original.states
       <<",\"planner_cost_model\":\"sum_of_physical_path_anchor_cardinalities\""
       <<",\"path_compression\":\"adjacent_retained_nodes_only\""
       <<",\n\"shared_automaton\":{";write_automaton_metrics(out,metrics);
    out<<"},\n\"parent_only\":{";write_planner_metrics(out,parent);
    out<<"},\n\"nearest_ancestor\":{";write_planner_metrics(out,ancestor);
    out<<"},\n\"saved_graph_vertex_replicas\":"<<saved
       <<",\"objective_reduction_fraction\":"<<(parent.objective?double(saved)/double(parent.objective):0)
       <<",\"fixed_index_bytes_saved\":0"
       <<",\"validation\":{\"both_plans_structurally_valid\":true,\"objective_nonincreasing\":true"
       <<",\"sam_minimality_certificate\":"<<(minimize?"true":"false")<<"}"
       <<",\"peak_rss_bytes\":"<<peak_rss()
       <<",\"graph_bytes\":null,\"index_file_bytes\":null\n}\n";
    check(bool(out),"planner comparison write failed");
    std::cerr<<"Parent-only "<<parent.objective<<", ancestor "<<ancestor.objective
             <<", saved "<<saved<<" replicas. Saved: "<<output<<'\n';return 0;
}

static int search_file(int argc,char** argv) {
    omp_set_dynamic(0);omp_set_num_threads(1);
    check(argc>=9 && argc<=10,
          "Usage: surf search DATA INDEX QUERIES.fvecs PATTERNS.txt OUTPUT.csv K EF [META.json]");
    std::string dir=argv[2],output=argv[6];
    std::string meta_path=argc>9?argv[9]:output+".json";
    require_distinct(output,meta_path);
    for(const std::string& path:{dir+"/base.fvecs",dir+"/base.txt",std::string(argv[3]),
                                std::string(argv[4]),std::string(argv[5])}) {
        require_distinct(output,path);require_distinct(meta_path,path);
    }
    uint32_t k=u32(argv[7]),ef=u32(argv[8]);check(ef>0,"ef must be positive");
    Matrix a=read_fvecs(dir+"/base.fvecs"),q=read_fvecs(argv[4]);
    auto strings=read_strings(dir+"/base.txt"),patterns=read_strings(argv[5]);
    check(q.d==a.d && q.n==patterns.size(),"query shapes mismatch");
    Index index(a,strings);index.load(argv[3]);
    prepare_output(output);prepare_output(meta_path);
    std::ofstream out(output);check(bool(out),"cannot open search output");
    out<<std::setprecision(9)<<"query_id,rank,object_id,squared_l2\n";
    uint64_t empty=0;
    for(size_t i=0;i<q.n;++i) {
        auto ids=index.query(q.row(i),patterns[i],k,ef);empty+=ids.empty();
        for(size_t j=0;j<ids.size();++j)
            out<<i<<','<<j+1<<','<<ids[j]<<','<<l2(q.row(i),a.row(ids[j]),a.d)<<'\n';
    }
    check(bool(out),"search output write failed");
    std::ofstream stats(meta_path);check(bool(stats),"cannot open search metadata");
    stats<<"{\"queries\":"<<q.n<<",\"empty_results\":"<<empty
         <<",\"k\":"<<k<<",\"ef\":"<<ef<<",\"query_threads\":1}\n";
    check(bool(stats),"search metadata write failed");
    return 0;
}

static void usage() {
    std::cout
        <<"SURF / ComSURF -- output-minimal SAM and exact ancestor-reuse DP\n\n"
        <<"Build ComSURF with nearest-retained-ancestor reuse (T=200, M=32, EFC=256, SEED=100, ALPHA=0.3):\n"
        <<"  surf build DATA OUTPUT.sfi [T M EFC SEED ALPHA [META.json]]\n\n"
        <<"Build uncompressed SURF (default M=32, EFC=256, SEED=100):\n"
        <<"  surf build-surf DATA OUTPUT.sfi [M EFC SEED [META.json]]\n\n"
        <<"Both commands use the output-minimal automaton. Original controls:\n"
        <<"  surf build-original DATA OUTPUT.sfi [T M EFC SEED ALPHA [META.json]]\n"
        <<"  surf build-surf-original DATA OUTPUT.sfi [M EFC SEED [META.json]]\n\n"
        <<"Original direct-parent reuse controls (same arguments as build):\n"
        <<"  surf build-parent DATA OUTPUT.sfi [T M EFC SEED ALPHA [META.json]]\n"
        <<"  surf build-parent-original DATA OUTPUT.sfi [T M EFC SEED ALPHA [META.json]]\n\n"
        <<"All build commands accept --threads=N (or --threads N). N=0 is automatic.\n"
        <<"Default: SURF_BUILD_THREADS if set, otherwise available CPUs respecting\n"
        <<"OpenMP limits, affinity and visible cgroup quotas. Physical paths build in\n"
        <<"parallel; each path's insertion/history order is unchanged. Queries use one thread.\n\n"
        <<"Compare both reuse rules on exactly the same automaton, without vectors:\n"
        <<"  surf analyze-plans STRINGS.txt OUTPUT.json [T ALPHA LIMIT]\n"
        <<"  surf analyze-plans-original STRINGS.txt OUTPUT.json [T ALPHA LIMIT]\n\n"
        <<"Compare full automaton and planner sizes without base vectors:\n"
        <<"  surf analyze STRINGS.txt OUTPUT.json [T ALPHA LIMIT PATTERNS.txt]\n"
        <<"  surf analyze-parent STRINGS.txt OUTPUT.json [T ALPHA LIMIT PATTERNS.txt]\n"
        <<"  LIMIT=0 uses all strings; optional patterns receive exact membership checks.\n\n"
        <<"Query either index:\n"
        <<"  surf search DATA INDEX QUERIES.fvecs PATTERNS.txt OUTPUT.csv K EF [META.json]\n\n"
        <<"DATA contains base.fvecs and base.txt with matching row order.\n"
        <<"Queries use case-sensitive literal substring matching; an empty pattern matches all objects.\n"
        <<"Parent-only and ancestor-reuse indexes share the existing v3 format.\n";
}

int main(int argc,char** argv) {
    try {
        if(argc<2 || std::string(argv[1])=="--help" || std::string(argv[1])=="help") {
            usage();return 0;
        }
        std::string command=argv[1];
        if(command=="build")return build(argc,argv,false,true);
        if(command=="build-original")return build(argc,argv,false,false);
        if(command=="build-parent")return build(argc,argv,false,true,study::ReuseMode::ParentOnly);
        if(command=="build-parent-original")return build(argc,argv,false,false,study::ReuseMode::ParentOnly);
        if(command=="build-surf")return build(argc,argv,true,true);
        if(command=="build-surf-original")return build(argc,argv,true,false);
        if(command=="analyze")return analyze(argc,argv);
        if(command=="analyze-parent")return analyze(argc,argv,study::ReuseMode::ParentOnly);
        if(command=="analyze-plans")return analyze_plans(argc,argv,true);
        if(command=="analyze-plans-original")return analyze_plans(argc,argv,false);
        if(command=="search")return search_file(argc,argv);
        throw std::runtime_error("unknown command; use --help");
    } catch(const std::exception& e) {
        std::cerr<<"ERROR: "<<e.what()<<'\n';return 1;
    }
}
