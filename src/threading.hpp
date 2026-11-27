#pragma once
#include "binary.hpp"
#include <omp.h>
#include <filesystem>
#include <sstream>
#include <thread>
#ifdef __linux__
#include <sched.h>
#endif

namespace surfopt {
inline void cap_cpu_quota(uint32_t& available,const std::filesystem::path& directory,
                          bool unified) {
    uint64_t quota=0,period=0;
    if(unified) {
        std::ifstream in(directory/"cpu.max");std::string value;
        if(!(in>>value>>period) || value=="max")return;
        std::istringstream number(value);if(!(number>>quota))return;
    } else {
        int64_t signed_quota=0;
        std::ifstream q(directory/"cpu.cfs_quota_us"),p(directory/"cpu.cfs_period_us");
        if(!(q>>signed_quota) || !(p>>period) || signed_quota<=0)return;
        quota=uint64_t(signed_quota);
    }
    if(quota && period) {
        const uint64_t cpus=quota/period+(quota%period!=0);
        available=uint32_t(std::min<uint64_t>(available,std::max<uint64_t>(1,cpus)));
    }
}

inline uint32_t automatic_build_threads() {
    uint32_t available=uint32_t(std::max(1,omp_get_num_procs()));
    available=std::min(available,uint32_t(std::max(1,omp_get_max_threads())));
    const uint32_t hardware=std::thread::hardware_concurrency();
    if(hardware)available=std::min(available,hardware);
#ifdef __linux__
    cpu_set_t affinity;CPU_ZERO(&affinity);
    if(sched_getaffinity(0,sizeof(affinity),&affinity)==0) {
        const int cpus=CPU_COUNT(&affinity);
        if(cpus>0)available=std::min(available,uint32_t(cpus));
    }
    cap_cpu_quota(available,"/sys/fs/cgroup",true);
    cap_cpu_quota(available,"/sys/fs/cgroup/cpu",false);
    cap_cpu_quota(available,"/sys/fs/cgroup/cpu,cpuacct",false);
    std::ifstream groups("/proc/self/cgroup");std::string line;
    while(std::getline(groups,line)) {
        const size_t first=line.find(':'),second=line.find(':',first==std::string::npos?first:first+1);
        if(first==std::string::npos || second==std::string::npos)continue;
        const std::string controllers=line.substr(first+1,second-first-1);
        const bool unified=controllers.empty();
        if(!unified && (","+controllers+",").find(",cpu,")==std::string::npos)continue;
        const std::filesystem::path relative=std::filesystem::path(line.substr(second+1)).relative_path();
        const std::vector<std::filesystem::path> roots=unified
            ?std::vector<std::filesystem::path>{"/sys/fs/cgroup"}
            :std::vector<std::filesystem::path>{"/sys/fs/cgroup/cpu","/sys/fs/cgroup/cpu,cpuacct"};
        for(const auto& root:roots) {
            auto directory=(root/relative).lexically_normal();
            const std::string prefix=root.string()+"/";
            if(directory!=root && directory.string().compare(0,prefix.size(),prefix)!=0)continue;
            while(true) {
                cap_cpu_quota(available,directory,unified);
                if(directory==root || directory==directory.parent_path())break;
                directory=directory.parent_path();
            }
        }
    }
#endif
    return std::max<uint32_t>(1,available);
}
}
