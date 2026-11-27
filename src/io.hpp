#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <utility>
#include <vector>

namespace study {
using Id = uint32_t;
using Hit = std::pair<float,Id>;
inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
inline size_t peak_rss() { rusage x{}; getrusage(RUSAGE_SELF,&x);return size_t(x.ru_maxrss)*1024; }
struct Matrix {
    size_t n=0,d=0; std::vector<float> x;
    const float* row(size_t i) const { return x.data()+i*d; }
};
inline Matrix read_fvecs(const std::string& file) {
    std::ifstream f(file,std::ios::binary|std::ios::ate);
    if(!f) throw std::runtime_error("cannot open "+file);
    size_t bytes=size_t(f.tellg()); f.seekg(0); int32_t d=0;f.read((char*)&d,4);
    if(d<=0||d>1000000||bytes%(4*(size_t(d)+1))) throw std::runtime_error("malformed fvecs: "+file);
    Matrix a;a.d=d;a.n=bytes/(4*(size_t(d)+1)); a.x.resize(a.n*a.d);f.seekg(0);
    for(size_t i=0;i<a.n;++i) {int32_t dd;f.read((char*)&dd,4);if(dd!=d)throw std::runtime_error("mixed fvec dimensions");f.read((char*)a.x.data()+i*d*4,d*4);}
    if(!f)throw std::runtime_error("truncated fvecs");
    for(float v:a.x)if(!std::isfinite(v))throw std::runtime_error("nonfinite vector");
    return a;
}
inline std::vector<std::string> read_strings(const std::string& file,size_t limit=SIZE_MAX) {
    std::ifstream f(file);if(!f)throw std::runtime_error("cannot open "+file);
    std::vector<std::string>a;std::string s;
    while(a.size()<limit&&std::getline(f,s)){if(!s.empty()&&s.back()=='\r')s.pop_back();a.push_back(s);}return a;
}
inline float l2(const float*a,const float*b,size_t d) {float r=0;for(size_t j=0;j<d;++j){float z=a[j]-b[j];r+=z*z;}return r;}
inline std::vector<Hit> exact_ids(const Matrix& a,const float*q,const std::vector<Id>& ids,size_t k) {
    if(!k||ids.empty())return {};
    std::priority_queue<Hit> h;
    for(Id id:ids){Hit z(l2(q,a.row(id),a.d),id);if(h.size()<k)h.push(z);else if(z<h.top()){h.pop();h.push(z);}}
    std::vector<Hit> out(h.size());for(size_t j=out.size();j;){out[--j]=h.top();h.pop();}return out;
}
inline std::vector<Hit> exact_filtered(const Matrix&a,const std::vector<std::string>&s,const float*q,const std::string&p,size_t k) {
    std::vector<Id> ids;for(size_t j=0;j<s.size();++j)if(s[j].find(p)!=std::string::npos)ids.push_back(Id(j));return exact_ids(a,q,ids,k);
}
inline std::vector<Id> ids_only(const std::vector<Hit>&x){std::vector<Id>r;for(const Hit&h:x)r.push_back(h.second);return r;}
}
