#pragma once
#include "io.hpp"
#include <cstring>
#include <type_traits>
namespace surfopt {
using namespace study;
inline void little_endian() { const uint16_t x=1; if(*reinterpret_cast<const uint8_t*>(&x)!=1) throw std::runtime_error("little-endian host required"); }
template<class T> inline void put(std::ostream& o,T v) { static_assert(std::is_arithmetic<T>::value,"POD"); o.write(reinterpret_cast<const char*>(&v),sizeof(v)); if(!o) throw std::runtime_error("binary write failed"); }
template<class T> inline T get(std::istream& in) { T v{};in.read(reinterpret_cast<char*>(&v),sizeof(v));if(!in)throw std::runtime_error("truncated binary stream");return v; }
template<class T> inline void putvec(std::ostream&o,const std::vector<T>& a) {put<uint64_t>(o,a.size()); if(!a.empty())o.write(reinterpret_cast<const char*>(a.data()),a.size()*sizeof(T));if(!o)throw std::runtime_error("binary vector write failed");}
template<class T> inline std::vector<T> getvec(std::istream& in) { uint64_t n=get<uint64_t>(in); auto at=in.tellg();in.seekg(0,std::ios::end);auto end=in.tellg();in.seekg(at);if(at<0||end<at||n>uint64_t(end-at)/sizeof(T)||n>UINT32_MAX)throw std::runtime_error("invalid binary vector length");std::vector<T>a(static_cast<size_t>(n));if(n)in.read(reinterpret_cast<char*>(a.data()),n*sizeof(T));if(!in)throw std::runtime_error("truncated binary vector");return a; }
inline uint64_t hash_bytes(const void* data,size_t n,uint64_t h=1469598103934665603ULL){auto p=static_cast<const unsigned char*>(data);for(size_t i=0;i<n;++i){h^=p[i];h*=1099511628211ULL;}return h;}
inline uint64_t data_hash(const Matrix& a,const std::vector<std::string>& s){uint64_t h=hash_bytes(a.x.data(),a.x.size()*4);for(const auto&z:s){uint64_t n=z.size();h=hash_bytes(&n,8,h);h=hash_bytes(z.data(),z.size(),h);}return h;}
inline unsigned bits_needed(uint64_t maxvalue){unsigned r=0;do{++r;maxvalue>>=1;}while(maxvalue);return r;}
inline void check(bool ok,const char*msg){if(!ok)throw std::runtime_error(msg);}
}
