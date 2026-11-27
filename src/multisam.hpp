#pragma once
#include "io.hpp"
namespace study {
class MultiSAM {
public:
    struct Node { int len=0,link=-1,last_doc=-1,minlen=0;std::vector<std::pair<unsigned char,int>> next;std::vector<Id> ids; };
    struct MinimizationStats {
        size_t original_states=0,minimized_states=0;
        size_t original_transitions=0,minimized_transitions=0;
        size_t original_postings=0,minimized_postings=0;
        size_t original_bytes=0,minimized_bytes=0;
        size_t temporary_bytes=0;
        double seconds=0;
    };
    std::vector<Node> st;
    MultiSAM(){st.emplace_back();}
    int next(int u,unsigned char c)const{for(const auto&e:st[u].next)if(e.first==c)return e.second;return -1;}
    void setnext(int u,unsigned char c,int v){require_mutable();for(auto&e:st[u].next)if(e.first==c){e.second=v;return;}st[u].next.push_back({c,v});}
    int clone(int q,int len){require_mutable();check_state_room();Node c=st[q];c.len=len;c.minlen=c.link<0?0:st[c.link].len+1;st.push_back(std::move(c));return int(st.size())-1;}
    int extend(int last,unsigned char c){
        require_mutable();
        int old=next(last,c);
        if(old!=-1){if(st[old].len==st[last].len+1)return old;
            int cl=clone(old,st[last].len+1);int p=last;
            while(p!=-1&&next(p,c)==old){setnext(p,c,cl);p=st[p].link;}st[old].link=cl;st[old].minlen=st[cl].len+1;return cl;
        }
        check_state_room();
        int cur=int(st.size());st.emplace_back();st[cur].len=st[last].len+1;int p=last;
        while(p!=-1&&next(p,c)==-1){setnext(p,c,cur);p=st[p].link;}
        if(p==-1)st[cur].link=0;
        else {int q=next(p,c);if(st[q].len==st[p].len+1)st[cur].link=q;
              else {int cl=clone(q,st[p].len+1);st[q].link=st[cur].link=cl;
                    st[q].minlen=st[cl].len+1;
                    while(p!=-1&&next(p,c)==q){setnext(p,c,cl);p=st[p].link;}}}
        st[cur].minlen=st[st[cur].link].len+1;
        return cur;
    }
    void add(Id id,const std::string&s){
        require_mutable();
        if(id>Id(std::numeric_limits<int>::max()) || int64_t(id)<=last_added_id_)
            throw std::invalid_argument("MultiSAM requires unique, increasing document IDs");
        if(s.size()>size_t(std::numeric_limits<int>::max()))
            throw std::length_error("MultiSAM document is too long");
        int last=0;std::vector<int> touched;touched.reserve(s.size()+1);touched.push_back(0);
        for(unsigned char c:s){last=extend(last,c);touched.push_back(last);}
        // Append the document only after all splits for this string are known.
        for(int u:touched)while(u!=-1&&st[u].last_doc!=int(id)){
            st[u].last_doc=int(id);st[u].ids.push_back(id);u=st[u].link;
        }
        last_added_id_=id;
    }
    void build(const std::vector<std::string>&s){
        if(s.size()>size_t(std::numeric_limits<int>::max()))throw std::length_error("too many MultiSAM documents");
        minimized_=false;last_added_id_=-1;st.clear();st.emplace_back();for(size_t i=0;i<s.size();++i)add(Id(i),s[i]);
    }
    int query(const std::string&p)const{int u=0;for(unsigned char c:p){u=next(u,c);if(u<0)return -1;}return u;}
    bool outputs_minimized()const{return minimized_;}
    size_t transitions()const{size_t n=0;for(const auto&s:st)n+=s.next.size();return n;}
    size_t postings()const{size_t n=0;for(const auto&s:st)n+=s.ids.size();return n;}
    size_t bytes()const{size_t n=st.capacity()*sizeof(Node);for(const auto&s:st)n+=s.ids.capacity()*sizeof(Id)+s.next.capacity()*sizeof(std::pair<unsigned char,int>);return n;}

    MinimizationStats minimize_outputs(bool verify=false,std::vector<int>* old_to_new=nullptr){
        double start=now();MinimizationStats stats;
        const size_t n=st.size();
        if(!n || n>size_t(std::numeric_limits<int>::max()))throw std::runtime_error("invalid MultiSAM state count");
        stats.original_states=n;stats.original_transitions=transitions();
        stats.original_postings=postings();stats.original_bytes=bytes();
        if(minimized_){
            if(old_to_new){old_to_new->resize(n);std::iota(old_to_new->begin(),old_to_new->end(),0);}
            stats.minimized_states=n;stats.minimized_transitions=stats.original_transitions;
            stats.minimized_postings=stats.original_postings;stats.minimized_bytes=stats.original_bytes;
            stats.seconds=now()-start;return stats;
        }

        int maxlen=0;
        for(size_t u=0;u<n;++u){
            Node& node=st[u];
            if(node.len<0 || (u==0?(node.len!=0 || node.link!=-1):
                (node.link<0 || size_t(node.link)>=n || st[node.link].len>=node.len)))
                throw std::runtime_error("invalid pre-minimization suffix-link tree");
            maxlen=std::max(maxlen,node.len);
            std::sort(node.next.begin(),node.next.end());
            for(size_t j=0;j<node.next.size();++j){
                int v=node.next[j].second;
                if(v<0 || size_t(v)>=n || st[v].len<=node.len ||
                   (j && node.next[j-1].first==node.next[j].first))
                    throw std::runtime_error("invalid pre-minimization character DAG");
            }
        }

        std::vector<int> order(n),counts(size_t(maxlen)+1,0);
        stats.temporary_bytes=(order.capacity()+counts.capacity())*sizeof(int);
        for(const Node& node:st)++counts[node.len];
        for(size_t j=1;j<counts.size();++j)counts[j]+=counts[j-1];
        for(size_t u=n;u;) {--u;order[--counts[st[u].len]]=int(u);}
        std::vector<int>().swap(counts);

        std::vector<int> cls(n,-1);
        size_t buckets=1,needed=n+n/3+1;
        while(buckets<needed){
            if(buckets>std::numeric_limits<size_t>::max()/2)throw std::length_error("MultiSAM signature table overflow");
            buckets*=2;
        }
        std::vector<int> table(buckets,-1);
        stats.temporary_bytes=std::max(stats.temporary_bytes,
            (order.capacity()+cls.capacity()+table.capacity())*sizeof(int));
        const size_t mask=buckets-1;
        size_t classes=0;
        for(size_t k=n;k;){
            int u=order[--k];const Node& node=st[u];
            uint64_t h=1469598103934665603ULL;
            hash_word(h,node.ids.size());
            for(size_t j=0;j<node.ids.size();++j){
                if(j && node.ids[j-1]>=node.ids[j])
                    throw std::runtime_error("MultiSAM posting lists must be sorted and unique");
                hash_word(h,node.ids[j]);
            }
            hash_word(h,node.next.size());
            for(const auto& edge:node.next){
                if(cls[edge.second]<0)throw std::runtime_error("MultiSAM topological order failure");
                hash_word(h,(uint64_t(edge.first)<<32)|uint32_t(cls[edge.second]));
            }
            size_t at=size_t(mix(h))&mask;
            while(table[at]>=0 && !same_signature(u,table[at],cls))at=(at+1)&mask;
            if(table[at]<0){table[at]=u;++classes;}
            cls[u]=table[at];
        }
        if(cls[0]!=0)throw std::runtime_error("MultiSAM initial state cannot be merged");

        if(verify){
            for(size_t u=0;u<n;++u){
                if(!same_signature(int(u),cls[u],cls))throw std::runtime_error("MultiSAM quotient certificate failure");
                st[u].last_doc=-1;
            }
            size_t head=0,tail=1;order[0]=0;st[0].last_doc=0;
            while(head<tail){
                int u=order[head++];
                for(const auto& edge:st[u].next)if(st[edge.second].last_doc!=0){
                    st[edge.second].last_doc=0;order[tail++]=edge.second;
                }
            }
            if(tail!=n)throw std::runtime_error("unreachable MultiSAM state");
        }

        if(classes==n){
            if(old_to_new){old_to_new->resize(n);std::iota(old_to_new->begin(),old_to_new->end(),0);}
            minimized_=true;
            stats.minimized_states=n;stats.minimized_transitions=stats.original_transitions;
            stats.minimized_postings=stats.original_postings;stats.minimized_bytes=bytes();
            stats.seconds=now()-start;return stats;
        }

        for(size_t u=0;u<n;++u)if(cls[u]==int(u))st[u].last_doc=-2;
        for(size_t u=0;u<n;++u){
            int p=st[u].link,r=cls[u];
            if(p>=0 && cls[p]==r)continue;
            if(st[r].last_doc!=-2)throw std::runtime_error("output class is not a connected suffix-link chain");
            st[r].last_doc=p;st[r].minlen=p<0?0:st[p].len+1;
        }
        for(size_t u=0;u<n;++u)if(cls[u]==int(u) && st[u].last_doc==-2)
            throw std::runtime_error("missing contracted suffix-link parent");
        std::fill(order.begin(),order.end(),-1);
        size_t assigned=0;
        for(size_t u=0;u<n;++u)if(order[cls[u]]<0)order[cls[u]]=int(assigned++);
        if(assigned!=classes || order[0]!=0)throw std::runtime_error("MultiSAM class numbering failure");
        if(old_to_new){
            old_to_new->resize(n);
            for(size_t u=0;u<n;++u)(*old_to_new)[u]=order[cls[u]];
        }
        size_t write=0;
        for(size_t u=0;u<n;++u){
            int r=cls[u],dest=order[r];
            if(size_t(dest)<write){
                std::vector<Id>().swap(st[u].ids);
                std::vector<std::pair<unsigned char,int>>().swap(st[u].next);
                continue;
            }
            if(size_t(dest)!=write)throw std::runtime_error("MultiSAM compaction order failure");
            int max_length=st[r].len,min_length=st[r].minlen,parent=st[r].last_doc;
            Node& node=st[u];node.len=max_length;node.minlen=min_length;
            node.link=parent<0?-1:order[cls[parent]];node.last_doc=-1;
            for(auto& edge:node.next)edge.second=order[cls[edge.second]];
            if(u!=write)st[write]=std::move(node);
            ++write;
        }
        st.resize(write);minimized_=true;

        std::vector<int>().swap(table);std::vector<int>().swap(cls);std::vector<int>().swap(order);
        if(st.capacity()!=st.size()){
            stats.temporary_bytes=std::max(stats.temporary_bytes,st.size()*sizeof(Node));
            st.shrink_to_fit();
        }
        stats.minimized_states=st.size();stats.minimized_transitions=transitions();
        stats.minimized_postings=postings();stats.minimized_bytes=bytes();
        stats.seconds=now()-start;return stats;
    }

private:
    bool minimized_=false;
    int64_t last_added_id_=-1;
    void require_mutable()const{
        if(minimized_)throw std::logic_error("output-minimized MultiSAM is immutable; rebuild before adding documents");
    }
    void check_state_room()const{
        if(st.size()>=size_t(std::numeric_limits<int>::max()))throw std::length_error("too many MultiSAM states");
    }
    static void hash_word(uint64_t& h,uint64_t value){h^=value;h*=1099511628211ULL;}
    static uint64_t mix(uint64_t h){
        h^=h>>30;h*=0xbf58476d1ce4e5b9ULL;h^=h>>27;h*=0x94d049bb133111ebULL;return h^(h>>31);
    }
    bool same_signature(int u,int v,const std::vector<int>& cls)const{
        const Node& a=st[u];const Node& b=st[v];
        if(a.ids.size()!=b.ids.size() || a.next.size()!=b.next.size() || a.ids!=b.ids)return false;
        for(size_t j=0;j<a.next.size();++j)
            if(a.next[j].first!=b.next[j].first || cls[a.next[j].second]!=cls[b.next[j].second])return false;
        return true;
    }
};
}
