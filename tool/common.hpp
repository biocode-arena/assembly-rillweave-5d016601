#pragma once
#include <bits/stdc++.h>
#include <omp.h>
#include <unistd.h>
#include <sys/resource.h>
using namespace std;
using U=uint64_t;
using I=uint32_t;
using H=uint16_t;
using B=uint8_t;
namespace fs=std::filesystem;
static int threads;
static double started;
static fs::path work;
static void logmsg(const char* fmt,...){
    rusage ru; getrusage(RUSAGE_SELF,&ru);
    fprintf(stderr,"[%8.2fs %6.2f GiB peak] ", omp_get_wtime()-started,ru.ru_maxrss/1048576.);
    va_list args; va_start(args,fmt); vfprintf(stderr,fmt,args); va_end(args);
    fputc('\n',stderr);
}
template<class T> void release(T &a){ T().swap(a); }
static I nt[256];
static char comp[256];
static void init_dna(){
    fill(nt,nt+256,4);
    fill(comp,comp+256,'N');
    for(int i=0;i<4;i++){
        int c="ACGT"[i]; nt[c]=nt[c+32]=i; comp[c]=comp[c+32]="TGCA"[i];
    }
}
static inline U mix(U x){
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
static inline U revcode(U x, int k){
    x=~x;
    x= ((x&0x3333333333333333ULL)<<2) | ((x>>2)&0x3333333333333333ULL);
    x= ((x&0x0f0f0f0f0f0f0f0fULL)<<4) | ((x>>4)&0x0f0f0f0f0f0f0f0fULL);
    return __builtin_bswap64(x)>>(64-2*k);
}
static string rc(const string& a){
    string b(a.size(),'N');
    for(size_t i=0;i<a.size();i++) b[a.size()-1-i]=comp[(B)a[i]];
    return b;
}
static string unpack(U n, int k){
    string s(k,'A'); for(int j=k-1;j>=0;j--){s[j]="ACGT"[n&3]; n>>=2;} return s;
}
static vector<string> split(const string& s,char c){
    vector<string> a; istringstream r(s); string t;
    while(getline(r,t,c)) a.push_back(t);
    return a;
}
struct Job {string tech; vector<string> paths;};
static vector<Job> manifest(string path){
    ifstream f(path); if(!f) throw runtime_error("cannot open manifest "+path);
    string s; getline(f,s); vector<Job> v;
    while(getline(f,s)){
        if(!s.empty() && s.back()=='\r') s.pop_back();
        if(s.empty()) continue;
        auto fields=split(s,'\t');
        if(fields.size()<3) throw runtime_error("invalid manifest row");
        Job j{fields[1],split(fields[2],',')};
        for(auto &p:j.paths) p=(fs::path(path).parent_path()/p).string();
        v.push_back(j);
    }
    return v;
}
// Use the system gzip runtime directly. gzread also accepts plain files.
extern "C" {
void *gzopen(const char *,const char *);
int gzread(void *,void *,unsigned);
int gzbuffer(void *,unsigned);
int gzclose(void *);
}
struct Fastq {
    void* gz;
    vector<char> buf;
    size_t p=0,n=0;
    Fastq(const string& path):gz(gzopen(path.c_str(),"rb")),buf(1<<20){
        if(!gz) throw runtime_error("cannot open "+path);
        gzbuffer(gz,1<<18);
    }
    ~Fastq(){gzclose(gz);}
    bool line(string* dst){
        if(dst) dst->clear();
        bool partial=false;
        while(true){
            if(p==n){
                int z=gzread(gz,buf.data(),buf.size());
                if(z<0) throw runtime_error("gzip decoding failed");
                if(!z) return partial;
                n=z; p=0;
            }
            auto q=(char*)memchr(buf.data()+p,'\n',n-p);
            size_t end=q?q-buf.data():n;
            if(dst) dst->append(buf.data()+p,end-p);
            partial|=end>p;
            p=end;
            if(q){
                ++p;
                if(dst && !dst->empty() && dst->back()=='\r') dst->pop_back();
                return true;
            }
        }
    }
    bool read(string &seq,string *qual=nullptr){
        if(!line(nullptr)) return false;
        if(!line(&seq)||!line(nullptr)||!line(qual)) throw runtime_error("incomplete FASTQ record");
        if(qual && qual->size()!=seq.size()) throw runtime_error("invalid FASTQ quality length");
        return true;
    }
};
struct Output {
    ofstream f;
    U count=0,bases=0;
    Output(string s):f(s){ if(!f) throw runtime_error("cannot open output"); }
    void write(const string& s){
        if(s.size()<500) return;
        f<<">rill_"<<++count<<" len="<<s.size()<<'\n';
        bases+=s.size();
        for(size_t i=0;i<s.size();i+=100) f.write(s.data()+i,min<size_t>(100,s.size()-i)).put('\n');
    }
};
// Append in memory for small libraries. Switch to a private file for large runs.
struct Spool {
    vector<B> mem; FILE *f=nullptr; U pos=0,bytes=0;
    Spool()=default;
    Spool(const Spool&)=delete;
    ~Spool(){if(f) fclose(f);}
    void spill(){
        if(f) return;
        string path=(work/"rill-XXXXXX").string();
        int fd=mkstemp(path.data());
        if(fd<0) throw runtime_error("cannot create temporary file");
        unlink(path.c_str());
        f=fdopen(fd,"w+b");
        if(!f){::close(fd);throw runtime_error("cannot open temporary file");}
        if(!mem.empty() && fwrite(mem.data(),1,mem.size(),f)!=mem.size()) throw runtime_error("disk full");
        release(mem);
    }
    void append(const void* src,U sz,U limit=256ull<<20){
        if(!sz) return;
        if(!f && bytes+sz>limit) spill();
        if(f){
            if(fwrite(src,1,sz,f)!=sz) throw runtime_error("disk full");
        }else mem.insert(mem.end(),(const B*)src,(const B*)src+sz);
        bytes+=sz;
    }
    void rewind_all(){ if(f) rewind(f); pos=0;}
    void read(void* dst,U sz){
        if(!sz) return;
        if(pos+sz>bytes) throw runtime_error("temporary read past end");
        if(f){
            if(fread(dst,1,sz,f)!=sz) throw runtime_error("temporary read failed");
        }else memcpy(dst,mem.data()+pos,sz);
        pos+=sz;
    }
    void close(){if(f) fclose(f);f=nullptr;release(mem);bytes=pos=0;}
};
