#include "common.hpp"
#include "short.hpp"
#include "long.hpp"
int main(int argc,char**argv){
    if(argc!=4) return 2;
    started=omp_get_wtime(); threads=max(1,atoi(argv[3])); omp_set_num_threads(threads);
    init_dna(); work=fs::current_path();
    try {
        Output out(argv[2]);
        auto jobs=manifest(argv[1]);
        vector<Job> pe;
        for(auto &j:jobs){
            if(j.tech=="illumina") pe.push_back(j);
            else if(j.tech!="hifi" && j.tech!="ont") throw runtime_error("unsupported technology");
        }
        if(!pe.empty()) shortreads::assemble(pe,out);
        for(string t:{"hifi","ont"}){
            vector<string> paths;
            for(auto &j:jobs) if(j.tech==t) for(auto &s:j.paths) paths.push_back(s);
            if(!paths.empty()) longreads::assemble(paths,t=="ont",out);
        }
        out.f.flush(); if(!out.f) throw runtime_error("output write failed");
        logmsg("%lu contigs, %lu bases",out.count,out.bases);
    }catch(exception& e){cerr<<"rill: "<<e.what()<<endl;return 1;}
}
