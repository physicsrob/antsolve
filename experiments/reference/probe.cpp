// Research-only phase counters and array snapshots for one pinned PyNEC wheel.
// No public ABI. Offsets below were obtained from the wheel's own DWARF types.
// Load before importing PyNEC in a dedicated single-threaded Python process.
#include <chrono>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <vector>

using Complex = std::complex<double>;
using Clock = std::chrono::steady_clock;
static void *engine;
static bool capture;
// For the separated-environment experiment only. Solve callback must replace
// the coefficients in place. The skipped upper left block is never read.
using Solver = int (*)(long,Complex*,Complex*);
static Solver replace_solve;
static long skip;
static Complex *system_matrix;
extern "C" void use_solver(Solver f,long env){
    if (env<0 || (env&&!f)) std::abort();
    replace_solve=f; skip=env; system_matrix=nullptr;
}
enum Phase {Ground, Assembly, Factor, Backsolve, Pattern, Basis, Count};
static double times[Count];
static long calls[Count];
static std::vector<Complex> matrix, rhs, coeff;
static std::vector<double> basis, geom;
static double wavelength;
static long n;
static void check(bool ok) {
    if (!ok) { std::fputs("Unexpected PyNEC ABI or unsupported model\n", stderr); std::abort(); }
}
template<class T> static T read_at(void* obj, int offset) {
    T value;
    std::memcpy(&value, static_cast<char*>(obj)+offset, sizeof(T));
    return value;
}
template<class T> static T *data(void *obj, int offset, long size) {
    check(read_at<long>(obj,offset) >= size);
    auto ptr = read_at<T*>(obj,offset+(read_at<bool>(obj,offset+64) ? 40 : 56));
    check(ptr != nullptr);
    return ptr;
}
template<class T> static T symbol(const char *name) {
    auto f = reinterpret_cast<T>(dlsym(engine,name));
    check(f!=nullptr);
    return f;
}
extern "C" void start_probe(const char *path, int snapshot) {
    if (!engine) engine = dlopen(path, RTLD_NOW | RTLD_NOLOAD);
    check(engine != nullptr);
    capture = snapshot;
    for(int i=0;i<Count;++i){times[i]=0; calls[i]=0;}
    n=0;
    matrix.clear(); rhs.clear(); coeff.clear(); basis.clear(); geom.clear();
}
extern "C" double inspect_time(int phase){return times[phase];}
extern "C" long inspect_calls(int phase){return calls[phase];}
extern "C" long inspect_n(){return n;}
extern "C" double inspect_lambda(){return wavelength;}
extern "C" long copy_out(int which, void* output, long bytes) {
    auto copy=[&](auto& v) {
        if (bytes != long(v.size()*sizeof(v[0]))) return -1L;
        std::memcpy(output,v.data(),bytes);
        return bytes;
    };
    switch(which){
        case 0: return copy(matrix);
        case 1: return copy(rhs);
        case 2: return copy(coeff);
        case 3: return copy(basis);
        case 4: return copy(geom);
        default: return -1;
    }
}
struct Timer{
    int phase;
    Clock::time_point t0;
    explicit Timer(int p):phase(p),t0(Clock::now()){}
    ~Timer(){times[phase]+=std::chrono::duration<double>(Clock::now()-t0).count(); ++calls[phase];}
};
#define HOOK(name, args) extern "C" void name args
#define BIND(name) static auto orig = symbol<decltype(&name)>(#name)
HOOK(_ZN10nec_ground29calculate_antenna_environmentER13c_ground_waved,(void* self,void* wave,double f)){
    BIND(_ZN10nec_ground29calculate_antenna_environmentER13c_ground_waved);
    Timer t(Ground); orig(self,wave,f);
}
HOOK(_ZN11nec_context5cmsetElR10safe_arrayISt7complexIdEEd,(void* self,long dim,void* arr,double r)){
    BIND(_ZN11nec_context5cmsetElR10safe_arrayISt7complexIdEEd);
    n=dim;
    if(capture){
        auto g=read_at<void*>(self,1760);
        check(n>0 && read_at<long>(g,0)==n && read_at<long>(g,880)==0);
        wavelength=read_at<double>(self,2608);
        geom.clear();
        for(int off:{88,160,232,304,376,664,736,808}){
            auto p=data<double>(g,off,n);
            geom.insert(geom.end(),p,p+n);
        }
        for(int off:{1696,1768}){
            auto p=data<int>(g,off,n);
            geom.insert(geom.end(),p,p+n);
        }
        basis.reserve(20*n); // sparse rows (source, unknown, A,B,C) are appended below
        basis.clear();
    }
    Timer t(Assembly); orig(self,dim,arr,r);
}
HOOK(_ZN10c_geometry4trioEi,(void* g,int j)){
    BIND(_ZN10c_geometry4trioEi);
    {Timer t(Basis); orig(g,j);}
    if(capture){
        auto count=read_at<int>(g,1840);
        auto ix=data<int>(g,1856,count);
        auto a=data<double>(g,1928,count),b=data<double>(g,2000,count),c=data<double>(g,2072,count);
        for(int k=0;k<count;k++) basis.insert(basis.end(),{double(j),double(ix[k]),a[k],b[k],c[k]});
    }
}
extern "C" long inspect_basis(){return basis.size()/5;}
HOOK(_Z6factrsR15nec_output_filellR10safe_arrayISt7complexIdEERS1_IiE,(void* out,long a,long b,void* arr,void* ip)){
    BIND(_Z6factrsR15nec_output_filellR10safe_arrayISt7complexIdEERS1_IiE);
    if(capture){
        check(a==n && b==n);
        auto p=data<Complex>(arr,0,n*n);
        matrix.assign(p,p+n*n);
    }
    if (replace_solve) {
        check(a==n && b==n && !capture);
        system_matrix=data<Complex>(arr,0,n*n);
        return;
    }
    Timer t(Factor); orig(out,a,b,arr,ip);
}
HOOK(_Z5solvelR10safe_arrayISt7complexIdEERS_IiES3_l,(long size,void* arr,void* ip,void* b,long dim)){
    BIND(_Z5solvelR10safe_arrayISt7complexIdEERS_IiES3_l);
    if(capture && size==n){auto p=data<Complex>(b,0,n);rhs.assign(p,p+n);}
    if(replace_solve) {
        check(size==n && dim==n && system_matrix && !capture);
        Timer t(Backsolve);
        check(replace_solve(n,system_matrix,data<Complex>(b,0,n))==0);
        return;
    }
    {Timer t(Backsolve); orig(size,arr,ip,b,dim);}
    if(capture && size==n){auto p=data<Complex>(b,0,n);coeff.assign(p,p+n);}
}
HOOK(_ZN21nec_radiation_pattern7analyzeEP11nec_context,(void* pat,void* ctx)){
    BIND(_ZN21nec_radiation_pattern7analyzeEP11nec_context);
    Timer t(Pattern); orig(pat,ctx);
}
HOOK(_ZN11nec_context4cmwwEiiiR10safe_arrayISt7complexIdEElS4_li,
     (void* self,int j,int first,int last,void* arr,long nr,void* other,long nw,int mode)){
    BIND(_ZN11nec_context4cmwwEiiiR10safe_arrayISt7complexIdEElS4_li);
    if(!skip){
        orig(self,j,first,last,arr,nr,other,nw,mode);
        return;
    }
    check(first==1 && last==n && n==nr && mode==1 && skip<n && arr==other);
    auto g=read_at<void*>(self,1760);
    check(read_at<long>(g,0)==n && read_at<long>(g,880)==0);
    int count=read_at<int>(g,1840);
    auto ix=data<int>(g,1856,count);
    for(int k=0;k<count;++k) check((ix[k]<=skip)==(j<=skip));
    if (j>skip){
        orig(self,j,first,last,arr,nr,other,nw,mode);
        return;
    }
    // cmww numbers its observation rows from zero, even when first > 1.
    // Create an ABI-specific, non-owning view of the suffix of this matrix.
    // No change is made to the owning safe_array object.
    alignas(16) unsigned char view[72]={};
    long length=(n-skip)*n;
    auto ptr=data<Complex>(arr,0,n*n)+skip*n;
    std::memcpy(view,&length,8);
    std::memcpy(view+56,&ptr,8);
    orig(self,j,skip+1,last,view,nr,view,nw,mode);
}
