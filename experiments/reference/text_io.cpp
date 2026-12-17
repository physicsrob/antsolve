// Research adapter to the existing geometry record parser and result
// formatting functions in precisely the Linux wheel pinned by probe.py.
// No symbol interposition. The SWIG object and its owner stay alive during use.
#include <cstring>
#include <dlfcn.h>
#include <sstream>

namespace {
template<class F> F resolve(const char* path, const char* name) {
    // A reference from the Python import keeps the module loaded.
    void* lib = dlopen(path, RTLD_NOW | RTLD_NOLOAD);
    if (!lib) return nullptr;
    auto fn = reinterpret_cast<F>(dlsym(lib, name));
    dlclose(lib);
    return fn;
}
}

extern "C" int parse_record(const char* path, void* geometry, const char* line,
                            char* key, int* i, double* f) {
    using Read = void(*)(void*, const char*, char*, int*, int*, double*, double*,
                        double*, double*, double*, double*, double*);
    auto call = resolve<Read>(path,
        "_ZN10c_geometry24parse_geometry_card_lineEPKcPcPiS3_PdS4_S4_S4_S4_S4_S4_");
    if (!call || !geometry) return -1;
    try {
        call(geometry, line, key, i, i+1, f, f+1, f+2, f+3, f+4, f+5, f+6);
        return 0;
    } catch (...) {
        return 1;
    }
}

extern "C" int write_section(const char* path, void* result, int which,
                             char* text, int count) {
    using Write = void(*)(void*, std::ostream&);
    const char* names[] = {
        "_ZN17nec_antenna_input13write_to_fileERSo",
        "_ZN22nec_structure_currents13write_to_fileERSo",
        "_ZN21nec_radiation_pattern13write_to_fileERSo"
    };
    if (!result || which < 0 || which >= 3 || count <= 0) return -1;
    auto call = resolve<Write>(path, names[which]);
    if (!call) return -2;
    try {
        std::ostringstream out;
        call(result, out);
        const auto s = out.str();
        if (s.size() >= static_cast<size_t>(count)) return -3;
        std::memcpy(text, s.c_str(), s.size()+1);
        return static_cast<int>(s.size());
    } catch (...) {
        return -4;
    }
}
