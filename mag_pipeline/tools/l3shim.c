/* LD_PRELOAD library for qc.run_checkm2 (adopted by Andrew 2026-12-30 ~7:07 PM CST; analysis/ff_parity/diamond_ff_2026-12-29):
   sysconf(_SC_LEVEL3_CACHE_SIZE) returns L3SHIM_BYTES when that variable is set. DIAMOND 2.1.11 reads the L3 size only
   there (util/system/system.cpp l3_cache_size(), used by use_query_index() in run/double_indexed.cpp) to choose between
   the query-indexed and the double-indexed search, which find partly different best hits; pinned to FM's 16 MB, every
   machine makes FM's choice. Every other sysconf call goes to libc.
   Build (qc.l3shim_library does it): gcc -O2 -shared -fPIC -o l3shim.so l3shim.c -ldl */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdlib.h>
#include <unistd.h>
long sysconf(int name) {
    static long (*real)(int) = 0;
    if (!real) real = (long (*)(int))dlsym(RTLD_NEXT, "sysconf");
    if (name == _SC_LEVEL3_CACHE_SIZE) {
        const char *v = getenv("L3SHIM_BYTES");
        if (v) return atol(v);
    }
    return real(name);
}
