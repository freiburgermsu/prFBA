/* LD_PRELOAD shim for the DIAMOND FM/FF probe (PLAN.md step 5): sysconf(_SC_LEVEL3_CACHE_SIZE) returns L3SHIM_BYTES
   (DIAMOND 2.1.11 reads the L3 size only there: util/system/system.cpp l3_cache_size(), used by use_query_index() in
   run/double_indexed.cpp). Every other sysconf call goes to libc. Build: gcc -O2 -shared -fPIC -o l3shim.so l3shim.c -ldl */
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
