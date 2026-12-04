// ltolink.cpp: link LTO-IR inputs (our kernels + the cupo_math fatbin) into one
// sm_XX cubin with nvJitLink.  Usage: ltolink -arch=sm_121 [-ftz=1 ...] out.cubin in1 in2 ...
// Inputs ending in .fatbin are added as fatbinaries (nvJitLink picks the best
// LTO-IR entry inside), everything else by type (host object with LTO-IR, .ltoir, ...).
#include <nvJitLink.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#define NJ(x) do { nvJitLinkResult r_ = (x); if (r_ != NVJITLINK_SUCCESS) { \
    fprintf(stderr, "%s failed: %d\n", #x, (int)r_); dump(h); return 1; } } while (0)

static void dump(nvJitLinkHandle h)
{
    size_t n = 0;
    if (h && nvJitLinkGetErrorLogSize(h, &n) == NVJITLINK_SUCCESS && n > 1) {
        std::string s(n, '\0'); nvJitLinkGetErrorLog(h, s.data()); fprintf(stderr, "%s\n", s.c_str());
    }
}

static std::vector<char> slurp(const char* p)
{
    std::ifstream f(p, std::ios::binary);
    return std::vector<char>((std::istreambuf_iterator<char>(f)), {});
}

int main(int argc, char** argv)
{
    std::vector<const char*> opts = {"-lto"};
    int a = 1;
    for (; a < argc && argv[a][0] == '-'; ++a)
        opts.push_back(argv[a]);
    if (argc - a < 2) { fprintf(stderr, "usage: ltolink -arch=sm_NN out.cubin in...\n"); return 2; }
    const char* out = argv[a++];
    nvJitLinkHandle h = nullptr;
    NJ(nvJitLinkCreate(&h, (uint32_t)opts.size(), opts.data()));
    for (; a < argc; ++a) {
        auto buf = slurp(argv[a]);
        const bool fat = strstr(argv[a], ".fatbin") != nullptr;
        NJ(nvJitLinkAddData(h, fat ? NVJITLINK_INPUT_FATBIN : NVJITLINK_INPUT_ANY,
                            buf.data(), buf.size(), argv[a]));
    }
    NJ(nvJitLinkComplete(h));
    size_t n = 0;
    NJ(nvJitLinkGetLinkedCubinSize(h, &n));
    std::vector<char> cubin(n);
    NJ(nvJitLinkGetLinkedCubin(h, cubin.data()));
    dump(h);
    std::ofstream(out, std::ios::binary).write(cubin.data(), n);
    unsigned maj = 0, min = 0; nvJitLinkVersion(&maj, &min);
    printf("ltolink: nvJitLink %u.%u wrote %s (%zu bytes)\n", maj, min, out, n);
    nvJitLinkDestroy(&h);
    return 0;
}
