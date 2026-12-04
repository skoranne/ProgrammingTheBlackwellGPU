#include <cufftXt.h>
#include <cstdio>
#include <vector>
#include <fstream>
#include <iterator>
int main(int c, char**v){ std::ifstream fb(v[1], std::ios::binary);
 std::vector<char> fat((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
 cufftHandle p; cufftCreate(&p); void* ci=nullptr; void *d; cudaMalloc(&d,64); ci=d;
 cufftResult r=cufftXtSetJITCallback(p, v[2], fat.data(), fat.size(), CUFFT_CB_ST_COMPLEX, &ci); printf("set %d size %zu\n",(int)r,fat.size());
 size_t ws; int n[1]={4096}; r=cufftMakePlanMany(p,1,n,nullptr,1,4096,nullptr,1,4096,CUFFT_C2C,16,&ws); printf("make %d\n",(int)r);}
