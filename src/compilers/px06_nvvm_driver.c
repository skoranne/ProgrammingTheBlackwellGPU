/* px06_nvvm_driver.c : hand a file of NVVM IR (text or bitcode) to libNVVM,
   the library form of the compiler that nvcc runs as cicc, and print the PTX.
   cc px06_nvvm_driver.c -I/usr/local/cuda/nvvm/include \
      -L/usr/local/cuda/nvvm/lib64 -lnvvm -Wl,-rpath,/usr/local/cuda/nvvm/lib64
   ./a.out file.ll [option ...]        e.g.  ./a.out triad.ll -arch=compute_75 */
#include <nvvm.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
  int major, minor, dmajor, dminor;
  nvvmIRVersion(&major, &minor, &dmajor, &dminor);
  fprintf(stderr, "NVVM IR version %d.%d, debug metadata version %d.%d\n",
          major, minor, dmajor, dminor);
  FILE *f = fopen(argv[1], "rb");
  if (!f) return 1;
  fseek(f, 0, SEEK_END);
  long n = ftell(f);
  rewind(f);
  char *buf = malloc(n);
  if (fread(buf, 1, n, f) != (size_t)n) return 1;
  nvvmProgram p;
  nvvmCreateProgram(&p);
  nvvmResult r = nvvmAddModuleToProgram(p, buf, n, argv[1]);
  if (r == NVVM_SUCCESS) r = nvvmCompileProgram(p, argc - 2, (const char **)argv + 2);
  size_t ls;
  nvvmGetProgramLogSize(p, &ls);
  if (ls > 1) {
    char *log = malloc(ls);
    nvvmGetProgramLog(p, log);
    fprintf(stderr, "%s\n", log);
  }
  if (r != NVVM_SUCCESS) {
    fprintf(stderr, "libNVVM: %s\n", nvvmGetErrorString(r));
    return 1;
  }
  size_t ps;
  nvvmGetCompiledResultSize(p, &ps);
  char *ptx = malloc(ps);
  nvvmGetCompiledResult(p, ptx);
  fputs(ptx, stdout);
  nvvmDestroyProgram(&p);
  return 0;
}
