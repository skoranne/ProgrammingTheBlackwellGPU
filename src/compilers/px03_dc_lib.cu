// px03_dc_lib.cu : separate compilation, part 2 (a device function with external linkage).
__device__ float poly(float x) { return (2.0f * x + 1.0f) * x - 5.0f; }
