// bw04_print_layout.cu : CuTe C++ (CUTLASS 4.x headers) evaluates the worked
// examples of the chapter "CuTe: Layouts as an Algebra", so that the Python
// module bw04_cute_layout.py can be checked against the real library.
// Host code only; no kernel is launched.
// Build: nvcc -std=c++17 -arch=sm_121a -I$CUTLASS/include bw04_print_layout.cu -o bw04_print_layout
#include <cstdio>
#include <cute/tensor.hpp>
#include <cute/atom/mma_atom.hpp>
using namespace cute;

template <class L>
void show(const char *name, L const &l) {
  printf("%-44s ", name);
  print(l);
  printf("\n");
}

int main() {
  // layouts of Cecka Fig. 3
  auto colm = make_layout(make_shape(_4{}, _8{}), make_stride(_1{}, _4{}));
  auto mixed = make_layout(make_shape(make_shape(_2{}, _2{}), make_shape(_4{}, _2{})),
                           make_stride(make_stride(_1{}, _8{}), make_stride(_2{}, _16{})));
  show("mixed", mixed);
  printf("mixed(22) = %d, mixed(2,5) = %d\n", int(mixed(22)), int(mixed(2, 5)));
  print_layout(mixed);
  printf("size %d cosize %d rank %d depth %d\n", int(size(mixed)), int(cosize(mixed)),
         int(rank(mixed)), int(depth(mixed)));

  // coalesce
  show("coalesce (2,(1,6)):(1,(6,2))",
       coalesce(make_layout(make_shape(Int<2>{}, make_shape(Int<1>{}, Int<6>{})), make_stride(Int<1>{}, make_stride(Int<6>{}, Int<2>{})))));
  show("coalesce ((4,3),5):((15,1),3)",
       coalesce(make_layout(make_shape(make_shape(Int<4>{}, Int<3>{}), Int<5>{}), make_stride(make_stride(Int<15>{}, Int<1>{}), Int<3>{}))));

  // composition
  show("(4,6,8,10):(2,3,5,7) o 6:12",
       composition(make_layout(make_shape(Int<4>{}, Int<6>{}, Int<8>{}, Int<10>{}), make_stride(Int<2>{}, Int<3>{}, Int<5>{}, Int<7>{})),
                   make_layout(Int<6>{}, Int<12>{})));
  show("(8,64):(64,1) o ((4,4),4):((16,1),4)",
       composition(make_layout(make_shape(Int<8>{}, Int<64>{}), make_stride(Int<64>{}, Int<1>{})),
                   make_layout(make_shape(make_shape(Int<4>{}, Int<4>{}), Int<4>{}), make_stride(make_stride(Int<16>{}, Int<1>{}), Int<4>{}))));
  show("(16,16):(16,1) o (8,8):(8,1)",
       composition(make_layout(make_shape(Int<16>{}, Int<16>{}), make_stride(Int<16>{}, Int<1>{})),
                   make_layout(make_shape(Int<8>{}, Int<8>{}), make_stride(Int<8>{}, Int<1>{}))));
  auto tvC = make_layout(make_shape(make_shape(_4{}, _8{}), _2{}),
                         make_stride(make_stride(_16{}, _1{}), _8{}));
  show("(8,8):(8,1) o TV_C", composition(make_layout(make_shape(_8{}, _8{}), make_stride(_8{}, _1{})), tvC));
  show("(8,8):(1,9) o TV_C", composition(make_layout(make_shape(_8{}, _8{}), make_stride(_1{}, Int<9>{})), tvC));

  // complement
  show("complement (4,8):(1,8)", complement(make_layout(make_shape(Int<4>{}, Int<8>{}), make_stride(Int<1>{}, Int<8>{}))));
  show("complement (4,8):(1,8), 256", complement(make_layout(make_shape(Int<4>{}, Int<8>{}), make_stride(Int<1>{}, Int<8>{})), Int<256>{}));
  show("complement ((2,2),(2,2)):((8,2),(64,256)),4096",
       complement(make_layout(make_shape(make_shape(Int<2>{}, Int<2>{}), make_shape(Int<2>{}, Int<2>{})),
                              make_stride(make_stride(Int<8>{}, Int<2>{}), make_stride(Int<64>{}, Int<256>{}))), Int<4096>{}));

  // inverses
  show("right_inverse (4,8):(8,1)", right_inverse(make_layout(make_shape(_4{}, _8{}), make_stride(_8{}, _1{}))));
  show("right_inverse (4,8):(1,5)", right_inverse(make_layout(make_shape(_4{}, _8{}), make_stride(_1{}, Int<5>{}))));
  show("left_inverse  (4,8):(8,1)", left_inverse(make_layout(make_shape(_4{}, _8{}), make_stride(_8{}, _1{}))));
  show("right_inverse mixed", right_inverse(mixed));

  // products
  auto tile = make_layout(make_shape(Int<3>{}, _4{}), make_stride(_4{}, _1{}));
  auto grd = make_layout(make_shape(_2{}, Int<5>{}), make_stride(_1{}, _2{}));
  show("logical_product (3,4):(4,1) x (2,5):(1,2)", logical_product(tile, grd));
  show("blocked_product", blocked_product(tile, grd));
  show("raked_product", raked_product(tile, grd));
  print_layout(blocked_product(tile, grd));

  // divides
  auto A = make_layout(make_shape(_8{}, _16{}), make_stride(Int<20>{}, _1{}));
  auto tiler = make_tile(Layout<_4, _1>{}, Layout<_8, _2>{});
  show("logical_divide (8,16):(20,1) / <4:1,8:2>", logical_divide(A, tiler));
  show("zipped_divide", zipped_divide(A, tiler));
  show("tiled_divide <4,8>", tiled_divide(A, make_tile(_4{}, _8{})));
  show("logical_divide 24:3 / 8:3", logical_divide(make_layout(Int<24>{}, Int<3>{}), make_layout(Int<8>{}, Int<3>{})));
  show("logical_divide (4,8):(1,4) / (2,2):(1,4)",
       logical_divide(colm, make_layout(make_shape(_2{}, _2{}), make_stride(_1{}, _4{}))));

  // the book's tiled matmul (n = 64): row-major A tiled by 16 x 16
  auto gA = make_layout(make_shape(64, 64), make_stride(64, _1{}));
  show("matmul: zipped_divide((64,64):(64,1), <16,16>)", zipped_divide(gA, make_tile(_16{}, _16{})));
  auto sL = make_layout(make_shape(_16{}, _16{}), make_stride(_16{}, _1{}));
  auto tL = make_layout(make_shape(_16{}, _16{}), make_stride(_16{}, _1{}));
  show("matmul: smem o right_inverse(thread)", composition(sL, right_inverse(tL)));

  // swizzle
  auto sw = composition(Swizzle<3, 0, 3>{}, make_layout(make_shape(_8{}, _8{}), make_stride(_8{}, _1{})));
  printf("Swizzle<3,0,3> o (8,8):(8,1)\n");
  print_layout(sw);

  // MMA atom thread-value layouts (T, V) -> coordinate in the M x K / N x K / M x N tile
  using T16 = MMA_Traits<SM80_16x8x16_F32F16F16F32_TN>;
  show("SM80 16x8x16 f16 ALayout", typename T16::ALayout{});
  show("SM80 16x8x16 f16 BLayout", typename T16::BLayout{});
  show("SM80 16x8x16 f16 CLayout", typename T16::CLayout{});
  using T89 = MMA_Traits<SM89_16x8x32_F32E4M3E4M3F32_TN>;
  show("SM89 16x8x32 e4m3 ALayout", typename T89::ALayout{});
  show("SM89 16x8x32 e4m3 BLayout", typename T89::BLayout{});
  auto mma = make_tiled_mma(SM80_16x8x16_F32F16F16F32_TN{});
  printf("TiledMMA SM80_16x8x16_F32F16F16F32_TN C (thread,value) of row 0..7, col 0..7:\n");
  auto cl = typename T16::CLayout{};   // (T32,V4) -> (M16,N8) col-major coordinate
  int owner[16][8], val[16][8];
  for (int t = 0; t < 32; ++t)
    for (int v = 0; v < 4; ++v) {
      int c = cl(t, v);
      owner[c % 16][c / 16] = t;
      val[c % 16][c / 16] = v;
    }
  for (int m = 0; m < 16; ++m) {
    for (int nn = 0; nn < 8; ++nn) printf(" T%02dV%d", owner[m][nn], val[m][nn]);
    printf("\n");
  }
  (void)mma;
  return 0;
}
