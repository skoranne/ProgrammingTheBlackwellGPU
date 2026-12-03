; px06_triad_nvvm20.ll : the same kernel in the newer dialect of libNVVM, used for
; Blackwell targets: opaque pointers (ptr).
target datalayout = "e-p:64:64:64-i1:8:8-i8:8:8-i16:16:16-i32:32:32-i64:64:64-i128:128:128-f32:32:32-f64:64:64-v16:16:16-v32:32:32-v64:64:64-v128:128:128-n16:32:64"
target triple = "nvptx64-nvidia-cuda"

declare i32 @llvm.nvvm.read.ptx.sreg.tid.x()
declare i32 @llvm.nvvm.read.ptx.sreg.ntid.x()
declare i32 @llvm.nvvm.read.ptx.sreg.ctaid.x()

define void @triad(ptr %a, ptr %b, ptr %c, double %s, i64 %n) {
entry:
  %blk = call i32 @llvm.nvvm.read.ptx.sreg.ctaid.x()
  %dim = call i32 @llvm.nvvm.read.ptx.sreg.ntid.x()
  %tid = call i32 @llvm.nvvm.read.ptx.sreg.tid.x()
  %blk64 = zext i32 %blk to i64
  %dim64 = zext i32 %dim to i64
  %tid64 = zext i32 %tid to i64
  %base = mul i64 %blk64, %dim64
  %i = add i64 %base, %tid64
  %inside = icmp ult i64 %i, %n
  br i1 %inside, label %body, label %done

body:
  %pb = getelementptr inbounds double, ptr %b, i64 %i
  %vb = load double, ptr %pb, align 8
  %pc = getelementptr inbounds double, ptr %c, i64 %i
  %vc = load double, ptr %pc, align 8
  %prod = fmul double %s, %vc
  %sum = fadd double %vb, %prod
  %pa = getelementptr inbounds double, ptr %a, i64 %i
  store double %sum, ptr %pa, align 8
  br label %done

done:
  ret void
}

!nvvmir.version = !{!0}
!nvvm.annotations = !{!1}
!0 = !{i32 2, i32 0}
!1 = !{ptr @triad, !"kernel", i32 1}
