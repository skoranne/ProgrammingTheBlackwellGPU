; px06_triad_nvvm7.ll : the triad kernel written by hand in NVVM IR 2.0, the
; dialect based on LLVM 7: typed pointers, and the kernel marked by metadata.
target datalayout = "e-p:64:64:64-i1:8:8-i8:8:8-i16:16:16-i32:32:32-i64:64:64-i128:128:128-f32:32:32-f64:64:64-v16:16:16-v32:32:32-v64:64:64-v128:128:128-n16:32:64"
target triple = "nvptx64-nvidia-cuda"

declare i32 @llvm.nvvm.read.ptx.sreg.tid.x()
declare i32 @llvm.nvvm.read.ptx.sreg.ntid.x()
declare i32 @llvm.nvvm.read.ptx.sreg.ctaid.x()

define void @triad(double* %a, double* %b, double* %c, double %s, i64 %n) {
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
  %pb = getelementptr inbounds double, double* %b, i64 %i
  %vb = load double, double* %pb, align 8
  %pc = getelementptr inbounds double, double* %c, i64 %i
  %vc = load double, double* %pc, align 8
  %prod = fmul double %s, %vc
  %sum = fadd double %vb, %prod
  %pa = getelementptr inbounds double, double* %a, i64 %i
  store double %sum, double* %pa, align 8
  br label %done

done:
  ret void
}

!nvvmir.version = !{!0}
!nvvm.annotations = !{!1}
!0 = !{i32 2, i32 0}
!1 = !{void (double*, double*, double*, double, i64)* @triad, !"kernel", i32 1}
