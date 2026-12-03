; ModuleID = 'px06_triad_clang.cu'
source_filename = "px06_triad_clang.cu"
target datalayout = "e-p6:32:32-i64:64-i128:128-v16:16-v32:32-n16:32:64"
target triple = "nvptx64-nvidia-cuda"

; Function Attrs: convergent mustprogress noinline norecurse nounwind optnone
define dso_local ptx_kernel void @_Z7triad_kPdPKdS1_dm(ptr noundef %a, ptr noundef %b, ptr noundef %c, double noundef %s, i64 noundef %n) #0 {
entry:
  %a.addr = alloca ptr, align 8
  %b.addr = alloca ptr, align 8
  %c.addr = alloca ptr, align 8
  %s.addr = alloca double, align 8
  %n.addr = alloca i64, align 8
  %i = alloca i64, align 8
  store ptr %a, ptr %a.addr, align 8
  store ptr %b, ptr %b.addr, align 8
  store ptr %c, ptr %c.addr, align 8
  store double %s, ptr %s.addr, align 8
  store i64 %n, ptr %n.addr, align 8
  %call = call i32 @llvm.nvvm.read.ptx.sreg.ctaid.x() #2
  %conv = zext i32 %call to i64
  %call1 = call i32 @llvm.nvvm.read.ptx.sreg.ntid.x() #2
  %conv2 = zext i32 %call1 to i64
  %mul = mul i64 %conv, %conv2
  %call3 = call i32 @llvm.nvvm.read.ptx.sreg.tid.x() #2
  %conv4 = zext i32 %call3 to i64
  %add = add i64 %mul, %conv4
  store i64 %add, ptr %i, align 8
  %0 = load i64, ptr %i, align 8
  %1 = load i64, ptr %n.addr, align 8
  %cmp = icmp ult i64 %0, %1
  br i1 %cmp, label %if.then, label %if.end

if.then:                                          ; preds = %entry
  %2 = load ptr, ptr %b.addr, align 8
  %3 = load i64, ptr %i, align 8
  %arrayidx = getelementptr inbounds nuw double, ptr %2, i64 %3
  %4 = load double, ptr %arrayidx, align 8
  %5 = load double, ptr %s.addr, align 8
  %6 = load ptr, ptr %c.addr, align 8
  %7 = load i64, ptr %i, align 8
  %arrayidx5 = getelementptr inbounds nuw double, ptr %6, i64 %7
  %8 = load double, ptr %arrayidx5, align 8
  %mul6 = fmul contract double %5, %8
  %add7 = fadd contract double %4, %mul6
  %9 = load ptr, ptr %a.addr, align 8
  %10 = load i64, ptr %i, align 8
  %arrayidx8 = getelementptr inbounds nuw double, ptr %9, i64 %10
  store double %add7, ptr %arrayidx8, align 8
  br label %if.end

if.end:                                           ; preds = %if.then, %entry
  ret void
}

; Function Attrs: nocallback nofree nosync nounwind speculatable willreturn memory(none)
declare noundef range(i32 0, 2147483647) i32 @llvm.nvvm.read.ptx.sreg.ctaid.x() #1

; Function Attrs: nocallback nofree nosync nounwind speculatable willreturn memory(none)
declare noundef range(i32 1, 1025) i32 @llvm.nvvm.read.ptx.sreg.ntid.x() #1

; Function Attrs: nocallback nofree nosync nounwind speculatable willreturn memory(none)
declare noundef range(i32 0, 1024) i32 @llvm.nvvm.read.ptx.sreg.tid.x() #1

attributes #0 = { convergent mustprogress noinline norecurse nounwind optnone "no-trapping-math"="true" "stack-protector-buffer-size"="8" "target-cpu"="sm_75" "target-features"="+ptx32,+sm_75" "uniform-work-group-size"="true" }
attributes #1 = { nocallback nofree nosync nounwind speculatable willreturn memory(none) }
attributes #2 = { convergent nounwind }

!nvvm.annotations = !{!0}
!llvm.module.flags = !{!1, !2}
!llvm.ident = !{!3}

!0 = !{ptr @_Z7triad_kPdPKdS1_dm}
!1 = !{i32 1, !"wchar_size", i32 4}
!2 = !{i32 4, !"nvvm-reflect-ftz", i32 0}
!3 = !{!"Apple clang version 21.0.0 (clang-2100.1.1.101)"}
