; ModuleID = 'px06_triad_clang.cu'
source_filename = "px06_triad_clang.cu"
target datalayout = "e-p6:32:32-i64:64-i128:128-v16:16-v32:32-n16:32:64"
target triple = "nvptx64-nvidia-cuda"

; Function Attrs: convergent mustprogress nofree noinline norecurse nosync nounwind willreturn memory(argmem: readwrite)
define dso_local ptx_kernel void @_Z7triad_kPdPKdS1_dm(ptr noundef writeonly captures(none) %a, ptr noundef readonly captures(none) %b, ptr noundef readonly captures(none) %c, double noundef %s, i64 noundef %n) local_unnamed_addr #0 {
entry:
  %call = tail call i32 @llvm.nvvm.read.ptx.sreg.ctaid.x() #2
  %conv = zext nneg i32 %call to i64
  %call1 = tail call i32 @llvm.nvvm.read.ptx.sreg.ntid.x() #2
  %conv2 = zext nneg i32 %call1 to i64
  %mul = mul nuw nsw i64 %conv, %conv2
  %call3 = tail call i32 @llvm.nvvm.read.ptx.sreg.tid.x() #2
  %conv4 = zext nneg i32 %call3 to i64
  %add = add nuw nsw i64 %mul, %conv4
  %cmp = icmp ult i64 %add, %n
  br i1 %cmp, label %if.then, label %if.end

if.then:                                          ; preds = %entry
  %arrayidx = getelementptr inbounds nuw double, ptr %b, i64 %add
  %0 = load double, ptr %arrayidx, align 8, !tbaa !4
  %arrayidx5 = getelementptr inbounds nuw double, ptr %c, i64 %add
  %1 = load double, ptr %arrayidx5, align 8, !tbaa !4
  %mul6 = fmul contract double %s, %1
  %add7 = fadd contract double %0, %mul6
  %arrayidx8 = getelementptr inbounds nuw double, ptr %a, i64 %add
  store double %add7, ptr %arrayidx8, align 8, !tbaa !4
  br label %if.end

if.end:                                           ; preds = %if.then, %entry
  ret void
}

; Function Attrs: mustprogress nocallback nofree nosync nounwind speculatable willreturn memory(none)
declare noundef range(i32 0, 2147483647) i32 @llvm.nvvm.read.ptx.sreg.ctaid.x() #1

; Function Attrs: mustprogress nocallback nofree nosync nounwind speculatable willreturn memory(none)
declare noundef range(i32 1, 1025) i32 @llvm.nvvm.read.ptx.sreg.ntid.x() #1

; Function Attrs: mustprogress nocallback nofree nosync nounwind speculatable willreturn memory(none)
declare noundef range(i32 0, 1024) i32 @llvm.nvvm.read.ptx.sreg.tid.x() #1

attributes #0 = { convergent mustprogress nofree noinline norecurse nosync nounwind willreturn memory(argmem: readwrite) "no-trapping-math"="true" "stack-protector-buffer-size"="8" "target-cpu"="sm_75" "target-features"="+ptx32,+sm_75" "uniform-work-group-size"="true" }
attributes #1 = { mustprogress nocallback nofree nosync nounwind speculatable willreturn memory(none) }
attributes #2 = { convergent nounwind }

!nvvm.annotations = !{!0}
!llvm.module.flags = !{!1, !2}
!llvm.ident = !{!3}

!0 = !{ptr @_Z7triad_kPdPKdS1_dm}
!1 = !{i32 1, !"wchar_size", i32 4}
!2 = !{i32 4, !"nvvm-reflect-ftz", i32 0}
!3 = !{!"Apple clang version 21.0.0 (clang-2100.1.1.101)"}
!4 = !{!5, !5, i64 0}
!5 = !{!"double", !6, i64 0}
!6 = !{!"omnipotent char", !7, i64 0}
!7 = !{!"Simple C++ TBAA"}
