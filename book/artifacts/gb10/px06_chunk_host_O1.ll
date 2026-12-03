; ModuleID = 'px06_chunk.c'
source_filename = "px06_chunk.c"
target datalayout = "e-m:o-p270:32:32-p271:32:32-p272:64:64-i64:64-i128:128-f80:128-n8:16:32:64-S128"
target triple = "x86_64-apple-macosx26.0.0"

; Function Attrs: nofree norecurse nosync nounwind ssp memory(none) uwtable
define double @chunk_sum(i64 noundef %0, double noundef %1) local_unnamed_addr #0 {
  %3 = shl i64 %0, 14
  br label %5

4:                                                ; preds = %5
  ret double %14

5:                                                ; preds = %2, %5
  %6 = phi i64 [ 0, %2 ], [ %15, %5 ]
  %7 = phi double [ 0.000000e+00, %2 ], [ %14, %5 ]
  %8 = add nuw nsw i64 %3, %6
  %9 = uitofp i64 %8 to double
  %10 = fadd double %9, 5.000000e-01
  %11 = fmul double %1, %10
  %12 = tail call double @llvm.fmuladd.f64(double %11, double %11, double 1.000000e+00)
  %13 = fdiv double 4.000000e+00, %12
  %14 = fadd double %7, %13
  %15 = add nuw nsw i64 %6, 1
  %16 = icmp eq i64 %15, 16384
  br i1 %16, label %4, label %5, !llvm.loop !6
}

; Function Attrs: mustprogress nocallback nofree nosync nounwind speculatable willreturn memory(none)
declare double @llvm.fmuladd.f64(double, double, double) #1

; Function Attrs: nofree norecurse nosync nounwind ssp memory(none) uwtable
define i32 @collatz_len(i64 noundef %0) local_unnamed_addr #0 {
  %2 = icmp eq i64 %0, 1
  br i1 %2, label %14, label %3

3:                                                ; preds = %1, %3
  %4 = phi i32 [ %12, %3 ], [ 0, %1 ]
  %5 = phi i64 [ %11, %3 ], [ %0, %1 ]
  %6 = and i64 %5, 1
  %7 = icmp eq i64 %6, 0
  %8 = mul i64 %5, 3
  %9 = add i64 %8, 1
  %10 = lshr exact i64 %5, 1
  %11 = select i1 %7, i64 %10, i64 %9
  %12 = add i32 %4, 1
  %13 = icmp eq i64 %11, 1
  br i1 %13, label %14, label %3, !llvm.loop !9

14:                                               ; preds = %3, %1
  %15 = phi i32 [ 0, %1 ], [ %12, %3 ]
  ret i32 %15
}

; Function Attrs: mustprogress nofree norecurse nosync nounwind ssp willreturn memory(argmem: readwrite) uwtable
define void @triad(ptr noundef writeonly captures(none) %0, ptr noundef readonly captures(none) %1, ptr noundef readonly captures(none) %2, double noundef %3, i64 noundef %4) local_unnamed_addr #2 {
  %6 = getelementptr inbounds nuw double, ptr %1, i64 %4
  %7 = load double, ptr %6, align 8, !tbaa !10
  %8 = getelementptr inbounds nuw double, ptr %2, i64 %4
  %9 = load double, ptr %8, align 8, !tbaa !10
  %10 = tail call double @llvm.fmuladd.f64(double %3, double %9, double %7)
  %11 = getelementptr inbounds nuw double, ptr %0, i64 %4
  store double %10, ptr %11, align 8, !tbaa !10
  ret void
}

attributes #0 = { nofree norecurse nosync nounwind ssp memory(none) uwtable "darwin-stkchk-strong-link" "frame-pointer"="all" "min-legal-vector-width"="0" "no-trapping-math"="true" "probe-stack"="___chkstk_darwin" "stack-protector-buffer-size"="8" "target-cpu"="penryn" "target-features"="+cmov,+cx16,+cx8,+fxsr,+mmx,+sahf,+sse,+sse2,+sse3,+sse4.1,+ssse3,+x87" "tune-cpu"="generic" }
attributes #1 = { mustprogress nocallback nofree nosync nounwind speculatable willreturn memory(none) }
attributes #2 = { mustprogress nofree norecurse nosync nounwind ssp willreturn memory(argmem: readwrite) uwtable "darwin-stkchk-strong-link" "frame-pointer"="all" "min-legal-vector-width"="0" "no-trapping-math"="true" "probe-stack"="___chkstk_darwin" "stack-protector-buffer-size"="8" "target-cpu"="penryn" "target-features"="+cmov,+cx16,+cx8,+fxsr,+mmx,+sahf,+sse,+sse2,+sse3,+sse4.1,+ssse3,+x87" "tune-cpu"="generic" }

!llvm.module.flags = !{!0, !1, !2, !3, !4}
!llvm.ident = !{!5}

!0 = !{i32 2, !"SDK Version", [2 x i32] [i32 26, i32 5]}
!1 = !{i32 1, !"wchar_size", i32 4}
!2 = !{i32 8, !"PIC Level", i32 2}
!3 = !{i32 7, !"uwtable", i32 2}
!4 = !{i32 7, !"frame-pointer", i32 2}
!5 = !{!"Apple clang version 21.0.0 (clang-2100.1.1.101)"}
!6 = distinct !{!6, !7, !8}
!7 = !{!"llvm.loop.mustprogress"}
!8 = !{!"llvm.loop.unroll.disable"}
!9 = distinct !{!9, !7, !8}
!10 = !{!11, !11, i64 0}
!11 = !{!"double", !12, i64 0}
!12 = !{!"omnipotent char", !13, i64 0}
!13 = !{!"Simple C/C++ TBAA"}
