#!/usr/bin/env python3
# px12: Nsight Compute "full" set for every kernel of the suite on the GB10.
# The machine is shared, so each kernel is profiled several times and the
# report with the shortest kernel duration is kept (same rule as best_of()).
import subprocess, csv, os, sys, time, shutil
NCU = "/usr/local/cuda/bin/ncu"
X = ("lts__t_bytes.sum,lts__t_sectors_op_read.sum,lts__t_sectors_op_write.sum,"
     "lts__d_sectors_fill_sysmem.sum,lts__t_sectors_lookup_miss.sum,lts__t_sectors_lookup_hit.sum,"
     "l1tex__t_bytes_pipe_lsu_mem_global_op_ld.sum,l1tex__t_bytes_pipe_lsu_mem_global_op_st.sum,"
     "smsp__thread_inst_executed.sum,smsp__inst_executed.sum")
RUNS = [("triad","triad","triad_k",0,[]), ("lower","lower","lower_k",0,[]),
        ("collatz","collatz","collatz_k",0,[]), ("merit","merit","merit_k",0,[]),
        ("sort","sort","bitonic_k",379,[]), ("apsp","apsp","fw_k",3000,[]),
        ("pi","pi","pi_k",0,[]), ("mm_naive","matmul","mm_naive",0,[]),
        ("mm_tiled","matmul","mm_tiled",0,[]), ("los","los","los_k",0,[]),
        ("pdf","pdf","pdf_k",0,[]), ("sar","sar","sar_k",0,[]),
        ("fplan","fplan","fplan_k",0,[]), ("power","power","power_k",0,[]),
        ("fplan131072","fplan","fplan_k",0,["131072"])]
UNIT = {"ns":1e-6, "us":1e-3, "ms":1.0, "s":1e3, "second":1e3, "msecond":1.0, "usecond":1e-3, "nsecond":1e-6}
def others():
    o = subprocess.run(["nvidia-smi","--query-compute-apps=name","--format=csv,noheader"],capture_output=True,text=True).stdout
    return [l for l in o.splitlines() if l.strip() and "ollama" not in l]
def dur(csvf):
    r = list(csv.reader(open(csvf)))
    i = r[0].index("gpu__time_duration.sum")
    return float(r[2][i].replace(",","")) * UNIT[r[1][i]]
only = sys.argv[2:] ; tries = int(sys.argv[1]) if len(sys.argv) > 1 else 4
for tag, prog, k, skip, args in RUNS:
    if only and tag not in only: continue
    best = None
    t = 0; fails = 0
    while t < tries and fails < 40:
        for w in range(20):
            if not others(): break
            time.sleep(1)
        if os.path.exists("tmp_rep.ncu-rep"): os.remove("tmp_rep.ncu-rep")
        subprocess.run([NCU,"--set","full","--metrics",X,"--launch-count","1","-s",str(skip),"-k",k,
                        "-f","-o","tmp_rep","../bin121/%s_gpu"%prog]+args, capture_output=True, text=True)
        if not os.path.exists("tmp_rep.ncu-rep"):   # device busy (another profiler): try again
            fails += 1; time.sleep(3); continue
        raw = subprocess.run([NCU,"--import","tmp_rep.ncu-rep","--csv","--page","raw"],capture_output=True,text=True).stdout
        open("tmp_raw.csv","w").write(raw)
        d = dur("tmp_raw.csv")
        if best is None or d < best:
            best = d
            shutil.copy("tmp_rep.ncu-rep","rep_%s.ncu-rep"%tag)
            shutil.copy("tmp_raw.csv","px12_ncuraw_%s.csv"%tag)
        print(tag, t, "%.4f ms"%d, flush=True)
        t += 1
    txt = subprocess.run([NCU,"--import","rep_%s.ncu-rep"%tag],capture_output=True,text=True).stdout
    open("px12_ncufull_%s.txt"%tag,"w").write(txt)
    print("BEST", tag, "%.4f ms"%best, flush=True)
