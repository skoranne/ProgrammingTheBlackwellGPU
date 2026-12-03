#!/usr/bin/env python3
# px12: per-launch times from the SQLite export of an Nsight Systems report
# (nsys profile --stats=true writes <name>.sqlite next to <name>.nsys-rep).
# usage: px12_nsys_timeline.py /tmp/nsys_apsp.sqlite
import sqlite3, sys, statistics as st
c = sqlite3.connect(sys.argv[1])
q = """select r.start, r.end, k.start, k.end from CUPTI_ACTIVITY_KIND_RUNTIME r
       join CUPTI_ACTIVITY_KIND_KERNEL k on k.correlationId = r.correlationId order by r.start"""
rows = c.execute(q).fetchall()
t0 = rows[0][0]
print("# %s: %d launches; times in microseconds from the first cudaLaunchKernel" % (sys.argv[1], len(rows)))
api = [(b - a) / 1e3 for a, b, _, _ in rows]
ker = [(d - cc) / 1e3 for _, _, cc, d in rows]
wait = [(cc - b) / 1e3 for _, b, cc, _ in rows]          # kernel start minus return of the launch call
print("# API duration: mean %.2f median %.2f min %.2f max %.2f" % (st.mean(api), st.median(api), min(api), max(api)))
print("# kernel duration: mean %.2f median %.2f min %.2f max %.2f" % (st.mean(ker), st.median(ker), min(ker), max(ker)))
print("# API calls shorter than 5 us: %d, 5-20 us: %d, longer than 20 us: %d" % (
    sum(a < 5 for a in api), sum(5 <= a < 20 for a in api), sum(a >= 20 for a in api)))
print("# sum of API durations below 5 us: %.1f us; of the others: %.1f us" % (sum(a for a in api if a < 5), sum(a for a in api if a >= 5)))
# repetitions: a gap of more than 1 ms between consecutive launch calls starts a new one
reps = [[0]]
for i in range(1, len(rows)):
    if rows[i][0] - rows[i - 1][1] > 1e6: reps.append([])
    reps[-1].append(i)
for n, r in enumerate(reps):
    a, b = r[0], r[-1]
    print("# repetition %d: launches %d..%d  host loop %.1f us (first call to last return)  device busy %.1f us (first kernel start to last kernel end)  kernel time %.1f us  API time %.1f us  longest queue (launch return to kernel start) %.1f us" % (
        n, a, b, (rows[b][1] - rows[a][0]) / 1e3, (rows[b][3] - rows[a][2]) / 1e3, sum(ker[a:b + 1]), sum(api[a:b + 1]), max(wait[a:b + 1])))
def dump(lo, hi, label):
    print("# %s" % label)
    print("# idx   api_start    api_end    api_us  kern_start   kern_end  kern_us  queue_us")
    for i in range(lo, hi):
        a, b, cc, d = rows[i]
        print("%5d %11.2f %10.2f %9.2f %11.2f %10.2f %8.2f %9.2f" % (i, (a - t0) / 1e3, (b - t0) / 1e3, api[i], (cc - t0) / 1e3, (d - t0) / 1e3, ker[i], wait[i]))
r = reps[-1]
dump(r[0], r[0] + 12, "first 12 launches of the last repetition")
mid = r[len(r) // 2]
dump(mid, mid + 12, "12 launches from the middle of the last repetition")
# queue depth seen by each launch of the last repetition: kernels launched but not finished at the time of the call
import bisect
ends = sorted(rows[i][3] for i in r)
print("# queue depth (launched, not yet finished) at every 1/8 of the last repetition")
for f in range(0, 9):
    i = r[min(len(r) - 1, f * len(r) // 8)]
    depth = (i - r[0]) - bisect.bisect_right(ends, rows[i][0])
    print("# launch %5d  t=%.1f us  depth %d  api %.2f us" % (i, (rows[i][0] - t0) / 1e3, depth, api[i]))
