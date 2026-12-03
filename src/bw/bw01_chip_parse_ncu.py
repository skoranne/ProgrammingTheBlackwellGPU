import csv,sys
lines=open(sys.argv[1]).read().splitlines()
start=[i for i,l in enumerate(lines) if l.startswith('"ID"')][0]
rows=list(csv.reader(lines[start:]))
h=rows[0]; ki=h.index('Kernel Name'); mi=h.index('Metric Name'); vi=h.index('Metric Value'); ii=h.index('ID')
from collections import defaultdict
d=defaultdict(dict); names={}
for r in rows[1:]:
    if len(r)<len(h): continue
    d[r[ii]][r[mi]]=float(r[vi].replace(',','')); names[r[ii]]=r[ki].split('(')[0].replace('void ','')
print("# lanes per clock per SM = 32 * sm__inst_executed_pipe_X.sum / sm__cycles_active.sum")
print("%-16s %7s %7s %8s %8s %7s %7s %7s %7s"%('kernel','all','fma','fmaheavy','fmalite','alu','fp64','xu','fp16'))
for k in sorted(d,key=int):
    m=d[k]; cyc=m['sm__cycles_active.sum']
    v=[32*m['sm__'+p+'.sum']/cyc for p in ['inst_executed','inst_executed_pipe_fma','inst_executed_pipe_fmaheavy','inst_executed_pipe_fmalite','inst_executed_pipe_alu','inst_executed_pipe_fp64','inst_executed_pipe_xu','inst_executed_pipe_fma_type_fp16']]
    print("%-16s"%names[k]+" %7.2f %7.2f %8.2f %8.2f %7.2f %7.2f %7.2f %7.2f"%tuple(v))
