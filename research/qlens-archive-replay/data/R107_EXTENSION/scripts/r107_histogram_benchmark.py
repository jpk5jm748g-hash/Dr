"""Compile portable source locally and verify all 1792 counters, including dense branch."""
import tempfile,subprocess,ctypes,time,json,itertools
from pathlib import Path
import numpy as np
A=Path(__file__).resolve().parents[1];O=A/'results'
with tempfile.TemporaryDirectory() as tmp:
 so=Path(tmp)/'hist.so';subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC',str(A/'scripts/r107_histogram.cpp'),'-o',str(so)],check=True)
 f=ctypes.CDLL(str(so)).histogram8;f.argtypes=[ctypes.c_void_p,ctypes.c_size_t,ctypes.c_int64,ctypes.c_size_t,ctypes.c_void_p];f.restype=None
 def run(e):
  e=np.ascontiguousarray(e,dtype=np.int64);n=e.shape[1];H=np.zeros((28,64),np.uint64);f(e.ctypes.data,n,60,64,H.ctypes.data);return H
 with np.load(O/'R107_SYNTHETIC_8SPAD_EVENTS.npz') as d:
  e=d['event_ns'];ref=d['lag_bins'];assert np.array_equal(run(e),ref);assert np.array_equal(run(d['bruteforce_fixture']),d['bruteforce_hist'])
 # dense branch: every event coincides; large enough for alternate cumulative algorithm.
 dense=np.zeros((8,257),np.int64);h=run(dense);assert np.all(h[:,0]==257**2) and np.all(h[:,1:]==0)
 T=[]
 for _ in range(15):
  t=time.perf_counter();h=run(e);T.append(time.perf_counter()-t);assert np.array_equal(h,ref)
 rec={'scope':'Local compiled timing on fixed synthetic event arrays; NOT hardware WCET or acquisition timing','all_1792_counters_equal':True,'dense_branch_exact':True,'events':int(e.size),'runs':len(T),'min_s':min(T),'median_s':float(np.median(T)),'max_s':max(T),'all_below_1_over_30_s':max(T)<1/30}
 (O/'R107_HISTOGRAM_COMPILED_BENCHMARK.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
