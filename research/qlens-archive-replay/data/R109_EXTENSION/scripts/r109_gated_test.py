#!/usr/bin/env python3
"""Independent C++ gate-lag simulation. Local timing is not RTL synthesis or WCET."""
from pathlib import Path
import ctypes,subprocess,tempfile,numpy as np,time,json,itertools,platform
R=Path(__file__).resolve().parents[1];O=R/'results';rng=np.random.default_rng(109)
with tempfile.TemporaryDirectory() as td:
 so=Path(td)/'gated.so';subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC',str(R/'scripts/r109_gated_histogram.cpp'),'-o',str(so)],check=True)
 fn=ctypes.CDLL(str(so)).gated_histogram8;fn.argtypes=[ctypes.c_void_p,ctypes.c_size_t,ctypes.c_void_p,ctypes.c_void_p];fn.restype=ctypes.c_int
 def run(a):
  a=np.ascontiguousarray(a,dtype=np.int8);H=np.zeros((28,64),np.uint64);S=np.zeros(8,np.uint64);st=time.perf_counter();ret=fn(a.ctypes.data,a.shape[1],H.ctypes.data,S.ctypes.data);elapsed=time.perf_counter()-st;assert ret==0;return H,S,elapsed
 def brute(a):
  events=[np.flatnonzero(v>=0)*60+v[v>=0].astype(np.int64) for v in a];H=[]
  for i,j in itertools.combinations(range(8),2):
   d=events[j][None,:]-events[i][:,None];b=d[(d>=0)&(d<3840)]//60;H.append(np.bincount(b,minlength=64))
  return np.array(H),np.sum(a>=0,axis=1)
 inputs=[];outputs=[]
 for k in range(128):
  a=rng.integers(0,60,(8,96),dtype=np.int8);a[rng.random(a.shape)<(k%7)/7]=-1;h,s,_=run(a);rh,rs=brute(a);assert np.array_equal(h,rh) and np.array_equal(s,rs);inputs.append(a);outputs.append(h)
 a=np.full((8,96),-1,np.int8);a[0,0]=59;a[1,64]=0;a[2,0]=0;a[3,0]=59;h,s,_=run(a);rh,rs=brute(a);assert np.array_equal(h,rh);inputs.append(a);outputs.append(h)
 # Full admitted event ceiling, closed-form dense all phases equal oracle.
 G=555555;a=np.zeros((8,G),np.int8);h,s,t=run(a);oracle=np.tile(G-np.arange(64,dtype=np.uint64),(28,1));assert np.array_equal(h,oracle) and np.all(s==G)
 np.savez_compressed(O/'R109_GATED_HISTOGRAM_RAW.npz',test_phases=np.array(inputs),test_histograms=np.array(outputs),dense_phases=a,dense_histogram=h,dense_singles=s)
res={'scope':'gated integer-nanosecond reference, exact within protocol; CPU timing diagnostic only','random_and_boundary_fixtures':len(inputs),'all_1792_counters_exact_each':True,'dense_gates':G,'dense_events':8*G,'dense_counter_oracle_pass':True,'dense_cpu_seconds':t,'max_count_each_bin':2*G,'required_bin_counter_bits':(2*G).bit_length(),'single_counter_bits':G.bit_length(),'pairs':28,'delay_comparisons_per_gate':28*65,'parallel_bin_update_lanes':28*64,'histogram_plus_singles_payload_bytes':(28*64+8)*8,'payload_bytes_per_second':(28*64+8)*8*30,'gate_period_ns':60,'compiler':subprocess.check_output(['g++','--version'],text=True).splitlines()[0],'platform':platform.platform(),'RTL_synthesis_verified':False,'hardware_WCET_verified':False}
(O/'R109_GATED_CERTIFICATE.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
