"""Hold surface quadrature fixed when testing the published R98 volume-rule change."""
from r104_action import *
p=Problem(20,16);R95=load(BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz');E=load(OUT/'R104_R98_RAW_s6_128_physical_midpoint_volume.npz');coords=np.load(OUT/'R104_R98_80POINT_HIGH_ORDER_ACTIONS.npz');r=coords['r'];z=coords['z'];
# Raw before/after on the new 80 point set, matching the published volume resolution.
A0=action(p,np.stack([R95,E]),r,z,8,160,workers=3);d=incident(p,r,z)[None]+A0-fields_at(p,np.stack([R95,E]),r,z);scores=[rms(x,r) for x in d];print('raw 80 before/after',scores,flush=True)
np.savez_compressed(OUT/'R104_R98_RAW_80POINT_ACTIONS.npz',r=r,z=z,action_R95=signed(A0[0]),action_R98=signed(A0[1]),residual_R95=signed(d[0]),residual_R98=signed(d[1]),q=8,phi=160)
# Difference of two volume rules with common surface contribution, eliminating surface rule changes.
rr=r[:16];zz=z[:16];arr=[]
for sub,local in [(False,None),(True,None),(True,(24,384))]:
 a=action(p,E[None],rr,zz,8,160,20,320,sub,local)[0];b=action(p,E[None],rr,zz,10,192,20,320,sub,local)[0];arr.append([a,b]);print('fixed surface',sub,local,float(np.max(abs(a-b))),flush=True)
values=[float(np.max(abs(a-b))) for a,b in arr];np.savez_compressed(OUT/'R104_R98_16POINT_FIXED_SURFACE.npz',r=rr,z=zz,raw8=signed(arr[0][0]),raw10=signed(arr[0][1]),sub8=signed(arr[1][0]),sub10=signed(arr[1][1]),near8=signed(arr[2][0]),near10=signed(arr[2][1]),surface_q=20,surface_phi=320)
(OUT/'R104_R98_FIXED_SURFACE_REPLAY.json').write_text(json.dumps({'new_coordinates':True,'raw_80point_RMS':scores,'published_raw_80point_RMS':[.0096081,.0055508],'fixed_surface':[20,320],'raw_subtracted_near_volume_changes':values,'published_changes':[4.1793233e-4,5.9927756e-5,6.8429510e-6],'not_interval_bounds':True},indent=2))
