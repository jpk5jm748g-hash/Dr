#!/usr/bin/env python3
"""Render model-only, never-observed 30fps optical-energy-screen demo from four Maxwell plane waves."""
import numpy as np, math, subprocess, hashlib, json
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use('Agg')
from matplotlib import colormaps
from scipy.constants import c, mu_0
ROOT=Path(__file__).resolve().parent
RNG=np.random.default_rng(31026)
lam=780e-9;k0=2*math.pi/lam
ang=np.deg2rad([-7.,-2.,3.,9.]);kx=k0*np.sin(ang); kz=k0*np.cos(ang);costheta=np.cos(ang)
Eamp=1e-3;flux=Eamp**2/(2*mu_0*c)
x=np.linspace(-8e-6,8e-6,28);z=np.linspace(0,20e-6,16)
xx,zz=np.meshgrid(x,z,indexing='xy');
f=np.exp(1j*(kx[:,None,None]*xx[None,:,:]+kz[:,None,None]*zz[None,:,:]))
K=(costheta[:,None]+costheta[None,:])/2
M=flux*K[:,:,None,None]*f[:,None,:,:]*f.conj()[None,:,:,:]
# physical screen computed from G(t), not recorded from optics
base=np.array([.6,.5j,.4,-1j*np.sqrt(.23)])
font_path='/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'
font=ImageFont.truetype(font_path,22)
font_bold=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf',25)
font_sm=ImageFont.truetype(font_path,17)
W=960;H=540;fps=30;N=60
p=ROOT/'QLENS_R31_SYNTHETIC_ENERGY_SCREEN_30FPS.mp4'
cmd=['ffmpeg','-nostdin','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s',f'{W}x{H}', '-r',str(fps),'-i','-','-an','-c:v','libx264','-preset','fast','-crf','22','-pix_fmt','yuv420p','-movflags','+faststart',str(p)]
proc=subprocess.Popen(cmd,stdin=subprocess.PIPE,stderr=subprocess.PIPE)
minS,maxS=0,5e-9
framehash=[]
for k in range(N):
 t=k/fps
 a=base.copy(); a[1]*=np.exp(0.55j*np.sin(2*math.pi*.75*t)); a[2]*=np.exp(.4j*np.sin(2*math.pi*1.13*t));a[3]*=np.exp(.35j*np.cos(2*math.pi*.5*t))
 G=np.outer(a.conj(),a)
 S=np.einsum('ij,jixy->xy',G,M).real
 # Use a consistent scale from calibration-like fixed values, chosen for display only.
 if k==0:
  # Since a 1mV/m reference gives ~1e-9 W/m2, static fixed range 1e-11 .. 5e-9
  maxS=max(4e-9, float(S.max())*1.45)
 normed=np.clip(S/maxS,0,1)
 rgb=np.uint8(colormaps['viridis'](normed)[...,:3]*255)
 picture=Image.fromarray(rgb,mode='RGB').resize((640,350),Image.Resampling.BICUBIC)
 canvas=Image.new('RGB',(W,H),(17,22,34));dr=ImageDraw.Draw(canvas)
 canvas.paste(picture,(24,95))
 dr.text((24,14),'Q-LENS R31   |   4-MODE GLAUBER / MAXWELL ENERGY SCREEN',font=font_bold,fill=(232,238,248))
 dr.text((24,51),'SYNTHETIC MODEL ONLY  -  NOT AN ACTUAL OPTICAL OBSERVATION',font=font,fill=(255,198,88))
 dr.rectangle((25,95,664,444),outline=(120,139,180),width=2)
 dr.text((24,455),'x: -8..8 um  |  z: 0..20 um  |  time-averaged Poynting S_z',font=font_sm,fill=(175,186,216))
 dr.text((689,114),f'FRAME   {k+1:02d} / {N}',font=font,fill=(238,245,255))
 dr.text((689,153),f'TIME    {t:5.2f} s',font=font,fill=(238,245,255))
 dr.text((689,208),'OPTICAL MODES',font=font,fill=(230,234,243))
 dr.text((689,243),'4 calibrated',font=font_sm,fill=(174,193,230))
 dr.text((689,281),'G MATRIX',font=font,fill=(230,234,243))
 dr.text((689,316),'16 real params',font=font_sm,fill=(174,193,230))
 dr.text((689,352),'SCREEN',font=font,fill=(230,234,243))
 dr.text((689,388),'computed from G',font=font_sm,fill=(174,193,230))
 dr.text((25,502),'30-fps playback is NOT certification of sensor rate, time-resolution, or a constructed Q-LENS device.',font=font_sm,fill=(205,215,239))
 if k==0:canvas.save(ROOT/'figures'/'R31_SYNTHETIC_MONITOR_STILL.png')
 b=canvas.tobytes();proc.stdin.write(b)
 framehash.append(hashlib.sha256(b).hexdigest())
proc.stdin.close();err=proc.stderr.read();status=proc.wait()
if status!=0:raise RuntimeError(err.decode())
info=subprocess.check_output(['ffprobe','-v','quiet','-show_entries','stream=width,height,nb_frames,r_frame_rate,codec_name','-of','json',str(p)])
meta=json.loads(info)
assert meta['streams'][0]['r_frame_rate']=='30/1'
assert int(meta['streams'][0]['nb_frames'])==N
record={'file':p.name,'frame_count':N,'fps':fps,'source':'synthetic model only: independent varying phases, 4 calibrated Maxwell plane waves','original_hardware_data':False,'screen_video_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'first_frame_raw_rgb_sha256':framehash[0],'ffprobe':meta}
(ROOT/'data'/'R31_VIDEO_VERIFICATION.json').write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps({'path':str(p),'size_bytes':p.stat().st_size,'duration_s':N/fps,'source':'synthetic only','frames':N,'fps':fps},indent=2))
