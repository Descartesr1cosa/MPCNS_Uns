from pathlib import Path
import sys
import subprocess, time, json, hashlib, shutil

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd()
REPO = ROOT.parents[1]/'MPCNS_Uns'
OLD = ROOT.parent/'lunar_face_reconstruction_20261206/wave_fixed'
RUN = ROOT/'wave_corrected'
GEOMETRY = ROOT.parent/'lunar_reproduction_20261206/baseline/01_Meshgen/geometry'
RUN.mkdir(exist_ok=True)
assert not (RUN/'run.log').exists(), 'Do not overwrite an existing experiment.'
for name in ['physics.txt','numerics.txt','run.txt']:
    shutil.copyfile(OLD/name,RUN/name)
shutil.copyfile(REPO/'build/LunarUns/LunarUns.exe',RUN/'LunarUns.exe')
(RUN/'config.yml').write_text('task: run\ngeometry_dir: '+GEOMETRY.resolve().as_posix()+'\noutput_dir: DATA\ninit_fields: ""\nnproc: 6\nsettings: [physics.txt, numerics.txt, run.txt]\n')
args=['second_order=1','sw_wave=step','sw_wave_t0_s=80','sw_wave_x0=1.25','sw2_B_nT=0,0,12',
      'max_Time_s=320','output_times_s=80,88,110,200,320','log_every=500','induction_max_it=1000']
cmd=[r'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe','-n','6',str(RUN/'LunarUns.exe'),'config.yml']+args
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
manifest=dict(commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
              command=cmd,before_run=str(OLD),exe_sha256=sha(RUN/'LunarUns.exe'),
              before_exe_sha256=sha(OLD/'LunarUns.exe'),geometry_sha256=sha(GEOMETRY/'global.unsb'),
              config_hashes={name:sha(RUN/name) for name in ['physics.txt','numerics.txt','run.txt']},
              reference_pdf_sha256=sha(ROOT.parents[1]/'Lunar/Figure 2.pdf'),
              figure_time_shift_s=-20,note='Same 8856-cell mesh and input parameters as the previous face/Hall reconstruction run; changed lunar resistive operator only. Raw data outside Git.')
(RUN/'manifest.json').write_text(json.dumps(manifest,indent=2))
print('START: 8856 cells, local 6 MPI ranks, 0..320 s, corrected resistive operator',flush=True)
start=time.perf_counter()
with (RUN/'run.log').open('w') as log:
    p=subprocess.run(cmd,cwd=RUN,stdout=log,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
result=dict(exit_code=p.returncode,elapsed_seconds=time.perf_counter()-start,exe_sha256=sha(RUN/'LunarUns.exe'))
(RUN/'run_result.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2),flush=True)
raise SystemExit(p.returncode)
