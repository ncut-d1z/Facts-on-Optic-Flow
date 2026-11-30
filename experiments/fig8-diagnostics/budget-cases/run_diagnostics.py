#!/usr/bin/env python3
"""Frozen-sample iteration-budget diagnostics. Python standard library only."""
from pathlib import Path
import concurrent.futures
import configparser
import csv
import hashlib
import io
import json
import math
import subprocess
import time

ROOT = Path('/workspace/scratch/9893e69740fe')
REPO = ROOT / 'Facts-on-Optic-Flow'
BASE = REPO / 'results/paper-v1-final'
OUT = ROOT / 'tmp/fig8-diagnostics'
DRIVER = OUT / 'diagnostic_driver'
BUDGETS = (2000, 20000, 200000)
SAMPLES = ((4, 1), (8, 2), (16, 3))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read_csv(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def norm(v):
    return math.hypot(*v)

def angle(a, b):
    cross = (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
    return math.degrees(math.atan2(norm(cross), math.fsum(x*y for x,y in zip(a,b))))

def numbers(row, prefix):
    return [float(row[prefix+k]) for k in ('x','y','z')]

def assess(case, stdout, returncode, elapsed):
    result = dict(case)
    result.update(returncode=returncode, wall_seconds=elapsed)
    result['input_path'] = str(case['input_path'])
    result['output_dir'] = str(case['output_dir'])
    status = configparser.ConfigParser()
    status.read(case['output_dir']/'status.ini')
    result['status'] = status['run']['solver_status']
    result['message'] = status['run']['message']
    estimate = read_csv(case['output_dir']/'estimate.csv')[0]
    final = read_csv(case['output_dir']/'iterations.csv')[-1]
    result['iterations'] = int(estimate['iterations'])
    result['orientation_status'] = estimate['orientation_status']
    result['geometry_rcond'] = float(status['diagnostics']['geometry_rcond'])
    result['init_gap'] = float(status['diagnostics']['init_gap'])
    result['flow_scale'] = float(estimate['flow_scale'])
    for field in ('objective_work','e_E','e_t','e_R','e_mu','e_g'):
        result[field] = float(final[field])
    motion = configparser.ConfigParser(); motion.read(case['source_dir']/'truth_motion.ini')
    t_true = [float(motion['truth']['t_'+k]) for k in ('x','y','z')]
    speed = norm(t_true); t_true = [v/speed for v in t_true]
    r_true = [float(motion['truth']['r_'+k]) for k in ('x','y','z')]
    if estimate['t_x']:
        result['candidate_translation_angle_deg'] = angle(numbers(estimate,'t_'), t_true)
        result['candidate_rotation_abs_error_rad_s'] = norm([a-b for a,b in zip(numbers(estimate,'R_'),r_true)])
    truth = read_csv(case['source_dir']/'truth_features.csv')
    observations = read_csv(case['input_path'])
    features = read_csv(case['output_dir']/'features.csv')
    true_energy = math.fsum(norm(numbers(row,'p_true_'))**2 for row in truth)/len(truth)
    observed_energy = math.fsum(norm(numbers(row,'p_'))**2 for row in observations)/len(observations)
    truth_residual = math.fsum(math.fsum((a-b)**2 for a,b in zip(numbers(o,'p_'),numbers(t,'p_true_'))) for o,t in zip(observations,truth))/len(truth)
    result['truth_parameters_objective_work'] = truth_residual/observed_energy
    result['candidate_fit_rms_relative_pct'] = 100*math.sqrt(result['objective_work']*observed_energy/true_energy)
    mu = [float(row['mu_est']) for row in features if row['mu_est']]
    mt = [float(row['mu_true']) for row in truth]
    if len(mu)==len(mt):
        result['candidate_negative_mu_count'] = sum(v<0 for v in mu)
        result['candidate_nearness_relative_rmse_pct'] = 100*math.sqrt(math.fsum(((a-b)/b)**2 for a,b in zip(mu,mt))/len(mu))
        am = math.fsum(mu)/len(mu); bm = math.fsum(mt)/len(mt)
        av = math.fsum((a-am)**2 for a in mu); bv = math.fsum((b-bm)**2 for b in mt)
        if av>0 and bv>0:
            result['candidate_nearness_correlation_pct'] = 100*math.fsum((a-am)*(b-bm) for a,b in zip(mu,mt))/math.sqrt(av*bv)
    result['candidate_only'] = result['status']!='Converged'
    for field in ('source_dir',):
        result[field] = str(result[field])
    result['solve_seconds'] = float(list(csv.DictReader(io.StringIO(stdout)))[0]['solve_seconds'])
    return result

def main():
    OUT.mkdir(exist_ok=True)
    protocol = {
      'purpose':'Diagnose fixed-point convergence using frozen original samples; not a replacement reproduction run',
      'source_manifest':str(BASE/'manifest.ini'),
      'source_manifest_sha256':sha(BASE/'manifest.ini'),
      'solver_source_sha256':sha(REPO/'src/solver.cpp'),
      'libfof_core_sha256':sha(REPO/'build/libfof_core.a'),
      'libfof_experiments_sha256':sha(REPO/'build/libfof_experiments.a'),
      'driver_sha256':sha(DRIVER),
      'driver_source_sha256':sha(OUT/'diagnostic_driver.cpp'),
      'sample_selection':'FOV 4, 8, 16 degrees; trial indexes 0, 1, 2 fixed before rerunning',
      'max_iterations':BUDGETS,
      'all_other_solver_options':'unchanged defaults from source paper-fixed-point-v1',
      'trace':'record_trace=false, retains final iteration',
      'controls':'no_noise replaces p_measured with recorded p_true, preserving d and point IDs; solver never receives truth',
      'parallelism':3,
      'time_budget_seconds':240,
      'cases':[]
    }
    cases=[]
    for fov,scan in SAMPLES:
      for trial in (0,1,2):
        source = BASE/f'groups/g8/trials/s{scan:03}/t{trial:06}'
        obs = read_csv(source/'observations.csv'); truth=read_csv(source/'truth_features.csv')
        control=OUT/'controls'/f'fov{fov:03}_trial{trial:03}_no_noise.csv'
        control.parent.mkdir(exist_ok=True)
        with control.open('w',newline='') as f:
          writer=csv.writer(f,lineterminator='\n');writer.writerow(('id','d_x','d_y','d_z','p_x','p_y','p_z'))
          for o,t in zip(obs,truth):
            assert o['id']==t['id']
            writer.writerow((o['id'],o['d_x'],o['d_y'],o['d_z'],t['p_true_x'],t['p_true_y'],t['p_true_z']))
        for noise_mode,input_path in (('original_5pct',source/'observations.csv'),('no_noise',control)):
          for budget in BUDGETS:
            case={'fov_deg':fov,'trial_index':trial,'noise_mode':noise_mode,'max_iterations':budget,
                  'source_dir':source,'input_path':input_path,
                  'input_sha256':sha(input_path),
                  'output_dir':OUT/'runs'/f'fov{fov:03}_trial{trial:03}_{noise_mode}_max{budget}'}
            cases.append(case)
            protocol['cases'].append({k:str(v) if isinstance(v,Path) else v for k,v in case.items()})
    (OUT/'protocol.json').write_text(json.dumps(protocol,indent=2)+'\n')
    started=time.monotonic()
    def run(case):
      command=[str(DRIVER),'--input',str(case['input_path']),'--output-dir',str(case['output_dir']),'--max-iterations',str(case['max_iterations'])]
      if time.monotonic()-started>protocol['time_budget_seconds']:
        return {'status':'SkippedTimeBudget','command':command}
      begin=time.monotonic()
      completed=subprocess.run(command,capture_output=True,text=True,timeout=50)
      result=assess(case,completed.stdout,completed.returncode,time.monotonic()-begin)
      result['command']=command;result['stderr']=completed.stderr
      return result
    results=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
      futures=[pool.submit(run,case) for case in cases]
      for future in concurrent.futures.as_completed(futures):
        result=future.result();results.append(result)
        with (OUT/'results.jsonl').open('a') as f:f.write(json.dumps(result)+'\n')
        print(json.dumps({k:result.get(k) for k in ('fov_deg','trial_index','noise_mode','max_iterations','status','iterations','e_t','e_g','candidate_translation_angle_deg')}),flush=True)
    results.sort(key=lambda r:(r.get('fov_deg',0),r.get('trial_index',0),r.get('noise_mode',''),r.get('max_iterations',0)))
    (OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    columns=['fov_deg','trial_index','noise_mode','max_iterations','status','iterations','solve_seconds','wall_seconds','objective_work','truth_parameters_objective_work','e_E','e_t','e_R','e_mu','e_g','geometry_rcond','init_gap','candidate_only','candidate_translation_angle_deg','candidate_rotation_abs_error_rad_s','candidate_fit_rms_relative_pct','candidate_nearness_correlation_pct','candidate_nearness_relative_rmse_pct','candidate_negative_mu_count','input_sha256','input_path','output_dir']
    with (OUT/'summary.csv').open('w',newline='') as f:
      writer=csv.DictWriter(f,columns,extrasaction='ignore',lineterminator='\n');writer.writeheader();writer.writerows(results)
    assert sha(REPO/'src/solver.cpp')==protocol['solver_source_sha256']
    print(json.dumps({'completed':len(results),'elapsed_seconds':time.monotonic()-started,'source_unchanged':True}),flush=True)

if __name__=='__main__':main()
