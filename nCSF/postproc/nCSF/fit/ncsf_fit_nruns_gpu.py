"""
-----------------------------------------------------------------------------------------
ncsf_fit_nruns_gpu.py
-----------------------------------------------------------------------------------------
Goal of the script:
Simulate shorter nCSF experiments: for each k, the experiment is supposed to have stopped
after run k, and the nCSF fit of ncsf_fit_gpu.py (grid -> least squares -> bounded SGD,
same settings) is redone with runs 1..k only:
- first-{k}: fit on the mean of runs 1..k (= 'avg' of a k-run experiment)
             + extra map ncsf_rest_rsq: R2 of this fit on the mean of the runs not used (k+1..n)
- first-{k}: leave-one-run-out fits inside runs 1..k (= 'loo-avg' of a k-run experiment):
             fit on the k-1 other runs, ncsf_loo_rsq = R2 on the left-out run
- runs-{k+1}-{n}: fit on the mean of runs k+1..n, an estimate independent of runs 1..k
             (reference for the parameters of first-{k})
Runs are taken in their acquisition order (no random draws). The runs are averaged
(not concatenated), as in the main pipeline. Everything runs in one job per subject:
both hemispheres and every k, one after the other.
Fits already saved are skipped, so a job stopped by the time limit can be resubmitted.
-----------------------------------------------------------------------------------------
Differences with ncsf_fit_gpu.py:
- the runs are averaged inside the script from the individual preprocessed runs
  ({preproc_prep}_{filtering}_{normalization} folder), no averaged file is written
- the n in loo-avg-{n} is the left-out run (in the main pipeline, loo-avg-{n} does not
  necessarily leave run n out)
- no prediction files (they can be recomputed from the parameters)
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name
sys.argv[4]: analysis name (ex. nCSF, loads nCSF-analysis.yml)
sys.argv[5]: (optional) values of k, e.g. "2-9" (default) or "2,3,4,6,8"
-----------------------------------------------------------------------------------------
Output(s):
{output_folder}_nruns/first-{k:02d}/fit/*_avg_ncsf_fit.func.gii       (+ ncsf_rest_rsq)
{output_folder}_nruns/first-{k:02d}/fit/*_loo-avg-{run}_ncsf_fit.func.gii (+ ncsf_loo_rsq)
{output_folder}_nruns/runs-{k+1:02d}-{n:02d}/fit/*_avg_ncsf_fit.func.gii
maps: maps_names_ncsf (same layout as ncsf_fit_gpu.py)
-----------------------------------------------------------------------------------------
To run:
0. use a python environment where prfmodel is installed (https://github.com/popylar-org/prfmodel)
1. cd to function
>> cd ~/projects/pRF_analysis/nCSF/postproc/nCSF/fit
2. run python command (or submit with submit_ncsf_nruns_jobs_gpu.py)
python ncsf_fit_nruns_gpu.py [main directory] [project name] [subject name] [analysis name] [k values]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/nCSF/postproc/nCSF/fit
python ncsf_fit_nruns_gpu.py /scratch/mszinte/data nCSF sub-01 nCSF 2-9
-----------------------------------------------------------------------------------------
Written by Martin Szinte (martin.szinte@gmail.com)
and Uriel Lascombes (uriel.lascombes@laposte.net)
-----------------------------------------------------------------------------------------
"""
# Stop warnings
import warnings
warnings.filterwarnings("ignore")

import os
os.environ.setdefault("KERAS_BACKEND", "torch")                                    # must be set before keras/prfmodel are imported
import sys
import glob
import time
import datetime
from importlib.util import find_spec

PRFMODEL_URL = "https://github.com/popylar-org/prfmodel"
missing_packages = [package for package in ['prfmodel', 'keras', 'torch'] if find_spec(package) is None]
if missing_packages:
    raise ImportError("Missing python package(s) for the GPU nCSF fit: {}\nInstall prfmodel (>= 0.2.0), see {}\n"
                      "(current python: {})".format(', '.join(missing_packages), PRFMODEL_URL, sys.executable))

import numpy as np
import nibabel as nb
import keras
import torch
from keras import ops
torch._dynamo.config.automatic_dynamic_shapes = False                               # see prf_cssfit_gpu.py (torch recompilation crash)
from prfmodel.stimuli import CSFStimulus
from prfmodel.impulse import DerivativeTwoGammaImpulse
from prfmodel.models.csf import CSFModel
from prfmodel.models.csf.canonical import CanonicalCSFModel
from prfmodel.fitters import GridFitter, LeastSquaresFitter, SGDFitter
from prfmodel.fitters.adapter import Adapter
from prfmodel.utils import batched

# Personal imports
script_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.abspath(os.path.join(script_dir, "../../../../analysis_code/utils")))
sys.path.append(os.path.abspath(os.path.join(script_dir, "../../../utils")))
from settings_utils import load_settings
from surface_utils import load_surface, make_surface_image
from pycortex_utils import set_pycortex_config_file, get_rois
from prfmodel_utils import bounded_transform, clip_to_bounds
from ncsf_utils import (ncsf_stimulus_levels, ncsf_sequence_from_events, make_csf_tuning_free_width_l,
                        ncsf_aulcsf, ncsf_sfmax)

start_time = datetime.datetime.now()

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
subject = sys.argv[3]
analysis_name = sys.argv[4]
k_arg = sys.argv[5] if len(sys.argv) > 5 else "2-9"
if '-' in k_arg:
    k_lo, k_hi = (int(v) for v in k_arg.split('-'))
    k_values = list(range(k_lo, k_hi + 1))
else:
    k_values = [int(v) for v in k_arg.split(',')]

# Settings (same files and order as ncsf_fit_gpu.py)
base_dir = os.path.abspath(os.path.join(script_dir, "../../../../"))
settings_fns = [os.path.join(base_dir, project_dir, "settings.yml"),
                os.path.join(base_dir, project_dir, "prf-analysis.yml"),
                os.path.join(base_dir, project_dir, f"{analysis_name}-analysis.yml")]
analysis_info = load_settings([fn for fn in settings_fns if os.path.isfile(fn)])[0]

tr = analysis_info['TR']
output_folder = analysis_info['output_folder']
nCSF_session = analysis_info['nCSF_session']
task_names = analysis_info['analysis_task_names']
preproc_prep = analysis_info['preproc_prep']
filtering = analysis_info['filtering']
normalizations = analysis_info['normalization']
maps_names_ncsf = list(analysis_info['maps_names_ncsf'])
run_ncsf_fit_on_rois = analysis_info['run_ncsf_fit_on_rois']
fit_width_l = analysis_info.get('ncsf_fit_width_l', False)
width_l_fixed = analysis_info.get('ncsf_width_l', 0.68)
weight_deriv = analysis_info.get('ncsf_weight_deriv', -0.5)
grid_settings = analysis_info['ncsf_grid']
bounds = {k: tuple(v) for k, v in analysis_info['ncsf_bounds'].items()}
sgd_steps = analysis_info.get('sgd_num_steps', 1000)
sgd_lr = analysis_info.get('sgd_learning_rate', 0.01)
grid_batch_size = analysis_info.get('ncsf_grid_batch_size', 100)
max_sfmax = analysis_info.get('ncsf_max_sfmax', 50)
sf_levels, con_levels = ncsf_stimulus_levels(analysis_info['sf_minFreq'], analysis_info['sf_maxFreq'],
                                             analysis_info['sf_filtNum'], analysis_info['minCont'],
                                             analysis_info['maxCont'], analysis_info['contNum'])
csf_params = ["cs_peak", "sf_peak"] + (["width_l"] if fit_width_l else []) + ["width_r", "slope_crf"]
if not fit_width_l:
    grid_settings = {k: v for k, v in grid_settings.items() if k != 'width_l'}
    bounds = {k: v for k, v in bounds.items() if k != 'width_l'}

fmt = 'fsnative'                                                                   # individual runs are fitted in fsnative only
pp_dir = "{}/{}/derivatives/pp_data/{}/{}".format(main_dir, project_dir, subject, fmt)
nruns_dir = "{}/{}_nruns".format(pp_dir, output_folder)
events_dir = '{}/{}/{}/{}/func'.format(main_dir, project_dir, subject, nCSF_session)
if run_ncsf_fit_on_rois:
    set_pycortex_config_file("{}/{}/derivatives/pp_data/cortex".format(main_dir, project_dir))

# ------------ GRID (as ncsf_fit_gpu.py) ------------
grid_values = {name: np.geomspace(lo, hi, int(n)) for name, (lo, hi, n) in grid_settings.items()}
for name, (lower, upper) in bounds.items():
    if not lower < np.min(grid_values[name]) <= np.max(grid_values[name]) < upper:
        raise ValueError(f"Grid of {name} ({np.min(grid_values[name])}-{np.max(grid_values[name])}) "
                         f"must lie strictly inside its bounds ({lower}, {upper})")
grid_values.update({"weight_deriv": [weight_deriv], "baseline": [0.0], "amplitude": [1.0]})


def r2_rows(data, pred):
    """R2 of every vertex (rows), same definition as r2_score_surf (sklearn r2_score)"""
    ss_res = ((data - pred) ** 2).sum(1)
    ss_tot = ((data - data.mean(1, keepdims=True)) ** 2).sum(1)
    return 1 - ss_res / ss_tot


def fit_ncsf(model, stimulus, data):
    """grid -> least squares -> bounded SGD, same procedure and settings as ncsf_fit_gpu.py; data: (n vertices, n times)"""
    grid_fitter = GridFitter(model=model, stimulus=stimulus, compile_step=True)
    _, grid_params = grid_fitter.fit(data=data, parameter_values=grid_values, batch_size=grid_batch_size)
    ls_fitter = LeastSquaresFitter(model=model, stimulus=stimulus)
    _, ls_params = ls_fitter.fit(data=data, parameters=grid_params, slope_name="amplitude",
                                 intercept_name="baseline", batch_size=None)
    ls_params = clip_to_bounds(ls_params, bounds)
    adapter = Adapter([bounded_transform([name], lo, hi) for name, (lo, hi) in bounds.items()])
    sgd_fitter = SGDFitter(model=model, stimulus=stimulus, adapter=adapter, compile_step=True,
                           optimizer=keras.optimizers.Adam(learning_rate=sgd_lr))
    _, params = sgd_fitter.fit(data=data, init_parameters=ls_params, fixed_parameters=["weight_deriv"],
                               num_steps=sgd_steps)
    pred = ops.convert_to_numpy(batched(model)(stimulus, params, batch_size=len(params)))
    return params, pred


def fit_maps(params, r2_fit):
    """(n vertices, n maps) in the maps_names_ncsf layout of ncsf_fit_gpu.py"""
    width_l = params["width_l"].to_numpy() if fit_width_l else np.full(len(params), width_l_fixed)
    sf_min, sf_max = sf_levels[sf_levels > 0].min(), sf_levels.max()
    layout = {'width_r': params["width_r"], 'SFp': params["sf_peak"], 'CSp': params["cs_peak"], 'width_l': width_l,
              'crf_exp': params["slope_crf"], 'amp_1': params["amplitude"], 'bold_baseline': params["baseline"],
              'hrf_1': params["weight_deriv"], 'hrf_2': np.zeros(len(params)), 'ncsf_rsq': r2_fit,
              'auc': ncsf_aulcsf(params["cs_peak"], params["sf_peak"], width_l, params["width_r"], sf_min, sf_max),
              'normalize_auc': ncsf_aulcsf(params["cs_peak"], params["sf_peak"], width_l, params["width_r"],
                                           sf_min, sf_max, normalize=True, cs_max=100 / analysis_info['minCont']),
              'SFmax': ncsf_sfmax(params["cs_peak"], params["sf_peak"], params["width_r"], max_sfmax=max_sfmax)}
    return np.column_stack([np.asarray(layout[name], dtype=float) for name in maps_names_ncsf])


n_done, n_skipped = 0, 0
for task_name in task_names:
    # ------------ STIMULUS (identical in every run, required to average them) ------------
    events_fns = sorted(glob.glob('{}/{}_{}_task-{}_dir-PA_run-*_events.tsv'.format(
        events_dir, subject, nCSF_session, task_name)))                             # '_dir-PA_run-': no training run
    if not events_fns:
        raise FileNotFoundError(f"No events file for task '{task_name}' in {events_dir}")
    n_runs = len(events_fns)
    sf_seq, con_seq = ncsf_sequence_from_events(events_fns[0], sf_levels, con_levels)
    for other_fn in events_fns[1:]:
        sf_other, con_other = ncsf_sequence_from_events(other_fn, sf_levels, con_levels)
        if not (np.array_equal(sf_other, sf_seq) and np.array_equal(con_other, con_seq)):
            raise ValueError(f"stimulus sequence of {os.path.basename(other_fn)} differs from run 1: runs cannot be averaged")
    stimulus = CSFStimulus(sf=sf_seq, contrast=con_seq, frame_duration=tr)
    impulse_model = DerivativeTwoGammaImpulse(resolution=tr)
    if fit_width_l:
        ncsf_model = CanonicalCSFModel(csf_model=make_csf_tuning_free_width_l(), impulse_model=impulse_model)
    else:
        ncsf_model = CSFModel(width_l=width_l_fixed, impulse_model=impulse_model)
    ks = [k for k in k_values if 1 <= k < n_runs]                                  # k = n_runs: main pipeline (ncsf_gpu fit)
    print(f"{task_name}: {n_runs} runs, k = {ks}")

    for normalization in normalizations:
        for hemi in ['hemi-L', 'hemi-R']:
            run_fns = sorted(glob.glob("{}/func/{}_{}_{}/{}_{}_task-{}_dir-PA_run-*_{}_*_bold.func.gii".format(
                pp_dir, preproc_prep, filtering, normalization, subject, nCSF_session, task_name, hemi)))
            if len(run_fns) != n_runs:
                raise FileNotFoundError(f"{len(run_fns)} {hemi} bold files for {n_runs} events files ({normalization})")

            # ------------ LOAD THE RUNS ------------
            t0 = time.time()
            img, first = load_surface(fn=run_fns[0])
            n_vertices = first.shape[1]
            all_runs = [first] + [load_surface(fn=fn)[1] for fn in run_fns[1:]]
            valid = np.ones(n_vertices, dtype=bool)
            for data in all_runs:
                if data.shape[0] != len(sf_seq):
                    raise ValueError(f"Data have {data.shape[0]} TRs but the events file {len(sf_seq)} rows")
                valid &= ~np.isnan(data).any(axis=0) & (np.nanstd(data, axis=0) > 0)
            if run_ncsf_fit_on_rois:
                rois_method_format = analysis_info['rois_methods'][fmt][0]
                rois = analysis_info[rois_method_format]
                rois = list(rois.keys()) if isinstance(rois, dict) else rois
                roi_verts_dict = get_rois(subject, surf_format=fmt, rois_type=rois_method_format,
                                          mask=False, rois=rois, hemis=hemi)
                in_rois = np.zeros(n_vertices, dtype=bool)
                in_rois[np.unique(np.concatenate(list(roi_verts_dict.values()))).astype(int)] = True
                valid &= in_rois
            runs = np.stack([data[:, valid].T for data in all_runs]).astype('float32')   # (runs, vertices, times)
            del all_runs, first
            print(f"\n{hemi} {normalization}: {valid.sum()} vertices, {n_runs} runs loaded in {time.time() - t0:.0f} s")

            # ------------ FITS ------------
            # (folder, file label, training runs, left-out run) ; runs 0-based
            fits = []
            for k in ks:
                first_dir = "{}/first-{:02d}/fit".format(nruns_dir, k)
                fits.append((first_dir, 'avg', list(range(k)), None))
                if k >= 2:
                    for left_out in range(k):
                        fits.append((first_dir, 'loo-avg-{}'.format(left_out + 1),
                                     [r for r in range(k) if r != left_out], left_out))
                fits.append(("{}/runs-{:02d}-{:02d}/fit".format(nruns_dir, k + 1, n_runs), 'avg',
                             list(range(k, n_runs)), None))
            for out_dir, label, train, left_out in fits:
                fit_fn = "{}/{}_task-{}_{}_{}_{}_{}_{}_ncsf_fit.func.gii".format(
                    out_dir, subject, task_name, hemi, preproc_prep, filtering, normalization, label)
                if os.path.isfile(fit_fn):
                    n_skipped += 1
                    continue
                os.makedirs(out_dir, exist_ok=True)
                t0 = time.time()
                data = runs[train].mean(0)
                params, pred = fit_ncsf(ncsf_model, stimulus, data)
                maps = fit_maps(params, r2_rows(data, pred))
                names = list(maps_names_ncsf)
                if left_out is not None:                                              # R2 on the left-out run
                    maps = np.column_stack((maps, r2_rows(runs[left_out], pred)))
                    names.append('ncsf_loo_rsq')
                elif os.path.basename(os.path.dirname(out_dir)).startswith('first-') and max(train) + 1 < n_runs:
                    rest = runs[max(train) + 1:].mean(0)                                 # R2 on the runs not used
                    maps = np.column_stack((maps, r2_rows(rest, pred)))
                    names.append('ncsf_rest_rsq')
                fit_mat = np.full((n_vertices, len(names)), np.nan, dtype=float)
                fit_mat[valid] = maps
                nb.save(make_surface_image(data=fit_mat.T, source_img=img, maps_names=names), fit_fn)
                n_done += 1
                print(f"runs {[r + 1 for r in train]}{'' if left_out is None else f' (left out: run {left_out + 1})'} "
                      f"-> {os.path.relpath(fit_fn, nruns_dir)}: median R2 {np.median(maps[:, names.index('ncsf_rsq')]):.3f}"
                      f"{'' if len(names) == len(maps_names_ncsf) else f', {names[-1]} {np.median(maps[:, -1]):.3f}'} "
                      f"({time.time() - t0:.0f} s)", flush=True)
            del runs

print(f"\n{n_done} fits saved, {n_skipped} already done (skipped)")
if torch.cuda.is_available():
    print(f"Peak GPU memory: {torch.cuda.max_memory_allocated() / 1e9:.1f} GB "
          f"/ {torch.cuda.get_device_properties(0).total_memory / 1e9:.1f} GB")
end_time = datetime.datetime.now()
print("\nStart time:\t{}\nEnd time:\t{}\nDuration:\t{}".format(start_time, end_time, end_time - start_time))
