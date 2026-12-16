"""
-----------------------------------------------------------------------------------------
od_utils.py
-----------------------------------------------------------------------------------------
Goal of the script:
Shared functions of the ocular dominance (OD) analysis scripts:
- eye roles of a subject (FE-LE / AE-RE)
- loading of the OD image, pRF derivatives and stats of both eyes (fsnative)
- vertex selection (pRF post-fit thresholds applied to both eyes)
- per-run GLM sums of each eye on the common pRF regressor (as make_od_img.py)
- weighted statistics (median, quantiles, Pearson r, Deming slope) and FDR
-----------------------------------------------------------------------------------------
Written by Uriel Lascombes (uriel.lascombes@laposte.net)
-----------------------------------------------------------------------------------------
"""
# General imports
import os
import sys
import numpy as np
import pandas as pd

# Personal imports
sys.path.append("{}/../../../../analysis_code/utils".format(os.getcwd()))
from pycortex_utils import load_surface_pycortex, get_rois
from surface_utils import load_surface

EYES = ['LeftEye', 'RightEye']


def eye_roles(subject, participants_df):
    """
    Eye playing the role of FE-LE and AE-RE for a subject.
    Patients: FE-LE = fellow eye, AE-RE = amblyopic eye (participants.tsv amblyopic_eye).
    Controls: FE-LE = left eye, AE-RE = right eye.

    Returns
    -------
    roles : dict {'FE-LE': 'LeftEye'|'RightEye', 'AE-RE': 'LeftEye'|'RightEye'}
    group : 'patient' or 'control'
    """
    row = participants_df.set_index('participant_id').loc[subject]
    group = row['group']
    if group == 'patient':
        ambly_side = str(row['amblyopic_eye']).strip()[0]
        ae = 'LeftEye' if ambly_side == 'L' else 'RightEye'
    else:
        ae = 'RightEye'
    fe = 'RightEye' if ae == 'LeftEye' else 'LeftEye'
    return {'FE-LE': fe, 'AE-RE': ae}, group


def delta_logmar(participants_df):
    """Acuity difference between the eyes (logMAR AE - logMAR FE) of each subject (NaN if missing)."""
    lm = pd.to_numeric(participants_df['log_mar'], errors='coerce')
    lm_fe = pd.to_numeric(participants_df['log_mar_fellow'], errors='coerce')
    return dict(zip(participants_df['participant_id'], lm - lm_fe))


def weighted_median(x, w):
    """Weighted median: first value where the cumulative weight reaches half of the total."""
    return weighted_quantile(x, w, 0.5)


def weighted_quantile(x, w, q):
    """Weighted quantile (q between 0 and 1), finite values with positive weight only."""
    x, w = np.asarray(x, float), np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(w) & (w > 0)
    if ok.sum() == 0:
        return np.nan
    order = np.argsort(x[ok])
    cum_w = np.cumsum(w[ok][order])
    idx = min(np.searchsorted(cum_w, q * cum_w[-1]), ok.sum() - 1)
    return x[ok][order][idx]


def weighted_pearson(x, y, w):
    """Weighted Pearson correlation."""
    x, y, w = np.asarray(x, float), np.asarray(y, float), np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(w) & (w > 0)
    x, y, w = x[ok], y[ok], w[ok]
    if len(x) < 3:
        return np.nan
    mx, my = np.sum(w * x) / np.sum(w), np.sum(w * y) / np.sum(w)
    den = np.sqrt(np.sum(w * (x - mx) ** 2) * np.sum(w * (y - my) ** 2))
    return np.sum(w * (x - mx) * (y - my)) / den if den > 0 else np.nan


def weighted_deming_slope(x, y, w):
    """Slope of the weighted Deming (orthogonal) regression of y on x (symmetric in x and y)."""
    x, y, w = np.asarray(x, float), np.asarray(y, float), np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(w) & (w > 0)
    x, y, w = x[ok], y[ok], w[ok] / np.sum(w[ok]) if ok.sum() else w[ok]
    if len(x) < 3:
        return np.nan
    mx, my = np.sum(w * x), np.sum(w * y)
    sxx, syy, sxy = np.sum(w * (x - mx) ** 2), np.sum(w * (y - my) ** 2), np.sum(w * (x - mx) * (y - my))
    if sxy == 0:
        return np.nan
    return (syy - sxx + np.sqrt((syy - sxx) ** 2 + 4 * sxy ** 2)) / (2 * sxy)


def bh_fdr(p):
    """Benjamini-Hochberg FDR correction (NaN kept as NaN)."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv)
    q = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q_out = np.empty_like(q)
    q_out[order] = np.minimum(q, 1)
    out[ok] = q_out
    return out


def od_index(b_fe, b_ae):
    """OD index (FE - AE) / (FE + AE), defined where both betas are > 0."""
    b_fe, b_ae = np.asarray(b_fe, float), np.asarray(b_ae, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        od = (b_fe - b_ae) / (b_fe + b_ae)
    od[~((b_fe > 0) & (b_ae > 0))] = np.nan
    return od


def fn_specs(subject, task_name, preproc_prep, filtering, normalization, avg_method, analysis_name, dm_name):
    """File name templates (with {hemi} and {eye}) of the OD image and of the per-eye pRF files."""
    od_spec = f'{subject}_task-{task_name}{{hemi}}_{preproc_prep}_{filtering}_{normalization}_{avg_method}_{analysis_name}-css{dm_name}'
    eye_spec = f'{subject}_task-{task_name}{{eye}}{{hemi}}_{preproc_prep}_{filtering}_{normalization}_{avg_method}'
    return od_spec, eye_spec


def load_od_vertices(main_dir, project_dir, subject, analysis_info, task_name, normalization, avg_method,
                     analysis_name, rois_method_format, participants_df):
    """
    Load, for one subject (fsnative), the OD betas of both eyes and the pRF derivatives and stats
    of each eye, apply the pRF post-fit thresholds to both eyes and orient the eyes (FE-LE / AE-RE).

    Returns
    -------
    data : dict with full-length arrays (left then right hemisphere):
        'beta_fe', 'beta_ae', 'weight' (mean pRF R2 of both eyes, >= 0), 'ecc' (mean pRF eccentricity),
        'keep' (vertices passing the thresholds in both eyes), 'rois' (dict roi -> boolean mask),
        'roles', 'group', 'n_vert_L'
    None if a file is missing.
    """
    output_folder = analysis_info['output_folder']
    dm_name = analysis_info['dm_name']
    maps_css = analysis_info['maps_names_css']
    maps_stats = analysis_info['maps_names_css_stats']
    maps_od = analysis_info['maps_names_css_od']
    preproc_prep, filtering = analysis_info['preproc_prep'], analysis_info['filtering']

    prf_deriv_dir = f"{main_dir}/{project_dir}/derivatives/pp_data/{subject}/fsnative/{output_folder}/prf_derivatives"
    od_spec, eye_spec = fn_specs(subject, task_name, preproc_prep, filtering, normalization, avg_method, analysis_name, dm_name)
    od_fns = [f"{prf_deriv_dir}/{od_spec.format(hemi=h)}_od.func.gii" for h in ['_hemi-L', '_hemi-R']]
    deriv_fns = {eye: [f"{prf_deriv_dir}/{eye_spec.format(eye=eye, hemi=h)}_{analysis_name}-css{dm_name}_deriv.func.gii"
                       for h in ['_hemi-L', '_hemi-R']] for eye in EYES}
    stats_fns = {eye: [fn.replace(f'-css{dm_name}_deriv', f'-css{dm_name}_stats') for fn in deriv_fns[eye]] for eye in EYES}
    missing = [fn for fn in od_fns + sum(deriv_fns.values(), []) + sum(stats_fns.values(), []) if not os.path.isfile(fn)]
    if missing:
        print(f'[SKIP] {subject}: missing files {missing}')
        return None

    od = load_surface_pycortex(L_fn=od_fns[0], R_fn=od_fns[1], return_hemi_len=True)
    od_mat, n_vert_L = od['data_concat'], od['len_L']
    deriv = {eye: load_surface_pycortex(L_fn=deriv_fns[eye][0], R_fn=deriv_fns[eye][1])['data_concat'] for eye in EYES}
    stats = {eye: load_surface_pycortex(L_fn=stats_fns[eye][0], R_fn=stats_fns[eye][1])['data_concat'] for eye in EYES}

    # pRF post-fit thresholds, applied to each eye
    amp_th = analysis_info['prf_amp_th'][normalization]
    p_name = 'corr_pvalue_5pt' if analysis_info['stats_th'] == 0.05 else 'corr_pvalue_1pt'
    keep = np.ones(od_mat.shape[1], bool)
    for eye in EYES:
        d = lambda name: deriv[eye][maps_css.index(name)]
        with np.errstate(invalid='ignore'):
            keep &= ((d('prf_ecc') >= analysis_info['ecc_th'][0]) & (d('prf_ecc') <= analysis_info['ecc_th'][1])
                     & (d('prf_size') >= analysis_info['size_th'][0]) & (d('prf_size') <= analysis_info['size_th'][1])
                     & (d('prf_n') >= analysis_info['n_th'][0]) & (d('prf_n') <= analysis_info['n_th'][1])
                     & (d('prf_rsq') >= analysis_info['rsqr_th'])
                     & (d('amplitude') >= amp_th[0]) & (d('amplitude') <= amp_th[1]) & (d('amplitude') > 0)
                     & (stats[eye][maps_stats.index(p_name)] <= analysis_info['stats_th']))

    roles, group = eye_roles(subject, participants_df)
    beta = {'LeftEye': od_mat[maps_od.index('od_beta_le')], 'RightEye': od_mat[maps_od.index('od_beta_re')]}
    rsq = np.nanmean([deriv[eye][maps_css.index('prf_rsq')] for eye in EYES], axis=0)
    ecc = np.nanmean([deriv[eye][maps_css.index('prf_ecc')] for eye in EYES], axis=0)
    keep &= np.isfinite(beta['LeftEye']) & np.isfinite(beta['RightEye'])

    rois = get_rois(subject=subject, surf_format='fsnative', rois_type=rois_method_format,
                    mask=True, rois=None, hemis=None)
    return {'beta_fe': beta[roles['FE-LE']], 'beta_ae': beta[roles['AE-RE']],
            'weight': np.nan_to_num(np.clip(rsq, 0, None)), 'ecc': ecc, 'keep': keep, 'rois': rois,
            'roles': roles, 'group': group, 'n_vert_L': n_vert_L}


def run_glm_sums(main_dir, project_dir, subject, analysis_info, task_name, normalization, avg_method,
                 analysis_name, roles):
    """
    Per-run GLM sums of each eye on the common pRF regressor of both eyes (same model as
    make_od_img.py: pRF predictions z-scored on the whole concatenation and averaged, one
    intercept per run). Summing the sums over all runs gives the betas of make_od_img.py.

    Returns
    -------
    sums : dict with 'sxy' {'FE-LE', 'AE-RE'} -> array (n_runs, n_vertices) and 'sxx' array (n_runs, n_vertices),
           full length (left then right hemisphere); None if a file is missing.
    """
    output_folder = analysis_info['output_folder']
    dm_name = analysis_info['dm_name']
    TRs = analysis_info['TRs']
    preproc_prep, filtering = analysis_info['preproc_prep'], analysis_info['filtering']
    pp_dir = f"{main_dir}/{project_dir}/derivatives/pp_data"
    prf_fit_dir = f'{pp_dir}/{subject}/fsnative/{output_folder}/fit'
    func_dir = f"{pp_dir}/{subject}/fsnative/func/{preproc_prep}_{filtering}_{normalization}_{avg_method}"

    sxy_h, sxx_h = {cond: [] for cond in roles}, []
    for hemi in ['_hemi-L', '_hemi-R']:
        pred, bold = {}, {}
        for eye in EYES:
            fn_spec = f'{subject}_task-{task_name}{eye}{hemi}_{preproc_prep}_{filtering}_{normalization}_{avg_method}'
            pred_fn = f'{prf_fit_dir}/{fn_spec}_{analysis_name}-css{dm_name}_pred.func.gii'
            bold_fn = f'{func_dir}/{fn_spec}_bold.func.gii'
            if not (os.path.isfile(pred_fn) and os.path.isfile(bold_fn)):
                print(f'[SKIP] {subject}: missing {pred_fn} or {bold_fn}')
                return None
            print(f'Loading: {os.path.basename(pred_fn)}')
            pred[eye] = load_surface(pred_fn)[1].astype(float)
            print(f'Loading: {os.path.basename(bold_fn)}')
            bold[eye] = load_surface(bold_fn)[1].astype(float)
        n_trs, n_vert = bold['LeftEye'].shape
        n_runs = n_trs // TRs
        with np.errstate(divide='ignore', invalid='ignore'):
            pred_z = [np.nan_to_num((pred[e] - pred[e].mean(axis=0)) / pred[e].std(axis=0)) for e in EYES]
        x = ((pred_z[0] + pred_z[1]) / 2).reshape(n_runs, TRs, n_vert)
        x = x - x.mean(axis=1, keepdims=True)
        sxx_h.append((x ** 2).sum(axis=1))
        for cond, eye in roles.items():
            y = bold[eye].reshape(n_runs, TRs, n_vert)
            y = y - y.mean(axis=1, keepdims=True)
            sxy_h[cond].append((x * y).sum(axis=1))
    return {'sxy': {cond: np.hstack(v) for cond, v in sxy_h.items()}, 'sxx': np.hstack(sxx_h)}


def beta_from_sums(sums, items):
    """Beta of a set of (eye condition, run) items: sum of sxy / sum of sxx."""
    sxy = sum(sums['sxy'][cond][run] for cond, run in items)
    sxx = sum(sums['sxx'][run] for _, run in items)
    with np.errstate(divide='ignore', invalid='ignore'):
        return sxy / sxx


def half_map(b_fe, b_ae, mask, weight):
    """
    OD map of a half of the runs inside a ROI: (b_fe - b_ae) of each vertex divided by the
    weighted mean (b_fe + b_ae) of the ROI, so that every vertex is defined despite the
    noisier betas of a half (the pattern, compared between halves, is unchanged).
    """
    w = weight[mask]
    den = np.sum(w * b_fe[mask]) / np.sum(w) + np.sum(w * b_ae[mask]) / np.sum(w)
    return (b_fe[mask] - b_ae[mask]) / den
