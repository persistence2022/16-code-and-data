from pathlib import Path
import pandas as pd
import numpy as np
here = Path(__file__).resolve().parent
base = here.parent / 'research_base'
outputs = here.parent / 'outputs' / 'diameter'
outputs.mkdir(exist_ok=True, parents=True)
research = base / 'research'
geom = pd.read_csv(research / 'reference_results/mechanisms/geometry_counterfactuals.csv')
curves = pd.read_csv(research / 'sources/design_benchmarks/published_design_curves.csv')
curves = curves[(curves.series == '3D') & curves.regime.str.endswith('_ult') & (curves.visible == 1) & (curves.x_value >= 0) & (curves.y_value >= 0)]
results = []
for row in geom[(geom.treatment == 'Updated') & (geom.D_ratio == 1)].itertuples():
    sub = curves[curves.case_id == row.case_id].sort_values('x_value', kind='stable').drop_duplicates('x_value')
    x, y = (sub.x_value.to_numpy(), sub.y_value.to_numpy())
    if x[0] > 0:
        x, y = (np.r_[0.0, x], np.r_[0.0, y])

    def crossing(h):
        idx = np.flatnonzero((y[:-1] - h) * (y[1:] - h) <= 0)
        vals = [x[i] + (h - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]) for i in idx if y[i + 1] != y[i]]
        return vals[0] if vals and np.ptp(vals) < 1e-08 else np.nan
    H = row.H_N
    href = np.interp(row.D_m / 10, x, y)
    assert abs(H / href - row.load_fraction) < 1e-10
    vc = crossing(H)
    assert np.isfinite(vc)
    vl = np.maximum(0.0, crossing(H - sub.y_halfstroke.max()) - sub.x_halfstroke.max())
    vh = crossing(H + sub.y_halfstroke.max()) + sub.x_halfstroke.max()
    results.append([row.case_id, row.load_fraction, H / 1000000.0, vc, row.w_m, 100 * (row.w_m / vc - 1), vl, vh, row.w_m / row.D_m, row.w_m <= row.D_m / 10])
pd.DataFrame(results, columns=['profile', 'fraction', 'H_MN', 'v3D_m', 'v0_m', 'fixed_force_error_pct', 'line_width_low_m', 'line_width_high_m', 'v0_over_D0', 'nominal_ok']).to_csv(outputs / 'inverse_benchmarks.csv', index=False)
a = pd.read_csv(base / 'auxiliary_evaluation/plotting/reference_results/data_formal.csv')
out = a[['geometry_id', 'split', 'D_m', 't_m', 'L_m']].copy()
for name in ['updated', 'frozen', 'updated_linear', 'frozen_linear']:
    out[name + '_ok'] = a[[name + '_util' + str(i) for i in (1, 2, 3)]].max(axis=1) <= 1
for prefix, left, right in [('geometry', 'frozen', 'updated'), ('secant_geometry', 'frozen_linear', 'updated_linear'), ('combined', 'frozen_linear', 'updated')]:
    out[prefix + '_bias_pct'] = (a[left + '_q2'] / a[right + '_q2'] - 1) * 100
    out[prefix + '_flip'] = out[left + '_ok'] != out[right + '_ok']
out.to_csv(outputs / 'layered_comparisons.csv', index=False)
bd = research / 'design_baselines/reference_results'
fd = research / 'field_validation/reference_results'
cm = pd.read_csv(bd / 'curve_metrics.csv')
fm = pd.read_csv(fd / 'field_metrics.csv')
summary = cm.groupby(['case_id', 'regime']).agg(scenario_count=('ratio_endpoint', 'size'), endpoint_ratio_min=('ratio_endpoint', 'min'), endpoint_ratio_max=('ratio_endpoint', 'max'), NMAE_min=('NMAE', 'min'), NMAE_max=('NMAE', 'max')).reset_index()
summary['scope'] = 'Range across all specified model assumptions'
summary.to_csv(outputs / 'scenario_range_summary.csv', index=False)
items = []
for pile_id, group in fm.groupby('pile_id', sort=False):
    item = {'pile_id': pile_id, 'site': group.site.iloc[0]}
    group = group.set_index('scenario_id')
    for c, unit in [('Kinit', 'MN_m'), ('H01D', 'kN')]:
        a = group[c + '_pred_' + unit]
        item[c + '_increase_full_vs_p_only_percent'] = 100 * (a['PISA_full'] / a['PISA_p_only'] - 1)
    item['scope'] = 'Numerical component intervention'
    items.append(item)
pd.DataFrame(items).to_csv(outputs / 'component_intervention_effects.csv', index=False)
items = []
for (site, scenario), group in fm.groupby(['site', 'scenario_id']):
    item = {'site': site, 'scenario_id': scenario, 'physical_piles': len(group), 'paired_loading_units': group.pair_group.nunique()}
    for name in ('Kinit_relative_error', 'H01D_relative_error'):
        a = 100 * group[name]
        for fn in ('mean', 'min', 'max', 'mean_absolute'):
            item[name + '_' + fn + '_percent'] = a.abs().mean() if fn == 'mean_absolute' else getattr(a, fn)()
    items.append(item)
pd.DataFrame(items).to_csv(outputs / 'paired_site_descriptive_metrics.csv', index=False)
