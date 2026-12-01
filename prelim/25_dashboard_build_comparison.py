"""Refresh the supplied standalone dashboard's comparison tab using saved results."""
import hashlib
import json
import pathlib
import re
import subprocess
import tempfile

import numpy as np
import pandas as pd

import gainx as gx

ROOT = pathlib.Path(__file__).resolve().parent.parent
HTML = ROOT / 'BRCA_subtype_dashboard_student_model_comparison.html'
SRC = ROOT / 'prelim/dashboard_student/model_comparison.js'
COMPARE = ROOT / 'compare/20261028_nested_cv'
XGB = ROOT / 'experiments/brca_delta_r7_xgb_5000_20261128'
THREE = ROOT / 'experiments/brca_three_way_gene_count_20261130'
PROBS = ['p_' + c for c in gx.CLASSES]
KEY = ['repeat', 'fold', 'patient']


def aligned(rows, splits):
    rows = rows.set_index(KEY).sort_index()
    assert rows.index.equals(splits.index), 'OOF records must match the shared test splits'
    return rows


def scores(rows, levels, dashboard=False):
    metrics = {}
    for key, group in rows.groupby(level=levels):
        group = group.sort_index(level='patient')
        probs = group[PROBS].to_numpy()
        if dashboard:
            # The original dashboard normalized before calling full_metrics.
            probs = probs / probs.sum(axis=1, keepdims=True)
        metrics[key] = gx.full_metrics(group.y_true.to_numpy(), probs)
    return pd.DataFrame.from_dict(metrics, orient='index')


def summary(repeats):
    return {key: [float(repeats[key].mean()), float(repeats[key].std(ddof=1))]
            for key in repeats}


def compare_summary(model, repeats):
    for key, stats in summary(repeats).items():
        np.testing.assert_allclose(stats, model['metrics'][key], atol=5.01e-7, rtol=0)


def patient_predictions(rows):
    return {repeat: [g.droplevel(['repeat', 'fold']).sort_index()[PROBS].to_numpy().argmax(1)]
            for repeat, g in rows.groupby(level='repeat')}


def build_data(data):
    source = COMPARE / 'claude'
    splits = pd.read_csv(COMPARE / 'splits_outer.csv').set_index(KEY).sort_index()
    fixed = pd.read_csv(source / 'oof_fixed.csv')
    saved = pd.read_csv(source / 'results_fixed_all.csv')
    saved_nested = pd.read_csv(source / 'results_nested_all.csv')
    selection = pd.read_csv(source / 'nested_selection.csv')
    models = {m['id']: m for m in data['models']}

    def validate_labels(rows):
        assert rows.reset_index().groupby('patient').y_true.nunique().eq(1).all()
        if 'y_true' in splits:
            np.testing.assert_array_equal(rows.y_true, splits.y_true)

    def fixed_scores(classifier, representation):
        rows = aligned(fixed[(fixed.classifier == classifier)
                             & (fixed.representation == representation)], splits)
        validate_labels(rows)
        repeats = scores(rows, 'repeat')
        reference = saved[(saved.classifier == classifier)
                          & (saved.representation == representation)].set_index('repeat')
        np.testing.assert_allclose(repeats, reference[repeats.columns], atol=1e-12,
                                   err_msg=f'{classifier} {representation}')
        return rows, repeats

    index = ['mrna', 'concat', 'delta', 'channels']
    inputs = {}
    reference, reference_repeat = fixed_scores('ElasticNet', 'delta')
    reference_pred = patient_predictions(reference)
    y = reference.xs(0, level='repeat').droplevel('fold').sort_index().y_true.to_numpy()
    for rep, model in zip(index, data['compare_inputs'], strict=True):
        rows, repeat = fixed_scores('ElasticNet', rep)
        np.testing.assert_array_equal(reference.y_true, rows.y_true)
        compare_summary(model, repeat)
        fold = scores(rows, ['repeat', 'fold'])
        assert set(fold.index) == {(r, f) for r in range(3) for f in range(5)}
        delta = gx.bootstrap_contrast(y, patient_predictions(rows), reference_pred)
        np.testing.assert_allclose(delta[0], repeat.f1_macro.mean() - reference_repeat.f1_macro.mean())
        inputs[model['id']] = {
            'folds': [dict(repeat=r, fold=f, **v.to_dict()) for (r, f), v in fold.iterrows()],
            'delta': list(delta[:3]),
        }

    # The original repeat aggregation reads the parts directly. Reading the merged
    # CSV again can perturb tied probabilities for rank and calibration metrics.
    parts = pd.concat([pd.read_csv(path) for path in sorted((source/'parts').glob('oof_*.csv'))])
    fixed_r7 = parts[(parts.design=='fixed') & (parts.representation=='channels')]
    fixed_folds = {}
    fixed_metrics = {}
    labels = pd.read_csv(ROOT / 'data/brca/dependent_variables.csv', index_col=0).Label
    assert len(data['compare_fixed_r7']) == 15
    for model in data['compare_fixed_r7']:
        classifier = model['id'].removeprefix('fixed_')
        rows = aligned(fixed_r7[fixed_r7.classifier==classifier], splits)
        merged = aligned(fixed[(fixed.classifier==classifier)&(fixed.representation=='channels')], splits)
        np.testing.assert_allclose(rows[PROBS], merged[PROBS], atol=2e-16, rtol=0)
        repeat = scores(rows, 'repeat')
        reference = saved[(saved.classifier==classifier)&(saved.representation=='channels')].set_index('repeat')
        np.testing.assert_allclose(repeat.f1_macro, reference.f1_macro, atol=1e-12, rtol=0)
        fixed_metrics[model["id"]] = summary(reference[repeat.columns])
        np.testing.assert_array_equal(rows.y_true, labels.loc[rows.index.get_level_values('patient')])
        compare_summary(model, reference[repeat.columns])
        fold = scores(rows, ['repeat', 'fold']).replace([np.inf, -np.inf], np.nan)
        assert set(fold.index) == {(r, f) for r in range(3) for f in range(5)}
        fixed_folds[model['id']] = [
            dict(repeat=r, fold=f, **{key: float(value) for key, value in row.items() if pd.notna(value)})
            for (r, f), row in fold.iterrows()
        ]
    nested_metrics = {}
    for model in models.values():
        if model['group'] != 'nested' or model['id'] == 'n_GAIN':
            continue
        classifier = model['id'].removeprefix('n_')
        repeat = saved_nested[saved_nested.classifier == classifier].set_index('repeat').drop(
            columns='classifier')
        assert set(repeat.index) == {0, 1, 2}
        nested_metrics[model['id']] = summary(repeat)
        selected = selection[selection.classifier == classifier]
        assert not selected.duplicated(['repeat', 'fold']).any() and len(selected) == 15
        assert selected.representation.value_counts().to_dict() == data['compare_selection'][model['id']]
    return dict(inputs=inputs, nestedMetrics=nested_metrics, fixedFolds=fixed_folds, fixedMetrics=fixed_metrics,
                followUp=follow_up(splits, labels))


def read_json(path):
    return json.loads(path.read_text())


def sha(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def follow_up(splits, labels):
    """Check shared splits, fitted provenance and gene order before joining experiments."""
    prior = read_json(XGB/'full/manifest.json')
    config = read_json(THREE/'results/settings_and_versions.json')
    assert config['xgboost'] == prior
    assert prior['genes'] == list(range(500, 5001, 500))
    for record in (prior, config['ann']):
        for path, expected in record['source_sha256'].items():
            assert sha(ROOT/path) == expected, path
    genes = pd.read_csv(ROOT/'data/brca/mRNA_NormCount.csv', usecols=[0], index_col=0).index
    gene_pos = {name: i for i, name in enumerate(genes)}
    for r, f in splits.index.droplevel('patient').unique():
        name = f'r{r}_f{f}.json'
        old = read_json(XGB/'full/rankings'/name)
        for k in prior['genes']:
            ann = read_json(THREE/'ann/checkpoints'/f'k{k}_r{r}_f{f}.json')
            assert ann['selected'] == sorted(old['gene'][:k], key=gene_pos.__getitem__)

    def checked(folder, column, expected_genes, methods):
        summary = pd.read_csv(folder/'results/summary.csv').set_index([column,'genes']).sort_index()
        oof = pd.read_csv(folder/'results/oof_predictions.csv')
        repeats = pd.read_csv(folder/'results/repeat_scores.csv').set_index([column,'genes','repeat'])
        assert set(summary.index) == {(m,k) for m in methods for k in expected_genes}
        assert set(oof.groupby([column,'genes']).groups) == set(summary.index)
        for (method,k), group in oof.groupby([column,'genes']):
            rows = aligned(group,splits)
            np.testing.assert_array_equal(rows.y_true,labels.loc[rows.index.get_level_values('patient')])
            vals = scores(rows,'repeat').f1_macro
            np.testing.assert_allclose(vals,repeats.loc[(method,k),'f1_macro'],atol=1e-12,rtol=0)
            np.testing.assert_allclose([vals.mean(),vals.std(ddof=1)],
                                       summary.loc[(method,k),['f1_macro_mean','f1_macro_sd']].astype(float),
                                       atol=1e-12,rtol=0)
        return summary, oof

    old, old_oof = checked(XGB,'input', prior['genes'], ('delta','R7'))
    three, three_oof = checked(THREE,'method', prior['genes'], ('A','B','C'))
    cols = KEY + ['genes','y_true',*PROBS]
    for kind, method in [('delta','B'),('R7','C')]:
        old_rows = old_oof[old_oof.input==kind]
        pd.testing.assert_frame_equal(
            three_oof[three_oof.method==method][cols].sort_values(KEY+['genes']).reset_index(drop=True),
            old_rows[cols].sort_values(KEY+['genes']).reset_index(drop=True))

    def trend(frame, mapping):
        return {label: [dict(genes=int(k), mean=float(row.f1_macro_mean), sd=float(row.f1_macro_sd))
                        for k,row in frame.loc[key].sort_index().iterrows()]
                for key,label in mapping.items()}

    return dict(xgb=trend(old,{'delta':'delta','R7':'r7'}),
                three=trend(three,{'A':'ann','B':'delta','C':'r7'}))


def prune_tabs(html):
    """Remove tab destinations while retaining shared data for the remaining views."""
    removed = 'glasso|assump|rf|external'
    html = re.sub(r'^ *<button role="tab" data-tab="(?:' + removed + r')"[^>]*>[^<]*</button>\n', '', html, flags=re.M)
    html = re.sub(r'^<section class="tab" id="t-(?:' + removed + r')"[^>]*></section>\n', '', html, flags=re.M)
    for first, last in [('function forest(', '// ---------- 4. One subtype switch;'),
                        ('// ---------- 7. 외부 검증', '// ---------- 자체 점검 · 시작')]:
        if first in html:
            start = html.index(first)
            html = html[:start] + html[html.index(last, start):]
    return html.replace(
        '["overview", "models", "glasso", "assump", "genes", "tool", "rf", "external"].includes(start)',
        'Array.from(document.querySelectorAll("nav.tabs [data-tab]"), b => b.dataset.tab).includes(start)')


def main():
    html = HTML.read_text()
    packed = re.search(r'<script id="data" type="application/json">(.*?)</script>', html, re.S)[1]
    aggregate = json.dumps(build_data(json.loads(packed)), ensure_ascii=False, allow_nan=False)
    js = SRC.read_text().replace('/* COMPARISON_DATA */ null', aggregate)
    start = html.index('// ---------- 2. All metrics together;')
    end = html.index('function rocSvg(', start)
    updated = prune_tabs(html[:start] + js.rstrip() + '\n\n' + html[end:])
    # Validate every executable script before replacing the deliverable.
    with tempfile.TemporaryDirectory() as directory:
        for i, script in enumerate(re.findall(r'<script>(.*?)</script>', updated, re.S)):
            path = pathlib.Path(directory) / f'{i}.js'
            path.write_text(script)
            subprocess.run(['node', '--check', str(path)], check=True)
    tmp = HTML.with_suffix('.tmp')
    tmp.write_text(updated)
    tmp.replace(HTML)
    print(f'Validated original summaries, paired splits, selection counts and fold counts\n{HTML}')


if __name__ == '__main__':
    main()
