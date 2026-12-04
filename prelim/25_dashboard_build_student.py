"""Build the separate offline student UI using saved results only; no training.
Run: python3 prelim/25_dashboard_build_student.py
"""
import csv
import hashlib
import json
import pathlib
import re
import shutil
import subprocess

H = pathlib.Path(__file__).resolve().parent
SRC = H / 'dashboard_student'
BASE = H / 'dashboard'
OUT = H / 'results/brca_prelim/dashboard'
RESULTS = OUT.parent
ROOT = H.parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def original_snapshot():
    # Verify preservation against this project's current files; no bundled data or
    # machine-specific manifest is needed by the shareable UI source package.
    paths = [H / '25_dashboard_build.py', *BASE.glob('*'),
             *OUT.glob('*.html'), OUT / 'data.json']
    paths += [RESULTS / n for n in [
        'assump_A3_elasticity.csv', 'assump_A4_r2.csv',
        'oof_predictions.csv', 'oof_predictions_e3.csv', 'oof_predictions_e6.csv']]
    return {p: sha(p) for p in paths if p.is_file() and p.name not in {
        'BRCA_subtype_dashboard_student.html', 'artifact_student.html'}}


def verify_originals(snapshot):
    for path, expected in snapshot.items():
        if not path.exists() or sha(path) != expected:
            raise RuntimeError('Original file changed: ' + str(path))


def records(name):
    path = RESULTS / name
    if not path.exists():
        print('Optional result missing:', name)
        return []
    return list(csv.DictReader(path.open()))


def saved_f1(rows, rep, model):
    """Same per-repeat pooled F1 definition; operate on saved predictions only."""
    from sklearn.metrics import f1_score
    import numpy as np
    chosen = [r for r in rows if r['rep'] == rep and r['model'] == model and not r.get('shuffle_seed')]
    if not chosen:
        return None
    per = []
    for repeat in sorted({r['repeat'] for r in chosen}):
        rr = [r for r in chosen if r['repeat'] == repeat]
        y = [int(r['y_true']) for r in rr]
        p = np.array([[float(r['p_' + c]) for c in ['LumA', 'LumB', 'HER2E', 'Basal']] for r in rr])
        per.append((f1_score(y, p.argmax(1), average='macro'),
                    f1_score(y, p.argmax(1), labels=[2], average=None)[0]))
    return dict(rep=rep, model=model, f1_macro=float(np.mean([v[0] for v in per])),
                f1_HER2E=float(np.mean([v[1] for v in per])))


def main():
    required = [SRC / 'template.html', SRC / 'ui.js', BASE / 'core.js',
                BASE / 'check.js', OUT / 'data.json']
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise FileNotFoundError('Required existing project files missing:\n' + '\n'.join(missing))
    snapshot = original_snapshot()
    node = shutil.which('node')
    if not node:
        raise RuntimeError('Node.js is required for syntax and model checks; add its bin directory to PATH.')
    # Reuse the professor's existing calculation/check files without bundling copies.
    for path in [BASE / 'core.js', SRC / 'ui.js', BASE / 'check.js']:
        subprocess.run([node, '--check', str(path)], check=True)
    subprocess.run([node, str(BASE / 'check.js'), str(BASE / 'core.js'), str(OUT / 'data.json')], check=True)
    data = json.loads((OUT / 'data.json').read_text())
    base, e3, e6 = (records('oof_predictions' + suffix + '.csv') for suffix in ['', '_e3', '_e6'])
    extra = dict(a3=records('assump_A3_elasticity.csv'), a4=records('assump_A4_r2.csv'),
                 weighted=[s for s in [saved_f1(base, 'delta', 'EN'), saved_f1(e6, 'delta_w', 'EN')] if s],
                 adasyn=[s for rep in ['mrna', 'delta'] for model, rows in [('EN', base), ('EN-adasyn', e3), ('EN-none', e3)]
                         if (s := saved_f1(rows, rep, model))])
    data['student_assump'] = extra
    bio = RESULTS / 'gene_bio.json'   # prelim/27_gene_bio.py 출력 (집계만)
    data['bio'] = json.loads(bio.read_text(encoding='utf-8')) if bio.is_file() else None
    body = (SRC / 'template.html').read_text()
    packed = json.dumps(data, ensure_ascii=False, separators=(',', ':')).replace('</', '<\\/')
    for placeholder, value in [('DATA', packed), ('CORE', (BASE / 'core.js').read_text()), ('UI', (SRC / 'ui.js').read_text())]:
        assert body.count('/*' + placeholder + '*/') == 1
        body = body.replace('/*' + placeholder + '*/', value)
    assert not re.search(r'TCGA[.-][A-Z0-9]{2}[.-][A-Z0-9]{4}', body), 'Patient ID found'
    assert not re.search(r'https?://', re.sub(r'xmlns="http://www.w3.org/2000/svg"', '', body)), 'External URL found'
    full = '<!doctype html>\n<html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">\n' + body.replace('</style>', '</style>\n</head><body>', 1) + '\n</body></html>\n'
    (OUT / 'BRCA_subtype_dashboard_student.html').write_text(full)
    (OUT / 'artifact_student.html').write_text(body)
    verify_originals(snapshot)
    print('PASS: JavaScript syntax, six virtual patients, original SHA256 preservation')
    print('Built:', OUT / 'BRCA_subtype_dashboard_student.html', f'({len(full.encode()):,} bytes)')


if __name__ == '__main__':
    main()
