"""Build prelim/results/brca_prelim/gene_bio.json: aggregate-only biological context for the
student dashboard's gene tab (no patient-level values are written).

Inputs: TCGA-BRCA raw files used by the team (mRNA_NormCount.csv, methyl_NormBeta.csv,
dependent_variables.csv) and the gene list stored in the built student dashboard.
Run:  python prelim/27_gene_bio.py --raw <folder with the three CSVs>
"""
import argparse, json, pathlib, re
import numpy as np, pandas as pd

H = pathlib.Path(__file__).resolve().parent
OUT = H / 'results/brca_prelim/gene_bio.json'
DASH = H / 'results/brca_prelim/dashboard/data.json'
CLS = ['LumA', 'LumB', 'HER2', 'Basal']

# PAM50 genes grouped by function (common grouping; Parker 2009 appendix lists the 50 genes)
GROUPS = {
    'prolif': ('증식', 'ANLN BIRC5 CCNB1 CCNE1 CDC20 CDC6 NUF2 CENPF CEP55 EXO1 KIF2C NDC80 MELK MKI67 MYBL2 ORC6 PTTG1 RRM2 TYMS UBE2C UBE2T'),
    'lum': ('루미널·ER', 'ESR1 PGR FOXA1 BCL2 NAT1 SLC39A6 MLPH CXXC5 GPR160 BAG1 BLVRA MDM2 MMP11'),
    'her2': ('HER2 앰플리콘', 'ERBB2 GRB7 FGFR4 TMEM45B'),
    'basal': ('기저', 'FOXC1 KRT5 KRT14 KRT17 SFRP1 ACTR3B PHGDH EGFR MYC'),
}
PAM50 = set(' '.join(v for _, v in GROUPS.values()).split()) | {'CDH3', 'MAPT', 'MIA'}

REFS = {
    'P09': 'Parker et al., J Clin Oncol 2009 (PAM50)',
    'T12': 'TCGA Network, Nature 2012',
    'W08': 'Wirapati et al., Breast Cancer Res 2008',
    'C09': 'Cheang et al., J Natl Cancer Inst 2009',
    'V14': 'Veeraraghavan et al., Nat Commun 2014',
    'S94': 'Stein et al., EMBO J 1994',
    'R10': 'Ray et al., Cancer Res 2010',
    'F15': 'FOXCUT lncRNA, Mol Med Rep 2015',
    'H11': 'Hurtado et al., Nat Genet 2011',
    'L11': 'Lehmann et al., J Clin Invest 2011',
    'H10': 'Holm et al., Breast Cancer Res 2010',
    'E07': 'Easton et al., Nature 2007 (GWAS)',
}
# gene: (evidence, note, refs). evidence: pam50 | lit | weak
NOTES = {
    'CEP55': ('pam50', '세포분열(세포질분열) 유전자. LumA에서 낮음', ['P09']),
    'AURKA': ('lit', '유사분열 키나아제. 증식 모듈의 대표 유전자', ['W08']),
    'CENPA': ('lit', '동원체 단백질. 증식 유전자군', ['W08']),
    'FOXM1': ('lit', 'G2/M 전사인자. LumB·Basal의 증식을 이끄는 허브', ['T12']),
    'EXO1': ('pam50', 'DNA 복제·수선. 증식 유전자군', ['P09']),
    'SGO1': ('lit', '염색체 분리 유전자. 증식 유전자군과 함께 움직임', ['W08']),
    'MCM10': ('lit', 'DNA 복제 개시. 증식 유전자군', ['W08']),
    'KIF2C': ('pam50', '유사분열 모터 단백질. 증식 유전자군', ['P09']),
    'UBE2T': ('pam50', '증식 유전자. LumB에서 LumA보다 높음', ['P09']),
    'NUF2': ('pam50', '동원체 유전자. 증식 유전자군', ['P09']),
    'MYBL2': ('pam50', '세포주기 전사인자. 증식 유전자군', ['P09']),
    'BIRC5': ('pam50', 'Survivin. 증식 유전자군', ['P09']),
    'MKI67': ('pam50', 'Ki67. LumA/LumB를 가르는 임상 증식 지표', ['C09', 'P09']),
    'ATAD2': ('lit', '증식·ER 공동활성 인자. LumB에서 높음', ['W08']),
    'PRR11': ('weak', '증식 유전자군과 함께 움직임 (기능 근거 약함)', []),
    'ESR1': ('pam50', '에스트로겐 수용체(ER). 루미널의 핵심', ['P09', 'T12']),
    'PGR': ('pam50', '프로게스테론 수용체. ER 신호의 표적', ['P09']),
    'FOXA1': ('pam50', 'ER 파이오니어 인자. 루미널과 Basal을 가르는 허브', ['H11', 'T12']),
    'XBP1': ('lit', 'ER 표적 루미널 유전자', ['T12']),
    'TFF1': ('lit', '에스트로겐 반응 유전자. Basal에서 과메틸화·발현 저하', ['H11', 'H10']),
    'MLPH': ('pam50', '루미널 유전자. Basal에서 크게 낮음', ['P09']),
    'GATA3': ('lit', '루미널 전사인자. LumA에서 변이 빈번', ['T12']),
    'BCL2': ('pam50', '루미널 유전자(세포사 억제)', ['P09']),
    'NAT1': ('pam50', '루미널 유전자', ['P09']),
    'CCDC170': ('lit', 'ESR1 바로 옆 유전자. ESR1–CCDC170 융합이 공격적 ER+에서 보고', ['V14']),
    'TOX3': ('lit', '유방암 GWAS 위험 유전자. 루미널에서 높음', ['E07']),
    'MAPT-AS1': ('lit', 'PAM50 유전자 MAPT의 안티센스 전사체. LumA에서 높음', ['P09']),
    'ABCC11': ('weak', 'Basal에서 메틸화 높고 발현 낮음 (기능 근거 약함)', []),
    'ERBB2': ('pam50', 'HER2 유전자 자체. 17q12 앰플리콘', ['P09', 'T12']),
    'GRB7': ('pam50', 'ERBB2와 함께 증폭되는 17q12 앰플리콘 유전자', ['S94', 'P09']),
    'TMEM45B': ('pam50', 'Parker 2009가 HER2-E 대표 유전자로 언급', ['P09']),
    'FGFR4': ('pam50', 'HER2E형에서 높은 수용체 티로신 키나아제', ['P09', 'T12']),
    'FOXC1': ('pam50', 'Basal-like 전사인자 표지자', ['R10', 'P09']),
    'FOXCUT': ('lit', 'FOXC1 프로모터 상류 lncRNA. FOXC1과 함께 Basal에서 높음', ['F15']),
    'KRT5': ('pam50', '기저 케라틴', ['P09', 'T12']),
    'KRT14': ('pam50', '기저 케라틴. LumB에서 낮음', ['P09']),
    'KRT17': ('pam50', '기저 케라틴', ['P09', 'T12']),
    'SFRP1': ('pam50', '기저 유전자 (Wnt 억제)', ['P09']),
    'EGFR': ('pam50', 'HER1. Basal·HER2E에서 높음', ['P09', 'T12']),
    'TRIM55': ('weak', 'CpG 채널로 선택. 아형 관련 문헌 없음', []),
    'NXNL2': ('weak', 'LumA에서 높고 HER2·Basal에서 낮음. 문헌 없음', []),
    'NPY1R': ('weak', 'LumA에서 높고 HER2에서 낮음. 문헌 확인 필요', []),
    'MPHOSPH6': ('weak', 'HER2에서 가장 높음. 기전 문헌 확인 필요', []),
    'FA2H': ('weak', 'HER2에서 높음 (두 모델 공통). 문헌 확인 필요', []),
    'MFSD2A': ('weak', 'HER2에서 높음 (두 모델 공통). 문헌 확인 필요', []),
    'IGF2BP3': ('weak', 'Basal에서 높고 메틸화 낮음', []),
    'CST2': ('weak', 'LumA에서 높음. SGL이 LumA에 15/15 선택', []),
    'PCSK9': ('weak', 'SGL이 LumA(+)·LumB(−)에 반대 부호로 선택', []),
    'GRB14': ('weak', 'SGL이 LumA(+)·LumB(−) CpG 채널에 반대 부호로 선택', []),
    'AMIGO2': ('weak', 'SGL이 LumB에 14/15 선택. 문헌 없음', []),
}
SUBTYPES = [
    ('LumA', '증식 ↓ · 루미널 ↑', ['예후 가장 좋음, 위험 점수(ROR)에서 유일한 음수 계수 (P09)',
                                   'PIK3CA 변이 45%, MAP3K1·GATA3 변이, TP53 12% (T12)']),
    ('LumB', '루미널 ↑ · 증식 ↑', ['ER+이지만 증식이 높음 = LumA와 증식 수준으로 구분 (P09, C09)',
                                   '메틸화가 가장 많은 그룹에 몰림, TP53·PIK3CA 각 29% (T12)']),
    ('HER2', 'HER2 앰플리콘 ↑ · 루미널 ↓', ['ERBB2·GRB7·FGFR4·TMEM45B 높음 (P09)',
                                           'HER2 증폭 80%, TP53 72%; 임상 HER2+의 약 절반만 HER2E (T12)']),
    ('Basal', '기저 ↑ · 루미널 ↓↓ · 증식 ↑', ['FOXC1·케라틴 5/14/17 높고 FOXA1·ESR1 낮음 (P09, T12)',
                                              'TP53 80%, 메틸화가 가장 적음, 난소암과 닮음 (T12)']),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', required=True, help='folder with mRNA_NormCount.csv, methyl_NormBeta.csv, dependent_variables.csv')
    a = ap.parse_args()
    raw = pathlib.Path(a.raw)
    y = pd.read_csv(raw / 'dependent_variables.csv', index_col=0)['Label'].map(dict(enumerate(CLS)))
    E = np.log1p(pd.read_csv(raw / 'mRNA_NormCount.csv', index_col=0)[y.index])
    genes = [g['g'] for g in json.loads(DASH.read_text(encoding='utf-8'))['genes']]
    want = [g for g in dict.fromkeys(genes + sorted(PAM50) + list(NOTES)) if g in E.index]

    def zs(v):
        sd = v.std()
        return [round(float((v[y == c].mean() - v[y != c].mean()) / sd), 2) if sd > 0 else 0.0 for c in CLS]

    # group scores: mean of per-gene standardized expression
    Z = E.sub(E.mean(axis=1), axis=0).div(E.std(axis=1).replace(0, np.nan), axis=0)
    score = {k: Z.loc[[g for g in v.split() if g in Z.index]].mean() for k, (_, v) in GROUPS.items()}
    group_z = {k: zs(s) for k, s in score.items()}
    S = pd.DataFrame(score)

    lab = (y == 'LumA') | (y == 'LumB')
    sd_ab = E.loc[:, lab].std(axis=1)
    dab = (E.loc[:, y == 'LumB'].mean(axis=1) - E.loc[:, y == 'LumA'].mean(axis=1)) / sd_ab.replace(0, np.nan)

    top = dab.abs().sort_values(ascending=False).index[:15]
    want = list(dict.fromkeys(want + list(top)))

    # every subtype pair: direct two-group comparison (b minus a, pooled SD)
    pair_d = {}
    for i, a_c in enumerate(CLS):
        for b_c in CLS[i + 1:]:
            m = (y == a_c) | (y == b_c)
            sdp = E.loc[:, m].std(axis=1).replace(0, np.nan)
            d = ((E.loc[:, y == b_c].mean(axis=1) - E.loc[:, y == a_c].mean(axis=1)) / sdp).dropna()
            pair_d[(a_c, b_c)] = d
            want = list(dict.fromkeys(want + list(d.abs().sort_values(ascending=False).index[:10])))
    out_genes = {}
    for g in want:
        v = E.loc[g]
        r = {k: float(np.corrcoef(v, S[k])[0, 1]) for k in GROUPS}
        best = max(r, key=r.get)
        rec = dict(z=zs(v), tag=best if r[best] >= 0.6 else None, r=round(r[best], 2),
                   dab=round(float(dab[g]), 2), pam=g in PAM50)
        if g in NOTES:
            ev, note, refs = NOTES[g]
            rec.update(ev=ev, note=note, refs=refs)
        elif g in PAM50:
            rec.update(ev='pam50')
        out_genes[g] = rec

    def auc(pos, neg):
        r = pd.concat([pos, neg]).rank()
        n1, n0 = len(pos), len(neg)
        return float((r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))

    ps = score['prolif']
    a_, b_ = ps[y == 'LumA'], ps[y == 'LumB']
    edges = np.linspace(-1.5, 1.5, 25)
    lab_info = dict(
        auc_prolif=round(auc(b_, a_), 3),
        edges=[round(float(x), 3) for x in edges],
        hist_LumA=np.histogram(a_.clip(-1.5, 1.5), edges)[0].tolist(),
        hist_LumB=np.histogram(b_.clip(-1.5, 1.5), edges)[0].tolist(),
        n=[int((y == 'LumA').sum()), int((y == 'LumB').sum())],
        luma_above_lumb_median=round(float((a_ > b_.median()).mean()), 3),
        lumb_below_luma_median=round(float((b_ < a_.median()).mean()), 3),
        top_direct=[dict(g=g, dab=round(float(dab[g]), 2), auc=round(auc(E.loc[g, y == 'LumB'], E.loc[g, y == 'LumA']), 2),
                         tag=out_genes.get(g, {}).get('tag')) for g in top],
    )
    pedges = np.linspace(-2.5, 2.5, 26)
    pairs = []
    for (a_c, b_c), d in pair_d.items():
        ga, gb = y == a_c, y == b_c
        gauc = {k: auc(S.loc[gb, k], S.loc[ga, k]) for k in GROUPS}
        best = max(gauc, key=lambda k: abs(gauc[k] - 0.5))
        sa, sb = S.loc[ga, best], S.loc[gb, best]
        top_p = d.abs().sort_values(ascending=False).index[:10]
        pairs.append(dict(
            a=a_c, b=b_c, n=[int(ga.sum()), int(gb.sum())],
            group_auc={k: round(v, 3) for k, v in gauc.items()}, best=best,
            edges=[round(float(x), 3) for x in pedges],
            hist_a=np.histogram(sa.clip(-2.5, 2.5), pedges)[0].tolist(),
            hist_b=np.histogram(sb.clip(-2.5, 2.5), pedges)[0].tolist(),
            # share of each group that falls inside the other group's middle 80% (10th-90th pct)
            cross_a=round(float(sa.between(*sb.quantile([.1, .9])).mean()), 3),
            cross_b=round(float(sb.between(*sa.quantile([.1, .9])).mean()), 3),
            top=[dict(g=g, d=round(float(d[g]), 2), auc=round(auc(E.loc[g, gb], E.loc[g, ga]), 2),
                      tag=out_genes.get(g, {}).get('tag')) for g in top_p]))
    # population log1p mean/SD of group genes, so the classifier tab can place one patient on a pair's score axis
    gstat = {g: [round(float(E.loc[g].mean()), 4), round(float(E.loc[g].std()), 4)]
             for k, (_, v) in GROUPS.items() for g in v.split() if g in E.index}
    res = dict(cls=CLS, gstat=gstat, groups={k: n for k, (n, _) in GROUPS.items()},
               group_genes={k: v.split() for k, (_, v) in GROUPS.items()},
               group_z=group_z, subtypes=[dict(cls=c, axis=ax, facts=f) for c, ax, f in SUBTYPES],
               refs=REFS, genes=out_genes, lab=lab_info, pairs=pairs,
               method='z = (아형 평균 − 나머지 평균) / SD, log1p(정규화 count), TCGA 669명. '
                      '기능군 태그 = PAM50 유전자군 점수와 상관 r ≥ 0.6인 군.')
    OUT.write_text(json.dumps(res, ensure_ascii=False, separators=(',', ':')), encoding='utf-8')
    print('wrote', OUT, len(out_genes), 'genes; group_z', group_z, 'auc', lab_info['auc_prolif'])


if __name__ == '__main__':
    main()
