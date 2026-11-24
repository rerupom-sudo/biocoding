#!/usr/bin/env python3
"""Journal-scale study overview; all schematic marks are illustrative, not results.
Run with Python + numpy + matplotlib. Outputs are written beside this script.
"""
from pathlib import Path
import os
import tempfile
os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir()) / 'fig1-matplotlib'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap

OUT = Path(__file__).resolve().parent
MM = 72 / 25.4
W, H = 180 * MM, 130 * MM
NAVY, RED, CYAN, GREEN = '#3C5488', '#E64B35', '#4DBBD5', '#00A087'
SALMON, LAV, MINT, BROWN = '#F39B7F', '#8491B4', '#91D1C2', '#7E6148'
INK, GRAY, LIGHT = '#20252B', '#65717A', '#D8DDE2'
plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 5.5,
    'text.color': INK, 'axes.linewidth': .6,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial',
    'mathtext.it': 'Arial:italic', 'mathtext.cal': 'Arial', 'mathtext.sf': 'Arial', 'mathtext.bf': 'Arial:bold',
    'savefig.facecolor': 'white', 'figure.facecolor': 'white',
})
fig = plt.figure(figsize=(180 / 25.4, 130 / 25.4))
texts = []
rng = np.random.default_rng(26)


def txt(ax, x, y, s, size=5.5, weight='normal', color=INK, ha='left', **kw):
    t = ax.text(x, y, s, fontsize=size, fontweight=weight, color=color,
                ha=ha, va='top', linespacing=1.16, clip_on=False, **kw)
    texts.append((ax, t))
    return t


def line(ax, x1, y1, x2, y2, color=LIGHT, lw=.6, **kw):
    ax.plot([x1, x2], [y1, y2], color=color, lw=lw, solid_capstyle='butt', **kw)


def rect(ax, x, y, w, h, fc='white', ec=LIGHT, lw=.6, **kw):
    p = Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec, linewidth=lw, **kw)
    ax.add_patch(p)
    return p


def arrow(ax, x1, y1, x2, y2, color=GRAY, lw=.6, scale=4):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                                mutation_scale=scale, linewidth=lw, color=color,
                                shrinkA=0, shrinkB=0))


def panel(letter, title, x, top, w, h):
    ax = fig.add_axes([x/W, (H-top-h)/H, w/W, h/H])
    ax.set(xlim=(0,w), ylim=(h,0))
    ax.set_axis_off()
    txt(ax, 0, 0, letter, size=8, weight='bold')
    txt(ax, 12, .5, title, size=7, weight='bold')
    line(ax, 0, 12, w, 12)
    return ax


def matrix(ax, x, y, w, h, color=NAVY, nr=5, nc=7):
    cmap = LinearSegmentedColormap.from_list('matrix', ['#F7F9FA', color])
    arr = rng.uniform(.12,.95,(nr,nc))
    ax.imshow(arr, cmap=cmap, vmin=0, vmax=1, interpolation='nearest',
              extent=(x,x+w,y+h,y), aspect='auto', zorder=1)
    for i in range(1,nc):
        line(ax,x+w*i/nc,y,x+w*i/nc,y+h,'white',.5)
    for j in range(1,nr):
        line(ax,x,y+h*j/nr,x+w,y+h*j/nr,'white',.5)
    rect(ax,x,y,w,h,fc='none',ec=color,lw=.5)


# Global title, at the requested final scale.
fig.text(10/W, 1-9/H, 'Fig. 1 | Study overview', fontsize=8, fontweight='bold', va='top')

# a: source matrices, regulatory map and observed subtype composition.
a = panel('a', 'Data and regulatory priors', 10, 26, 241, 128)
txt(a,0,17,'TCGA-BRCA | n = 669 patients',6.5,'bold')
for y, color, name, detail in [
    (33,NAVY,'mRNA | 24,117 genes','DESeq2-normalized counts'),
    (55,CYAN,'miRNA | 328',''),
    (77,GREEN,'DNA methylation | 17,694','promoter CpGs; beta values')]:
    matrix(a,0,y,23,14,color)
    txt(a,29,y,name,5.6,'bold')
    if detail: txt(a,29,y+8,detail,5.3,color=GRAY)
line(a,126,29,126,95)
txt(a,134,17,'Prior regulatory map',5.8,'bold')
# A compact bipartite prior: miRNA / CpG regulators on the left; genes right.
left = [(150,36,CYAN),(150,45,CYAN),(150,54,GREEN),(150,63,GREEN)]
right = [(199,36),(199,45),(199,54),(199,63)]
for i,j in [(0,0),(0,2),(1,1),(1,2),(2,0),(2,3),(3,1),(3,3)]:
    line(a,left[i][0]+2,left[i][1],right[j][0]-2,right[j][1],LIGHT,.55)
for x,y,c in left: a.add_patch(Circle((x,y),2,fc=c,ec='none'))
for x,y in right: a.add_patch(Circle((x,y),2,fc=NAVY,ec='none'))
txt(a,134,28,'miRNA',5,color=GRAY)
txt(a,134,59,'CpG',5,color=GRAY)
txt(a,207,45,'gene',5,color=GRAY)
txt(a,134,72,'28,089 miRNA-gene pairs',5.3)
txt(a,134,80,'TargetScan $\cap$ mintRULS',5.3,color=GRAY)
txt(a,134,90,'10,513 CpG-gene pairs',5.3)
txt(a,134,98,'0-1,500 bp upstream of TSS',5.1,color=GRAY)
# Subtype labels and proportional bar use the supplied counts.
txt(a,0,110,'PAM50',5.5,'bold')
counts = [393,124,38,114]
colors = [NAVY,CYAN,SALMON,GREEN]
x = 39
for n,c in zip(counts,colors):
    w = 202*n/669
    rect(a,x,110,w,4,c,'white',.5)
    x += w
for x,s,c in [(0,'Luminal A 393',NAVY),(60,'Luminal B 124',CYAN),
              (119,'HER2-enriched 38',SALMON),(190,'Basal-like 114',GREEN)]:
    rect(a,x,119,3,3,c,'none')
    txt(a,x+5,118,s,5.1)

# b: classifier input representations, with matrices as graphical objects.
b = panel('b', 'Representations', 260, 26, 240, 128)
rect(b,0,17,240,17,'#F2F5F8','none')
txt(b,4,19,'Training folds only: fit all data-dependent steps',5.5,'bold',NAVY)
txt(b,4,27,'Select 2,000 highest-variance genes',5.3)
for y,r in [(39,'R1'),(55,'R4'),(73,'R5'),(96,'R7')]:
    txt(b,0,y,r,6,'bold',NAVY)
matrix(b,18,39,19,9,NAVY,nr=3,nc=5)
txt(b,43,40,'mRNA only',5.5)
# concatenation strip; labels explicitly identify every input channel.
for x,c,w in [(18,NAVY,19),(38,CYAN,8),(47,GREEN,14)]:
    matrix(b,x,55,w,9,c,nr=3,nc=3)
txt(b,67,56,'Concatenation [mRNA | miRNA | CpG]',5.4)
# Delta representation.
txt(b,18,72,'GAIN-BRCA delta transform',5.6,'bold')
txt(b,18,81,r'$\log(1+\delta\!\cdot\!E)$',6)
txt(b,91,81,r'$\delta=(\delta_{\mathrm{miRNA}}+\delta_{\mathrm{CpG}})/2$',6)
txt(b,176,81,r'$f(x)=(1+x)^{-2.16}$',5.4)
# Separated gene channels, represented as a short stack.
for dy,c in [(4,GREEN),(2,CYAN),(0,NAVY)]:
    matrix(b,18+dy,96+dy,16,8,c,nr=2,nc=4)
txt(b,45,95,'Channel separation: per gene',5.4,'bold')
txt(b,45,103,'[log E, mean linked miRNA, median linked CpG]',5.2)
txt(b,0,111,r'Controls: shuffled-$\delta$ (regulator-profile links permuted, 5 seeds);',5.1)
txt(b,0,119,r'fixed $\delta$; residual; learned-weight $\delta$',5.1)

# c: six assumption checks; short labels retain every specified hypothesis.
c = panel('c', 'Assumption tests of GAIN-BRCA', 10, 156, 241, 91)
# Rows are aligned; small icons show association, parameter sweeps, and controls.
def association_icon(ax,x,y,color):
    line(ax,x,y,x,y+14,GRAY,.5); line(ax,x,y+14,x+24,y+14,GRAY,.5)
    for px,py in [(3,3),(6,5),(10,6),(13,9),(17,9),(21,12)]:
        ax.add_patch(Circle((x+px,y+py),.8,fc=color,ec='none'))
association_icon(c,0,19,CYAN)
association_icon(c,0,42,GREEN)
txt(c,31,17,'A1  miRNA-target negative association',5.6,'bold')
txt(c,31,34,'A2  Promoter CpG-expression negative association',5.6,'bold')
txt(c,31,44,r'Subtype- and tissue-source-site-adjusted Spearman $\rho$',5.2)
txt(c,31,52,'vs expression-matched random pairs',5.2,color=GRAY)
line(c,0,61,241,61)
# Four parameter/control glyphs across the bottom.
for x,heading,detail,color in [
    (0,'A3  Decay exponent','Assumed exponent',NAVY),
    (61,'A4  1:1 weighting','miRNA : CpG',GREEN),
    (124,'A5  Predictive gain','$\delta$ vs shuffled $\delta$',RED),
    (186,'A6  ADASYN','Oversampling',LAV)]:
    line(c,x,69,x+3,69,color,1.8)
    txt(c,x+6,65,heading,5.15,'bold')
    txt(c,x,78,detail,5.15,color=GRAY)

# d: all 15 classifiers, grouped exactly as the brief.
d = panel('d', 'Classifiers (15)', 260, 156, 240, 91)
def group(ax,x,y,title,color,lines):
    rect(ax,x,y+1,2,7,color,'none')
    txt(ax,x+6,y,title,5.7,'bold',color)
    for k,s in enumerate(lines): txt(ax,x+6,y+10+k*8,s,5.4)
group(d,0,18,'Paper baselines',NAVY,[
    'Logistic regression; KNN (k = 4)',
    'Random forest; DNN (300-100-25)'])
rect(d,6,46,114,10,'#F0F3F8','none')
txt(d,9,48,'GAIN-BRCA = R5 + DNN',5.5,'bold',NAVY)
group(d,132,18,'Penalized regression',GREEN,[
    'Ridge; lasso; elastic net',
    'SCAD; MCP; logistic on 50 PCs'])
group(d,0,64,'Bagging',CYAN,[
    'Bagged trees; random forest (500)'])
group(d,132,64,'Boosting',RED,[
    'AdaBoost; gradient boosting',
    'XGBoost'])

# e: identical outer splits, nested selection and evaluation outputs.
e = panel('e', 'Evaluation', 10, 255, 309, 106)
txt(e,0,17,r'Outer stratified 5-fold $\times$ 3 repeats',5.8,'bold')
txt(e,0,26,'Identical splits for all models',5.3,color=GRAY)
# Each 5 x 5 grid shows all five train/test partitions in one repeat.
for k in range(3):
    x = 31*k
    txt(e,x,35,f'Repeat {k+1}',5,color=GRAY)
    for fold in range(5):
        for block in range(5):
            rect(e,x+block*4.8,43+fold*3.1,4.2,2.6,
                 NAVY if block==fold else '#E8EDF3','white',.5)
rect(e,0,64,4,3,NAVY,'none')
txt(e,7,62.5,'Test',5,color=GRAY)
rect(e,30,64,4,3,'#E8EDF3','none')
txt(e,37,62.5,'Train',5,color=GRAY)
arrow(e,98,47,111,47)
# An expanded inner loop: 3-fold bars.
txt(e,117,35,'Inner stratified 3-fold',5.4,'bold')
for k in range(3):
    for i in range(3):
        rect(e,117+i*16,45+k*5,14,3.5,CYAN if i==k else '#E9F6F9','white',.5)
# Designs use a restrained pair of tags.
line(e,181,34,181,61)
txt(e,188,35,'Design A  Fixed representation',5.3,'bold')
txt(e,188,45,'Design B  Nested selection',5.3,'bold')
txt(e,188,54,'Representation + hyperparameters',5.1)
txt(e,188,62,'selected in inner folds',5.1,color=GRAY)
# Mini ROC and calibration plots are schematic, without invented performance data.
for x in [0,36]:
    line(e,x+3,75,x+3,94,GRAY,.5); line(e,x+3,94,x+27,94,GRAY,.5)
    line(e,x+3,94,x+27,75,LIGHT,.5,linestyle=(0,(2,2)))
e.plot([3,6,10,17,27],[94,84,80,77,75],color=NAVY,lw=.7)
e.plot([39,45,51,57,63],[94,89,85,80,75],color=GREEN,lw=.7,marker='o',ms=1.3)
txt(e,0,98,'Discrimination',5,color=GRAY)
txt(e,40,98,'Calibration',5,color=GRAY)
txt(e,76,75,'Macro-F1; MCC; AUROC; AUPRC',5.5,'bold')
txt(e,76,84,'Brier; log loss; ECE',5.5,'bold')
txt(e,76,95,'Patient-level paired bootstrap; Holm correction',5.3)

# f: independent implementations and the reusable analysis tool.
f = panel('f', 'Cross-check and output', 329, 255, 171, 106)
txt(f,0,17,'Two independent implementations',5.7,'bold')
rect(f,0,29,58,12,'#F2F5F8',LIGHT,.5)
txt(f,29,32,'Common brief',5.3,ha='center')
line(f,58,35,65,35,GRAY,.6)
line(f,65,33,65,49,GRAY,.6)
arrow(f,65,33,72,33)
arrow(f,65,49,72,49)
for y,label in [(27,'Claude'),(43,'Codex')]:
    rect(f,72,y,39,12,'white',NAVY,.6)
    txt(f,91.5,y+3,label,5.5,ha='center')
arrow(f,111,33,123,41)
arrow(f,111,49,123,41)
txt(f,127,37,'Compare',5.5,'bold')
line(f,0,64,171,64)
txt(f,0,70,'GAIN-X analysis tool',5.8,'bold',GREEN)
# Minimal report glyph with an explicit configuration -> HTML flow.
rect(f,0,84,8,12,'white',GRAY,.5)
for yy in [87,90,93]: line(f,2,yy,6,yy,LIGHT,.5)
txt(f,13,86,'Config file',5.4)
arrow(f,62,90,75,90)
rect(f,81,84,10,12,'white',GRAY,.5)
rect(f,82,85,8,2,GREEN,'none')
for yy in [90,93]: line(f,83,yy,89,yy,LIGHT,.5)
txt(f,96,86,'HTML report',5.4)
txt(f,0,99,'"knowledge prior vs random prior"',5.4)

# Check the measured text extents at export resolution. Text is intentionally
# never clipped by an Axes, so this audit detects accidental panel overflow.
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
issues = []
for ax,t in texts:
    box=t.get_window_extent(renderer)
    bounds=ax.get_window_extent(renderer)
    # Allow <1 pt typographic overhang at the left/top panel margin.
    pad=fig.dpi/72
    if box.x0 < bounds.x0-pad or box.x1 > bounds.x1+pad or box.y0 < bounds.y0-pad or box.y1 > bounds.y1+pad:
        issues.append('Panel overflow: '+t.get_text())
# Detect actual text-to-text collisions, with a small tolerance for glyph bounds.
for i,(ax,t) in enumerate(texts):
    p=t.get_window_extent(renderer)
    for ax2,u in texts[i+1:]:
        if ax2 is not ax: continue
        q=u.get_window_extent(renderer)
        dx=min(p.x1,q.x1)-max(p.x0,q.x0)
        dy=min(p.y1,q.y1)-max(p.y0,q.y0)
        if dx > .6*fig.dpi/72 and dy > .6*fig.dpi/72:
            issues.append('Text overlap: '+repr(t.get_text())+' / '+repr(u.get_text()))
if issues:
    print('\n'.join(issues))
else:
    print('Text extent audit passed: no overlaps or panel overflow.')
fig.savefig(OUT/'fig1_overview.pdf', metadata={'Title':'Fig. 1 | Study overview',
    'Author':'', 'Subject':'TCGA-BRCA genomics study overview'})
fig.savefig(OUT/'fig1_overview.png',dpi=600)
print(f'Saved {OUT / "fig1_overview.pdf"}')
print(f'Saved {OUT / "fig1_overview.png"}')
plt.close(fig)
