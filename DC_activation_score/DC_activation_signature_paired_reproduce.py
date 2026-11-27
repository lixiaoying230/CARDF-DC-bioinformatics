"""Reproduce the 16-gene, matched-control DC activation-associated transcription score.

Input : DC_activation_signature_16gene_FPKM_input.csv, containing raw FPKM for 31 genes x 21 samples
Outputs: DC_activation_signature_PAIRED.pdf/.png,
         DC_activation_signature_PAIRED_scores.csv,
         DC_activation_signature_gene_contributions.csv,
         DC_activation_signature_robustness.txt

Experimental design: one donor, 3 independent experimental rounds;
round i in each group is paired to round i in its corresponding control.
This script does not imply 3 independent donors.
"""
from __future__ import annotations
import csv
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / 'DC_activation_signature_16gene_FPKM_input.csv'
GROUPS = ('UT','Dec','Fc','DF','LPS','MK','CAR')
STIM = ('Dec','Fc','DF','LPS','CAR')
CONTROLS = {'Dec':'UT','Fc':'UT','DF':'UT','LPS':'UT','CAR':'MK'}
GENES = (
    'CD80','CD86','CD83','CD40','CCR7','TNFSF4','TNFSF9','ICAM1',
    'TNF','IL1A','IL1B','IL6','IL12A','IL12B','IL18','IL23A'
)
DISPLAY = ('Curdlan','IgG','Curdlan + IgG','LPS','CARDF')

with INPUT.open(newline='', encoding='utf-8-sig') as f:
    gene_rows = {r['Gene']:r for r in csv.DictReader(f)}
assert all(g in gene_rows for g in GENES), 'A signature gene was not found'
cols = [f'{group}_{round_no}_fpkm' for group in GROUPS for round_no in (1,2,3)]
raw = np.array([[float(gene_rows[gene][c]) for c in cols] for gene in GENES])
assert raw.shape == (16,21)
assert np.all(np.isfinite(raw)) and np.all(raw >= 0)
log = np.log2(raw + 1.0)
std = log.std(axis=1, ddof=0)
assert np.all(std > 0), 'Some signature gene has zero variance'
z = (log-log.mean(axis=1,keepdims=True))/std[:,None]
scores = z.mean(axis=0)
# Exact source matrices used for this panel (raw expression and standardized input).
for output_name, matrix in [('DC_activation_signature_16gene_FPKM.csv',raw),
                            ('DC_activation_signature_16gene_rowZscores.csv',z)]:
    with (ROOT/output_name).open('w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f)
        writer.writerow(['Gene']+[c.replace('_fpkm','') for c in cols])
        for g, values in zip(GENES,matrix):
            writer.writerow([g]+[format(float(v),'.9g') for v in values])
indices = {g: [i for i,c in enumerate(cols) if c.startswith(g+'_')] for g in GROUPS}
response = {g: scores[indices[g]] - scores[indices[CONTROLS[g]]] for g in STIM}

# Full sample-level values, including each within-experiment paired control.
with (ROOT/'DC_activation_signature_PAIRED_scores.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f)
    w.writerow(['experimental_round','donor','treatment','control','treatment_sample','control_sample',
                'treatment_score','matched_control_score','delta_score',
                'score_definition'])
    for g in STIM:
        c=CONTROLS[g]
        for r,(v,ci,vi) in enumerate(zip(response[g],indices[c],indices[g]),start=1):
            w.writerow([r,'one shared donor',g,c,f'{g}_{r}',f'{c}_{r}',
                        format(scores[vi],'.9g'),format(scores[ci],'.9g'),format(v,'.9g'),
                        'mean of gene-wise log2(FPKM+1) Z-scores across all 21 samples; ddof=0'])

# Gene-wise paired-response audit trail.
with (ROOT/'DC_activation_signature_gene_contributions.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f)
    w.writerow(['gene','functional_group']+[g+'_mean_gene_z_change' for g in STIM]
            +['FPKM_below_1_of_21'])
    for k,gene in enumerate(GENES):
        vals=[float(np.mean(z[k,indices[g]]-z[k,indices[CONTROLS[g]]])) for g in STIM]
        category=gene_rows[gene]['Category']
        w.writerow([gene,category]+[format(v,'.9g') for v in vals]+[int((raw[k,:]<1).sum())])

# Gene omission and submodule sensitivity (not used to select genes).
loo = []
for k in range(len(GENES)):
    subscore=np.delete(z,k,axis=0).mean(axis=0)
    loo.append({g: float(np.mean(subscore[indices[g]]-subscore[indices[CONTROLS[g]]])) for g in STIM})
robust_all = all(max(row,key=row.get)=='CAR' for row in loo)
with (ROOT/'DC_activation_signature_robustness.txt').open('w',encoding='utf-8') as f:
    f.write('Data: 16-gene mean of gene-wise log2(FPKM+1) Z-scores across all 21 samples.\n')
    f.write('Design: one donor, 3 independent experimental rounds; matched run indices assumed.\n')
    f.write('The following are DESCRIPTIVE, not statistical significance claims.\n\n')
    for g in STIM:
        d=response[g]
        f.write(f'{g}/{CONTROLS[g]}: paired deltas '+', '.join(f'{v:.6f}' for v in d)
                +f'; mean={d.mean():.6f}; sample_SD={d.std(ddof=1):.6f}\n')
    f.write('\nLeave-one-gene-out sensitivity: CAR largest of 5 contrasts for '+
            f'{sum(max(row,key=row.get)=="CAR" for row in loo)}/{len(loo)} omissions.\n')
    f.write('CAR mean range under leave-one-gene-out: '
            +f'{min(row["CAR"] for row in loo):.6f} to {max(row["CAR"] for row in loo):.6f}\n')
    for label,start,stop in [('costimulation',0,8),('inflammatory',8,16)]:
        subscore=z[start:stop,:].mean(axis=0)
        f.write(f'CAR contrast, {label} 8 genes = '
                +f'{np.mean(subscore[indices["CAR"]]-subscore[indices["MK"]]):.6f}\n')
    f.write('\nLimitation: three experiments from the same donor are not three biological donors.\n')
    f.write('Limitation: CAR/MK samples were cocultured with tumor cells; sample purity is not specified.\n')
    f.write(f'Runtime: Python {sys.version.split()[0]}, NumPy {np.__version__}, Matplotlib {matplotlib.__version__}.\n')

# Publication-ready main figure panel, summary with independent experimental dots.
plt.rcParams.update({
    'font.family':'DejaVu Sans',
    'font.size':9,
    'axes.linewidth':0.9,
    'pdf.fonttype':42,
    'ps.fonttype':42,
})
fig,ax=plt.subplots(figsize=(6.85,4.5))
fig.subplots_adjust(left=.125,right=.985,top=.96,bottom=.235)
xt=np.arange(len(STIM))
colors=['#72818B','#72818B','#72818B','#72818B','#A8494D']
for j,g in enumerate(STIM):
    vals = response[g]
    xpos=j+np.array([-.13,0,.13])
    ax.scatter(xpos,vals,s=34,c=colors[j],edgecolor='white',linewidth=.5,zorder=4)
    mean=float(np.mean(vals)); sd=float(np.std(vals,ddof=1))
    ax.errorbar(j,mean,yerr=sd,fmt='none',ecolor='#242424',lw=1.35,capsize=4,capthick=1.2,zorder=3)
    ax.plot([j-.20,j+.20],[mean,mean],lw=2.1,color='#202020',solid_capstyle='round',zorder=5)
ax.axhline(0,color='#A6A6A6',ls=(0,(4,3)),lw=.8,zorder=1)
ax.set_xticks(xt,DISPLAY,fontsize=9)
ax.tick_params(axis='x',which='both',length=0,pad=5)
ax.set_ylabel('Change in DC activation-associated score\n(vs. paired control)',fontsize=10)
ax.set_xlim(-.5,4.5)
ax.set_ylim(-.07,1.68)
ax.set_yticks([0,.4,.8,1.2,1.6])
ax.tick_params(axis='y',length=3)
ax.spines[['top','right']].set_visible(False)
ax.spines['bottom'].set_color('#555555')
ax.spines['left'].set_color('#555555')
for j,g in enumerate(STIM):
    label='vs. '+CONTROLS[g]
    ax.text(j,-.20,label,transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=8,color='#777777')
fig.savefig(ROOT/'DC_activation_signature_PAIRED.pdf',bbox_inches='tight',pad_inches=.08)
fig.savefig(ROOT/'DC_activation_signature_PAIRED.png',dpi=400,bbox_inches='tight',pad_inches=.08)
plt.close(fig)
print('Genes:',', '.join(GENES))
for g in STIM:
    v=response[g]; print(f'{g}: mean={v.mean():.6f}; SD={v.std(ddof=1):.6f}; matched deltas={np.round(v,4).tolist()}')
print('Leave-one-out CAR top:',robust_all)
print('Files written.')
