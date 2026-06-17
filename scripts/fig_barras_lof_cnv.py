"""
Bar plots (Wobst et al. Fig 2C style) — LoF mutation x secondary CNV association.
Three panels: TP53 x del(17p13), ATM x del(1p32), RB1 x del(17p13).
Each panel: % of patients with the CNV, comparing without vs with LoF mutation.
Values read from tsg_lof_vs_cnvs.tsv (nothing hand-typed). Shows p and q (BH, per family).
"""
import os
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

RESULTS_DIR = r"X:\DowOutroGoo\Nova versão da analise\results-20260609T150727Z-3-001\results"
TSV = os.path.join(RESULTS_DIR, "tsg_lof_vs_cnvs.tsv")
OUT_PNG = os.path.join(RESULTS_DIR, "fig_barras_lof_cnv.png")
OUT_PDF = os.path.join(RESULTS_DIR, "fig_barras_lof_cnv.pdf")

PAIRS = [('TP53','del(17p13)'),('ATM','del(1p32)'),('RB1','del(17p13)')]

d = pd.read_csv(TSV, sep='\t')

def fmt_p(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
def fmt_q(q):
    return "q < 0.001" if q < 0.001 else f"q = {q:.3f}"

fig, axes = plt.subplots(1, 3, figsize=(9, 3.8))
COL_WT  = '#BDC3C7'   # grey (no mutation)
COL_MUT = '#C0392B'   # red  (with mutation)

for ax, (tsg, cnv) in zip(axes, PAIRS):
    r = d[(d['TSG']==tsg) & (d['CNV']==cnv)].iloc[0]
    vals = [r['pct_CNV_among_nonLoF'], r['pct_CNV_among_LoF']]
    x = [0, 1]
    ax.bar(x, vals, color=[COL_WT, COL_MUT], width=0.62, edgecolor='black', linewidth=0.6)

    for xi, v in zip(x, vals):
        ax.text(xi, v + 1.5, f"{v:.1f}%", ha='center', va='bottom', fontsize=9)

    ymax = max(vals)
    ytop = ymax + 16
    ax.plot([0, 0, 1, 1], [ymax+6, ytop, ytop, ymax+6], color='black', linewidth=0.8)
    ax.text(0.5, ytop + 1.0, f"{fmt_p(r['p'])}\n{fmt_q(r['q'])}",
            ha='center', va='bottom', fontsize=8)

    ax.set_title(tsg, fontsize=12, fontweight='bold', style='italic')
    ax.set_xticks(x)
    ax.set_xticklabels([f"{tsg}\nwild-type", f"{tsg}\nLoF mutated"], fontsize=8.5)
    ax.set_ylabel(f"% with {cnv}", fontsize=9)
    ax.set_ylim(0, max(85, ytop + 16))
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.tick_params(axis='y', labelsize=8)

fig.suptitle("Association between loss-of-function mutation and secondary deletion — CoMMpass",
             fontsize=11, fontweight='bold', y=1.05)
plt.tight_layout()
fig.savefig(OUT_PNG, dpi=200, bbox_inches='tight')
fig.savefig(OUT_PDF, bbox_inches='tight')
print(f"[OK] {OUT_PNG}")
