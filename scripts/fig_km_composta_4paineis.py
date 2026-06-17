"""
Composite 2x2 KM figure — one panel per approach (uses ONLY pre-computed data).
  Panel A: Approach 1 (strict allelic loss, CNV only)   — CDKN2C
  Panel B: Approach 2 (combined inactivation, CNV+LoF)   — CDKN2C
  Panel C: Approach 3a (strict, no frac_WT filter)       — NOTCH2 (flagged)
  Panel D: Approach 3b (combined, no frac_WT filter)     — NOTCH2 (flagged)

Statistics box is placed BELOW each panel (outside the plot area) to avoid
overlapping the survival curves.

Reads _per_patient.tsv + _cox.tsv + clinical. Status values stored in PT are
translated for display.

Output: fig_km_composite_4panels.png / .pdf
"""
import os
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter

RESULTS_DIR = r"X:\DowOutroGoo\Nova versão da analise\results-20260609T150727Z-3-001\results"
CLINICAL_FILE = os.path.join(RESULTS_DIR, "os_df_patient_level.tsv")

STATUS_LABEL = {'WT': 'Wild-type', 'Monoallelic': 'Monoallelic', 'Biallelic': 'Biallelic'}
STATUS_ORDER = ['WT', 'Monoallelic', 'Biallelic']
COLORS = {'WT': '#27AE60', 'Monoallelic': '#E67E22', 'Biallelic': '#C0392B'}
HIGH_FREQ_THRESHOLD = 0.5

# panels: (per_patient_file, cox_file, gene, panel_letter, approach_label)
PANELS = [
    ("ab1_perda_alelica_per_patient.tsv",      "ab1_perda_alelica_cox.tsv",
     "CDKN2C", "A", "Approach 1 — strict allelic loss (CNV only)"),
    ("ab2_inativacao_combinada_per_patient.tsv","ab2_inativacao_combinada_cox.tsv",
     "CDKN2C", "B", "Approach 2 — combined inactivation (CNV+LoF)"),
    ("ab1_perda_alelica_per_patient.tsv",      "ab1_perda_alelica_cox.tsv",
     "NOTCH2", "C", "Approach 3a — strict, no frequency filter"),
    ("ab2_inativacao_combinada_per_patient.tsv","ab2_inativacao_combinada_cox.tsv",
     "NOTCH2", "D", "Approach 3b — combined, no frequency filter"),
]

# clinical
clinical = pd.read_csv(CLINICAL_FILE, sep='\t')
clinical = clinical[['Participant_ID','demographic.vital_status',
                     'demographic.days_to_death','diagnoses.days_to_last_follow_up']]
clinical.columns = ['pid','vs','dd','dfu']
clinical['time'] = clinical.apply(lambda r: r['dd'] if r['vs']=='Dead' else r['dfu'], axis=1)
clinical['event'] = (clinical['vs']=='Dead').astype(int)
clinical = clinical[clinical['time'].notna() & (clinical['time']>0)].copy()
clinical['time_years'] = clinical['time']/365.25
N = clinical['pid'].nunique()
xmax = clinical['time_years'].quantile(0.98)

fig, axes = plt.subplots(2, 2, figsize=(11, 11))
axes = axes.flatten()

for ax, (pp_file, cox_file, gene, letter, approach) in zip(axes, PANELS):
    pp = pd.read_csv(os.path.join(RESULTS_DIR, pp_file), sep='\t')
    res = pd.read_csv(os.path.join(RESULTS_DIR, cox_file), sep='\t')

    gp = pp[pp['gene']==gene][['pid','status']]
    dfg = clinical.merge(gp, on='pid', how='left')
    dfg['status'] = dfg['status'].fillna('WT')

    kmf = KaplanMeierFitter()
    for st in STATUS_ORDER:
        g = dfg[dfg['status']==st]
        if len(g) < 3: continue
        kmf.fit(g['time_years'], g['event'], label=f"{STATUS_LABEL[st]} (n={len(g)})")
        kmf.plot_survival_function(ax=ax, color=COLORS[st], ci_show=False, linewidth=1.8)

    r = res[res['Gene']==gene].iloc[0]

    # panel title with letter + gene; flag NOTCH2 (low frac_WT)
    flagged = r['frac_WT'] < HIGH_FREQ_THRESHOLD
    gene_title = f"{gene} *" if flagged else gene
    title_pad = 22 if flagged else 6
    ax.set_title(f"({letter}) {gene_title}", fontweight='bold', fontsize=12, loc='left', pad=title_pad)
    # approach subtitle inside bottom-left area
    ax.text(0.02, 0.04, approach, transform=ax.transAxes, ha='left', va='bottom',
            fontsize=8, style='italic', color='#444444')

    if flagged:
        ax.text(0.98, 1.045, "high-frequency deletion — interpret with caution",
                transform=ax.transAxes, ha='right', va='bottom', fontsize=7,
                style='italic', color='#B03A2E',
                bbox=dict(boxstyle='round', fc='#FDEDEC', ec='#B03A2E', alpha=0.9, linewidth=0.6))

    ax.set_xlabel('Time (years)', fontsize=10)
    ax.set_ylabel('Overall survival', fontsize=10)
    ax.set_ylim(0, 1.02); ax.set_xlim(0, xmax)
    ax.legend(fontsize=8, loc='upper right', frameon=False)
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

    # statistics box BELOW the panel (outside plot area), no overlap with curves
    stats = []
    if pd.notna(r['HR_Bi']):   stats.append(f"Biallelic: HR={r['HR_Bi']:.2f}, p={r['p_Bi']:.4f}, q={r['q_Bi']:.4f}")
    if pd.notna(r['HR_Mono']): stats.append(f"Monoallelic: HR={r['HR_Mono']:.2f}, p={r['p_Mono']:.4f}, q={r['q_Mono']:.4f}")
    stats.append(f"wild-type fraction = {r['frac_WT']:.2f}")
    ax.text(0.5, -0.20, "\n".join(stats), transform=ax.transAxes,
            ha='center', va='top', fontsize=7, linespacing=1.5,
            bbox=dict(boxstyle='round', fc='#F4F6F7', ec='#AAB7B8', alpha=0.95, linewidth=0.6))

fig.suptitle(f"TSG inactivation and overall survival across approaches — CoMMpass (N={N})",
             fontsize=13, fontweight='bold', y=0.98)
fig.text(0.5, 0.005,
         "* Gene located in a high-frequency deletion region (wild-type fraction < 0.5); "
         "the association may reflect the broad-deletion context rather than gene-directed loss.",
         ha='center', fontsize=7.5, style='italic', color='#555555')

plt.tight_layout(rect=[0, 0.03, 1, 0.95])
plt.subplots_adjust(hspace=0.60, wspace=0.22)
fig.savefig(os.path.join(RESULTS_DIR, "fig_km_composite_4panels.png"), dpi=200, bbox_inches='tight')
fig.savefig(os.path.join(RESULTS_DIR, "fig_km_composite_4panels.pdf"), bbox_inches='tight')
print("[OK] fig_km_composite_4panels.png")
