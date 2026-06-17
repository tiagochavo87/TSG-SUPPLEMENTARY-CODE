"""
KM Approach 3 (no frac_WT filter) — uses ONLY pre-computed data.
Reads the _per_patient.tsv (per-patient status) + clinical + the _cox.tsv (HR/p/q).
Does NOT re-analyze raw data.

Outputs:
  ab3a_perda_alelica_km_sem_filtro.png/.pdf       (CNV-only definition)
  ab3b_inativacao_combinada_km_sem_filtro.png/.pdf (CNV+LoF definition)

Note: the 'status' values in the _per_patient.tsv files are in Portuguese
('Biallelic'/'Monoallelic'), matching the upstream pipeline output; they are
read as-is and translated only for display.
"""
import os
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter

RESULTS_DIR = r"X:\DowOutroGoo\Nova versão da analise\results-20260609T150727Z-3-001\results"
CLINICAL_FILE = os.path.join(RESULTS_DIR, "os_df_patient_level.tsv")
FDR_ALPHA = 0.05

# status values as stored (PT) -> English labels for display
STATUS_LABEL = {'WT': 'Wild-type', 'Monoallelic': 'Monoallelic', 'Biallelic': 'Biallelic'}
STATUS_ORDER = ['WT', 'Monoallelic', 'Biallelic']
COLORS = {'WT': '#27AE60', 'Monoallelic': '#E67E22', 'Biallelic': '#C0392B'}

# ── clinical (only source read here; not raw CNV) ──
clinical = pd.read_csv(CLINICAL_FILE, sep='\t')
clinical = clinical[['Participant_ID','demographic.vital_status',
                     'demographic.days_to_death','diagnoses.days_to_last_follow_up']]
clinical.columns = ['pid','vs','dd','dfu']
clinical['time'] = clinical.apply(lambda r: r['dd'] if r['vs']=='Dead' else r['dfu'], axis=1)
clinical['event'] = (clinical['vs']=='Dead').astype(int)
clinical = clinical[clinical['time'].notna() & (clinical['time']>0)].copy()
clinical['time_years'] = clinical['time']/365.25
N = clinical['pid'].nunique()

def make_km(per_patient_tsv, cox_tsv, out_prefix, title):
    # per-patient status (pre-computed)
    pp = pd.read_csv(per_patient_tsv, sep='\t')   # pid, status, gene, scenario
    res = pd.read_csv(cox_tsv, sep='\t')

    # genes significant for biallelic loss — NO frac_WT filter
    genes = res[res['q_Bi'] <= FDR_ALPHA]['Gene'].tolist()
    print(f"{title}: {len(genes)} genes with q_Bi<=0.05 -> {genes}")
    if not genes:
        print("  No genes — KM not generated."); return

    ncols = min(3, len(genes)); nrows = int(np.ceil(len(genes)/ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5*ncols,4.6*nrows), squeeze=False)

    for idx, gene in enumerate(genes):
        ax = axes[idx//ncols][idx%ncols]
        # gene status: patients in pp are altered; the rest are WT
        gp = pp[pp['gene']==gene][['pid','status']]
        dfg = clinical.merge(gp, on='pid', how='left')
        dfg['status'] = dfg['status'].fillna('WT')

        kmf = KaplanMeierFitter()
        for st in STATUS_ORDER:
            g = dfg[dfg['status']==st]
            if len(g)<3: continue
            kmf.fit(g['time_years'], g['event'], label=f"{STATUS_LABEL[st]} (n={len(g)})")
            kmf.plot_survival_function(ax=ax, color=COLORS[st], ci_show=False, linewidth=1.7)

        r = res[res['Gene']==gene].iloc[0]
        txt=[]
        if pd.notna(r['HR_Bi']):   txt.append(f"Biallelic: HR={r['HR_Bi']:.2f}, p={r['p_Bi']:.4f}, q={r['q_Bi']:.4f}")
        if pd.notna(r['HR_Mono']): txt.append(f"Monoallelic: HR={r['HR_Mono']:.2f}, p={r['p_Mono']:.4f}, q={r['q_Mono']:.4f}")
        txt.append(f"(wild-type fraction = {r['frac_WT']:.2f})")
        ax.text(0.96,0.06,"\n".join(txt),transform=ax.transAxes,ha='right',va='bottom',
                fontsize=7,bbox=dict(boxstyle='round',fc='white',ec='gray',alpha=0.85))

        # Flag high-frequency deletion (low frac_WT): interpret with caution
        HIGH_FREQ_THRESHOLD = 0.5
        title_gene = gene
        if r['frac_WT'] < HIGH_FREQ_THRESHOLD:
            ax.text(0.5,1.13,"high-frequency deletion — interpret with caution",
                    transform=ax.transAxes,ha='center',va='bottom',fontsize=6.5,
                    style='italic',color='#B03A2E',
                    bbox=dict(boxstyle='round',fc='#FDEDEC',ec='#B03A2E',alpha=0.9,linewidth=0.6))
            title_gene = f"{gene} *"
        ax.set_title(title_gene,fontweight='bold',fontsize=12,pad=8)
        ax.set_xlabel('Time (years)',fontsize=10); ax.set_ylabel('Overall survival',fontsize=10)
        ax.set_ylim(0,1.02); ax.set_xlim(0,clinical['time_years'].quantile(0.98))
        ax.legend(fontsize=8,loc='upper right',frameon=False)
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

    for idx in range(len(genes), nrows*ncols):
        axes[idx//ncols][idx%ncols].set_visible(False)

    fig.suptitle(title+f' — CoMMpass (N={N})', fontsize=13, fontweight='bold', y=1.03)
    # footnote about the asterisk
    if any(res[res['Gene']==g].iloc[0]['frac_WT'] < 0.5 for g in genes):
        fig.text(0.5,-0.02,
                 "* Gene located in a high-frequency deletion region (wild-type fraction < 0.5); "
                 "the association may reflect the broad-deletion context rather than gene-directed loss.",
                 ha='center',fontsize=7.5,style='italic',color='#555555')
    plt.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR,f"{out_prefix}.png"), dpi=200, bbox_inches='tight')
    fig.savefig(os.path.join(RESULTS_DIR,f"{out_prefix}.pdf"), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_prefix}.png")

make_km(os.path.join(RESULTS_DIR,"ab1_perda_alelica_per_patient.tsv"),
        os.path.join(RESULTS_DIR,"ab1_perda_alelica_cox.tsv"),
        "ab3a_perda_alelica_km_sem_filtro",
        "Approach 3a — Allelic loss (CNV only), all significant genes")

make_km(os.path.join(RESULTS_DIR,"ab2_inativacao_combinada_per_patient.tsv"),
        os.path.join(RESULTS_DIR,"ab2_inativacao_combinada_cox.tsv"),
        "ab3b_inativacao_combinada_km_sem_filtro",
        "Approach 3b — Combined inactivation (CNV+LoF), all significant genes")

print("\n[OK] Done — Approach 3 KM from pre-computed data.")
