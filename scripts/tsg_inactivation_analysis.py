"""
═══════════════════════════════════════════════════════════════════════════
TSG INACTIVATION IN MULTIPLE MYELOMA — TWO APPROACHES — CoMMpass
═══════════════════════════════════════════════════════════════════════════

MUTATION = ONLY high-confidence loss of function (LoF):
    stop_gained, frameshift_variant, splice_donor_variant,
    splice_acceptor_variant, stop_lost, start_lost.
    (missense and inframe are NOT considered — uncertain effect.)

APPROACH 1 — STRICT ALLELIC LOSS (copy number / CNV only):
    WT          : no deletion at the locus
    Monoallelic : heterozygous deletion (1 copy)
    Biallelic   : homozygous deletion (0 copies)

APPROACH 2 — COMBINED BIALLELIC INACTIVATION (CNV + LoF mutation):
    WT          : no event (no deletion and no LoF)
    Monoallelic : exactly 1 event (het deletion OR 1 LoF)
    Biallelic   : homozygous deletion; OR het deletion + LoF; OR 2+ LoF
    (comparable to the Maura et al. definition)

DELETION SCENARIOS (segment size, 5 Mb cutoff — Maura et al.):
    focal (<5 Mb) | broad (>=5 Mb)

SOURCES (nothing imputed):
    TSGs/coordinates: COSMIC Cancer Gene Census v104 GRCh38 Tier 1 autosomal
    Per-patient CNV: combined_cnvs_filtrado_somatica.txt (real start-end)
    Mutations:       MMRF-Commpass_somaticmutations_all.xlsx (LoF only)
    Clinical/OS:     os_df_patient_level.tsv

OUTPUTS (RESULTS_DIR):
    [Approach 1]
      ab1_perda_alelica_per_patient.tsv
      ab1_perda_alelica_summary.tsv
      ab1_perda_alelica_cox.tsv
      ab1_perda_alelica_cox_significant.tsv
      ab1_perda_alelica_km.png / .pdf
    [Approach 2]
      ab2_inativacao_combinada_per_patient.tsv
      ab2_inativacao_combinada_summary.tsv
      ab2_inativacao_combinada_cox.tsv
      ab2_inativacao_combinada_cox_significant.tsv
      ab2_inativacao_combinada_km.png / .pdf
═══════════════════════════════════════════════════════════════════════════
"""

import os
import numpy as np
import pandas as pd

# ─────────────────────────────────────────────────────────────────
# PATHS
# ─────────────────────────────────────────────────────────────────
RESULTS_DIR = r"X:\DowOutroGoo\Nova versão da analise\results-20260609T150727Z-3-001\results"
CNV_SEGMENTS_FILE = r"X:\DowOutroGoo\Nova versão da analise\run_20260123_154712\processed\combined_cnvs_filtrado_somatica.txt"
COSMIC_FILE   = os.path.join(RESULTS_DIR, "Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz")
MUTATIONS_FILE= os.path.join(RESULTS_DIR, "MMRF-Commpass_somaticmutations_all.xlsx")
CLINICAL_FILE = os.path.join(RESULTS_DIR, "os_df_patient_level.tsv")

# ─────────────────────────────────────────────────────────────────
# PARAMETERS
# ─────────────────────────────────────────────────────────────────
COSMIC_TIERS    = [1]
FOCAL_THRESHOLD = 5_000_000
MIN_GROUP_N     = 10
FDR_ALPHA       = 0.05
FRAC_WT_MIN_KM  = 0.5   # excludes block-deletion artifact from the KM

# MUTATION = high-confidence loss of function only
LOF_EFFECTS = {
    'stop_gained', 'frameshift_variant', 'splice_donor_variant',
    'splice_acceptor_variant', 'stop_lost', 'start_lost'
}

# ─────────────────────────────────────────────────────────────────
# DATA LOADING (common to both approaches)
# ─────────────────────────────────────────────────────────────────
print("Reading COSMIC Cancer Gene Census...")
cgc = pd.read_csv(COSMIC_FILE, sep='\t',
                  compression='gzip' if COSMIC_FILE.endswith('.gz') else None)
cgc['ROLE_IN_CANCER'] = cgc['ROLE_IN_CANCER'].fillna('')
tsg = cgc[cgc['ROLE_IN_CANCER'].str.contains('TSG') & cgc['TIER'].isin(COSMIC_TIERS)].copy()
tsg = tsg.dropna(subset=['CHROMOSOME', 'GENOME_START', 'GENOME_STOP'])
tsg['CHROMOSOME'] = tsg['CHROMOSOME'].astype(str).str.replace('chr', '', regex=False)
tsg = tsg[~tsg['CHROMOSOME'].isin(['X', 'Y', '23', '24'])].copy()
tsg['GENOME_START'] = tsg['GENOME_START'].astype(int)
tsg['GENOME_STOP']  = tsg['GENOME_STOP'].astype(int)
TSG_GENES = set(tsg['GENE_SYMBOL'])
print(f"  Autosomal TSGs Tier {COSMIC_TIERS}: {len(tsg)}")

print("Reading clinical data...")
clinical = pd.read_csv(CLINICAL_FILE, sep='\t')
clinical = clinical[['Participant_ID', 'demographic.vital_status',
                     'demographic.days_to_death', 'diagnoses.days_to_last_follow_up']].copy()
clinical.columns = ['pid', 'vs', 'dd', 'dfu']
clinical['time']  = clinical.apply(lambda r: r['dd'] if r['vs'] == 'Dead' else r['dfu'], axis=1)
clinical['event'] = (clinical['vs'] == 'Dead').astype(int)
clinical = clinical[clinical['time'].notna() & (clinical['time'] > 0)].copy()
clinical['time_years'] = clinical['time'] / 365.25
N = clinical['pid'].nunique()
print(f"  Patients with valid OS: {N}")

print("Reading mutations (high-confidence LoF only)...")
muts = pd.read_excel(MUTATIONS_FILE)
muts['pid'] = muts['sample'].str.extract(r'(MMRF_\d+)')
muts_lof = muts[muts['effect'].isin(LOF_EFFECTS) & muts['gene'].isin(TSG_GENES)]
# LoF count per patient x gene (to distinguish 1 LoF from 2+ LoF)
lof_count = muts_lof.groupby(['pid', 'gene']).size().to_dict()
lof_set = set(lof_count.keys())
print(f"  Patient-gene pairs with LoF: {len(lof_set)}")

print("Reading CNV segments (real start-end)...")
cnv = pd.read_csv(CNV_SEGMENTS_FILE, sep='\t')
cnv['Chromosome'] = cnv['Chromosome'].astype(str).str.replace('chr', '', regex=False)
cnv['pid']   = cnv['Participant_ID'].astype(str).str.extract(r'(MMRF_\d+)')
cnv['Start'] = pd.to_numeric(cnv['Start'], errors='coerce')
cnv['End']   = pd.to_numeric(cnv['End'],   errors='coerce')
cnv = cnv.dropna(subset=['Start', 'End', 'pid']).copy()
cnv['Start'] = cnv['Start'].astype(int); cnv['End'] = cnv['End'].astype(int)
cnv['seg_size'] = cnv['End'] - cnv['Start']
def cnv_class(v):
    v = str(v).lower()
    if 'homozygous' in v or '0 cop' in v: return 'homozygous_del'
    if 'loss' in v or '1 cop' in v:       return 'loss_het'
    return 'other'
cnv['cnv_class'] = cnv['CNV_Type_Ajustado'].apply(cnv_class)
cnv_del = cnv[cnv['cnv_class'].isin(['homozygous_del', 'loss_het'])].copy()
print(f"  Deletion segments: {len(cnv_del)}")

# ─────────────────────────────────────────────────────────────────
# CNV × TSG ANNOTATION (with size/scenario) — common to both approaches
# ─────────────────────────────────────────────────────────────────
print("Annotating deletions to TSG loci...")
tsg_by_chr = {c: g[['GENE_SYMBOL', 'GENOME_START', 'GENOME_STOP']].values
              for c, g in tsg.groupby('CHROMOSOME')}
records = []
for chrom, seg_chr in cnv_del.groupby('Chromosome'):
    if chrom not in tsg_by_chr: continue
    genes_arr = tsg_by_chr[chrom]
    for s_start, s_end, pid, cclass, ssize in seg_chr[['Start','End','pid','cnv_class','seg_size']].values:
        for gene, g_start, g_stop in genes_arr:
            if s_start <= g_stop and s_end >= g_start:
                scn = 'focal' if ssize < FOCAL_THRESHOLD else 'broad'
                records.append((pid, gene, cclass, int(ssize), scn))
ann = pd.DataFrame(records, columns=['pid','gene','cnv_class','seg_size','scenario'])
sev = {'homozygous_del': 2, 'loss_het': 1}
ann['sev'] = ann['cnv_class'].map(sev)
ann = ann.sort_values(['sev','seg_size'], ascending=[False, True])
per_pat_gene = ann.groupby(['pid','gene']).first().reset_index()

homo_set = set(zip(per_pat_gene[per_pat_gene['cnv_class']=='homozygous_del']['pid'],
                   per_pat_gene[per_pat_gene['cnv_class']=='homozygous_del']['gene']))
het_set  = set(zip(per_pat_gene[per_pat_gene['cnv_class']=='loss_het']['pid'],
                   per_pat_gene[per_pat_gene['cnv_class']=='loss_het']['gene']))
scenario_map = {(r['pid'], r['gene']): r['scenario'] for _, r in per_pat_gene.iterrows()}

# ─────────────────────────────────────────────────────────────────
# COMMON FUNCTIONS (Cox + FDR + KM)
# ─────────────────────────────────────────────────────────────────
from lifelines import CoxPHFitter, KaplanMeierFitter
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

def fit_cox(df_status):
    out = {}
    dummies = pd.get_dummies(df_status['status'], prefix='st')
    cox_df = pd.concat([df_status[['time_years','event']], dummies], axis=1)
    keep = []
    if 'st_Monoallelic' in cox_df and (df_status['status']=='Monoallelic').sum() >= MIN_GROUP_N:
        keep.append('st_Monoallelic')
    if 'st_Biallelic' in cox_df and (df_status['status']=='Biallelic').sum() >= MIN_GROUP_N:
        keep.append('st_Biallelic')
    if not keep: return out
    use = cox_df[['time_years','event']+keep].astype({c:int for c in keep})
    try:
        cph = CoxPHFitter(); cph.fit(use, 'time_years', 'event')
        s = cph.summary
        for lvl, key in [('st_Monoallelic','Mono'), ('st_Biallelic','Bi')]:
            if lvl in keep and lvl in s.index:
                out[f'HR_{key}'] = float(s.loc[lvl,'exp(coef)'])
                out[f'p_{key}']  = float(s.loc[lvl,'p'])
    except Exception:
        pass
    return out

def run_approach(name, status_fn, out_prefix):
    """status_fn(pid, gene, scenario_filter=None) -> 'WT'/'Monoallelic'/'Biallelic'"""
    print(f"\n{'='*60}\n{name}\n{'='*60}")
    genes = sorted(set(per_pat_gene['gene']) | set(g for (_, g) in lof_set))

    # per-patient and summary
    per_pat_rows = []
    summary_rows = []
    results = []

    for gene in genes:
        base = clinical.copy()
        base['status'] = base['pid'].apply(lambda p: status_fn(p, gene, None))
        n_wt   = (base['status']=='WT').sum()
        n_mono = (base['status']=='Monoallelic').sum()
        n_bi   = (base['status']=='Biallelic').sum()
        if (n_mono + n_bi) == 0:
            continue

        # record per-patient events
        ev = base[base['status']!='WT'][['pid','status']].copy()
        ev['gene'] = gene
        ev['scenario'] = ev['pid'].apply(lambda p: scenario_map.get((p, gene), 'NA'))
        per_pat_rows.append(ev)

        summary_rows.append({'Gene': gene, 'n_WT': n_wt,
                             'n_Mono': n_mono, 'Mono_pct': round(n_mono/N*100,1),
                             'n_Bi': n_bi, 'Bi_pct': round(n_bi/N*100,1),
                             'frac_WT': round(n_wt/N,3)})

        rec = {'Gene': gene, 'n_WT': n_wt, 'frac_WT': round(n_wt/N,3),
               'n_Mono': n_mono, 'n_Bi': n_bi}
        # global
        g = fit_cox(base)
        rec.update({'HR_Mono': g.get('HR_Mono',np.nan), 'p_Mono': g.get('p_Mono',np.nan),
                    'HR_Bi': g.get('HR_Bi',np.nan), 'p_Bi': g.get('p_Bi',np.nan)})
        # focal
        bf = clinical.copy(); bf['status'] = bf['pid'].apply(lambda p: status_fn(p, gene, 'focal'))
        gf = fit_cox(bf)
        rec.update({'n_Mono_focal': (bf['status']=='Monoallelic').sum(),
                    'n_Bi_focal': (bf['status']=='Biallelic').sum(),
                    'HR_Mono_focal': gf.get('HR_Mono',np.nan), 'p_Mono_focal': gf.get('p_Mono',np.nan),
                    'HR_Bi_focal': gf.get('HR_Bi',np.nan), 'p_Bi_focal': gf.get('p_Bi',np.nan)})
        # broad
        ba = clinical.copy(); ba['status'] = ba['pid'].apply(lambda p: status_fn(p, gene, 'broad'))
        ga = fit_cox(ba)
        rec.update({'n_Mono_broad': (ba['status']=='Monoallelic').sum(),
                    'n_Bi_broad': (ba['status']=='Biallelic').sum(),
                    'HR_Mono_broad': ga.get('HR_Mono',np.nan), 'p_Mono_broad': ga.get('p_Mono',np.nan),
                    'HR_Bi_broad': ga.get('HR_Bi',np.nan), 'p_Bi_broad': ga.get('p_Bi',np.nan)})
        results.append(rec)

    # save per-patient and summary
    if per_pat_rows:
        pd.concat(per_pat_rows, ignore_index=True).to_csv(
            os.path.join(RESULTS_DIR, f"{out_prefix}_per_patient.tsv"), sep='\t', index=False)
    pd.DataFrame(summary_rows).sort_values('n_Bi', ascending=False).to_csv(
        os.path.join(RESULTS_DIR, f"{out_prefix}_summary.tsv"), sep='\t', index=False)

    res = pd.DataFrame(results)

    # joint FDR
    pcols = ['p_Mono','p_Bi','p_Mono_focal','p_Bi_focal','p_Mono_broad','p_Bi_broad']
    long = []
    for _, r in res.iterrows():
        for pc in pcols:
            if pd.notna(r[pc]): long.append((r['Gene'], pc, r[pc]))
    pl = pd.DataFrame(long, columns=['Gene','pcol','p'])
    if len(pl):
        pl['q'] = multipletests(pl['p'], method='fdr_bh')[1]
        for pc in pcols:
            qmap = pl[pl['pcol']==pc].set_index('Gene')['q'].to_dict()
            res[pc.replace('p_','q_')] = res['Gene'].map(qmap)
    print(f"  Total tests in FDR correction: {len(pl)}")

    for c in res.columns:
        if c.startswith('HR_'): res[c] = res[c].round(2)
        if c.startswith('p_') or c.startswith('q_'): res[c] = res[c].round(4)

    order = ['Gene','n_WT','frac_WT','n_Mono','n_Bi',
             'HR_Mono','p_Mono','q_Mono','HR_Bi','p_Bi','q_Bi',
             'n_Mono_focal','n_Bi_focal','HR_Mono_focal','p_Mono_focal','q_Mono_focal',
             'HR_Bi_focal','p_Bi_focal','q_Bi_focal',
             'n_Mono_broad','n_Bi_broad','HR_Mono_broad','p_Mono_broad','q_Mono_broad',
             'HR_Bi_broad','p_Bi_broad','q_Bi_broad']
    res = res[[c for c in order if c in res.columns]].sort_values('q_Bi', na_position='last')
    res.to_csv(os.path.join(RESULTS_DIR, f"{out_prefix}_cox.tsv"), sep='\t', index=False)

    qcols = [c for c in res.columns if c.startswith('q_')]
    sig = res[(res[qcols] <= FDR_ALPHA).any(axis=1)].copy()
    sig.to_csv(os.path.join(RESULTS_DIR, f"{out_prefix}_cox_significant.tsv"), sep='\t', index=False)
    print(f"  Significant genes (q<={FDR_ALPHA}): {len(sig)}")
    if len(sig):
        cols_show = [c for c in ['Gene','frac_WT','n_Bi','HR_Bi','p_Bi','q_Bi'] if c in sig.columns]
        print(sig[cols_show].to_string(index=False))

    # KM (q_Bi significant and frac_WT>=0.5)
    km_genes = res[(res['q_Bi'] <= FDR_ALPHA) & (res['frac_WT'] >= FRAC_WT_MIN_KM)]['Gene'].tolist()
    print(f"  Genes for KM: {km_genes}")
    if km_genes:
        colors = {'WT':'#27AE60','Monoallelic':'#E67E22','Biallelic':'#C0392B'}
        ncols = min(3, len(km_genes)); nrows = int(np.ceil(len(km_genes)/ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(5*ncols,4.6*nrows), squeeze=False)
        for idx, gene in enumerate(km_genes):
            ax = axes[idx//ncols][idx%ncols]
            dfg = clinical.copy()
            dfg['status'] = dfg['pid'].apply(lambda p: status_fn(p, gene, None))
            kmf = KaplanMeierFitter()
            for st in ['WT','Monoallelic','Biallelic']:
                gg = dfg[dfg['status']==st]
                if len(gg) < 3: continue
                kmf.fit(gg['time_years'], gg['event'], label=f"{st} (n={len(gg)})")
                kmf.plot_survival_function(ax=ax, color=colors[st], ci_show=False, linewidth=1.7)
            r = res[res['Gene']==gene].iloc[0]
            txt=[]
            if pd.notna(r['HR_Bi']):   txt.append(f"Biallelic: HR={r['HR_Bi']:.2f}, p={r['p_Bi']:.4f}, q={r['q_Bi']:.4f}")
            if pd.notna(r['HR_Mono']): txt.append(f"Monoallelic: HR={r['HR_Mono']:.2f}, p={r['p_Mono']:.4f}, q={r['q_Mono']:.4f}")
            ax.text(0.96,0.06,"\n".join(txt),transform=ax.transAxes,ha='right',va='bottom',
                    fontsize=7.5,bbox=dict(boxstyle='round',fc='white',ec='gray',alpha=0.85))
            ax.set_title(gene,fontweight='bold',fontsize=12)
            ax.set_xlabel('Time (years)',fontsize=10); ax.set_ylabel('Overall survival',fontsize=10)
            ax.set_ylim(0,1.02); ax.set_xlim(0,clinical['time_years'].quantile(0.98))
            ax.legend(fontsize=8,loc='upper right',frameon=False)
            ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        for idx in range(len(km_genes), nrows*ncols):
            axes[idx//ncols][idx%ncols].set_visible(False)
        fig.suptitle(f'{name} — CoMMpass (N={N})', fontsize=13, fontweight='bold', y=1.01)
        plt.tight_layout()
        fig.savefig(os.path.join(RESULTS_DIR, f"{out_prefix}_km.png"), dpi=200, bbox_inches='tight')
        fig.savefig(os.path.join(RESULTS_DIR, f"{out_prefix}_km.pdf"), bbox_inches='tight')
        plt.close()
        print(f"  KM saved: {out_prefix}_km.png")
    return res

# ─────────────────────────────────────────────────────────────────
# APPROACH 1 — STRICT ALLELIC LOSS (CNV only)
# ─────────────────────────────────────────────────────────────────
def status_ab1(pid, gene, scn_filter):
    homo = (pid, gene) in homo_set
    het  = (pid, gene) in het_set
    if scn_filter is not None:
        # only count the event if it matches the requested scenario; otherwise WT
        if (homo or het) and scenario_map.get((pid, gene)) != scn_filter:
            return 'WT'
    if homo: return 'Biallelic'
    if het:  return 'Monoallelic'
    return 'WT'

run_approach("APPROACH 1 — Strict allelic loss (CNV only)",
             status_ab1, "ab1_perda_alelica")

# ─────────────────────────────────────────────────────────────────
# APPROACH 2 — COMBINED INACTIVATION (CNV + LoF)
# ─────────────────────────────────────────────────────────────────
def status_ab2(pid, gene, scn_filter):
    homo = (pid, gene) in homo_set
    het  = (pid, gene) in het_set
    nlof = lof_count.get((pid, gene), 0)
    if scn_filter is not None:
        if (homo or het) and scenario_map.get((pid, gene)) != scn_filter:
            homo = False; het = False  # ignore the out-of-scenario deletion; LoF remains
    # hit count
    if homo:                      return 'Biallelic'       # 2 alleles by deletion
    if het and nlof >= 1:         return 'Biallelic'       # het deletion + LoF
    if nlof >= 2:                 return 'Biallelic'        # 2 LoF
    if het or nlof == 1:          return 'Monoallelic'      # 1 event
    return 'WT'

run_approach("APPROACH 2 — Combined inactivation (CNV + LoF)",
             status_ab2, "ab2_inativacao_combinada")

print("\n[OK] Done — two approaches.")
