"""
═══════════════════════════════════════════════════════════════════════════
COMPLETE TSG TABLE — allelic loss + mutational burden — CoMMpass
═══════════════════════════════════════════════════════════════════════════
Uses the already-generated Cox TSVs (ab1 and ab2) and ENRICHES them with
mutational burden. Treats MONO and BI with equal weight (option B): genes with
n_Bi<10 have Bi marked as "not evaluable (n<10)", but the monoallelic result is
kept and reported.

Adds 4 mutational-burden columns per gene:
  - Patients with LoF        (n patients with >=1 loss-of-function mutation)
  - LoF events (total)       (sum of all LoF mutations)
  - Patients with point mut. (n patients with >=1 non-synonymous mutation)
  - Point mut. events (total)(sum of all non-synonymous mutations)

Outputs:
  ab1_perda_alelica_completa.xlsx
  ab2_inativacao_combinada_completa.xlsx
═══════════════════════════════════════════════════════════════════════════
"""
import os
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

RESULTS_DIR = r"X:\DowOutroGoo\Nova versão da analise\results-20260609T150727Z-3-001\results"
COSMIC_FILE    = os.path.join(RESULTS_DIR, "Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz")
MUTATIONS_FILE = os.path.join(RESULTS_DIR, "MMRF-Commpass_somaticmutations_all.xlsx")

FDR_ALPHA = 0.05
MIN_GROUP_N = 10
COSMIC_TIERS = [1]

# Loss-of-function mutation (high confidence)
LOF_EFFECTS = {'stop_gained','frameshift_variant','splice_donor_variant',
               'splice_acceptor_variant','stop_lost','start_lost'}

# "Total" point mutation = any protein-altering (non-synonymous) variant
# Excludes: UTR, intron, synonymous, upstream/downstream, non-coding, regulatory
def is_protein_altering(effect):
    e = str(effect).lower()
    nonfunc = ['utr','intron','synonymous','upstream','downstream',
               'non_coding','regulatory','mature_mirna','stop_retained',
               'start_retained','incomplete_terminal']
    # whether it contains a relevant protein-altering term
    func = ['missense','stop_gained','frameshift','splice_donor','splice_acceptor',
            'stop_lost','start_lost','inframe','protein_altering','coding_sequence']
    has_func = any(f in e for f in func)
    return has_func

# ─────────────────────────────────────────────────────────────────
# MUTATIONAL BURDEN PER GENE
# ─────────────────────────────────────────────────────────────────
print("Computing mutational burden per gene...")
cgc = pd.read_csv(COSMIC_FILE, sep='\t', compression='gzip')
cgc['ROLE_IN_CANCER']=cgc['ROLE_IN_CANCER'].fillna('')
tsg=cgc[cgc['ROLE_IN_CANCER'].str.contains('TSG') & cgc['TIER'].isin(COSMIC_TIERS)].copy()
tsg['CHROMOSOME']=tsg['CHROMOSOME'].astype(str).str.replace('chr','',regex=False)
tsg=tsg[~tsg['CHROMOSOME'].isin(['X','Y','23','24'])]
TSG_GENES=set(tsg['GENE_SYMBOL'])

muts=pd.read_excel(MUTATIONS_FILE); muts['pid']=muts['sample'].str.extract(r'(MMRF_\d+)')
muts_tsg=muts[muts['gene'].isin(TSG_GENES)].copy()

# LoF
lof=muts_tsg[muts_tsg['effect'].isin(LOF_EFFECTS)]
lof_pac = lof.groupby('gene')['pid'].nunique().to_dict()       # patients with LoF
lof_evt = lof.groupby('gene').size().to_dict()                  # LoF events

# Total point (non-synonymous)
muts_tsg['is_pa'] = muts_tsg['effect'].apply(is_protein_altering)
pa = muts_tsg[muts_tsg['is_pa']]
pa_pac = pa.groupby('gene')['pid'].nunique().to_dict()          # patients with point mut.
pa_evt = pa.groupby('gene').size().to_dict()                    # point mut. events

# ─────────────────────────────────────────────────────────────────
# COLUMN MAP (spelled-out headers)
# ─────────────────────────────────────────────────────────────────
COLMAP = {
    'Gene':('Gene','Identification'),
    'n_WT':('Patients without loss\n(wild-type)','Identification'),
    'frac_WT':('Loss-free fraction\n(0–1)','Identification'),
    'n_Mono':('Monoallelic\npatients','Allelic loss — global'),
    'n_Bi':('Biallelic\npatients','Allelic loss — global'),
    'HR_Mono':('HR monoallelic\nvs. wild-type','Allelic loss — global'),
    'p_Mono':('p\nmonoallelic','Allelic loss — global'),
    'q_Mono':('q (FDR)\nmonoallelic','Allelic loss — global'),
    'HR_Bi':('HR biallelic\nvs. wild-type','Allelic loss — global'),
    'p_Bi':('p\nbiallelic','Allelic loss — global'),
    'q_Bi':('q (FDR)\nbiallelic','Allelic loss — global'),
    'Bi_status':('Biallelic\nevaluable?','Allelic loss — global'),
    'lof_pac':('Patients with\nLoF mutation','Mutational burden'),
    'lof_evt':('LoF events\n(total)','Mutational burden'),
    'pa_pac':('Patients with\npoint mut.','Mutational burden'),
    'pa_evt':('Point mut.\nevents (total)','Mutational burden'),
    'n_Mono_focal':('Mono focal\n(n)','Focal deletion (<5 Mb)'),
    'n_Bi_focal':('Bi focal\n(n)','Focal deletion (<5 Mb)'),
    'HR_Bi_focal':('HR bi\nfocal','Focal deletion (<5 Mb)'),
    'q_Bi_focal':('q bi\nfocal','Focal deletion (<5 Mb)'),
    'n_Mono_broad':('Mono broad\n(n)','Broad deletion (≥5 Mb)'),
    'n_Bi_broad':('Bi broad\n(n)','Broad deletion (≥5 Mb)'),
    'HR_Bi_broad':('HR bi\nbroad','Broad deletion (≥5 Mb)'),
    'q_Bi_broad':('q bi\nbroad','Broad deletion (≥5 Mb)'),
}
GROUP_COLORS = {
    'Identification':'1F3864','Allelic loss — global':'2E75B6',
    'Mutational burden':'7030A0','Focal deletion (<5 Mb)':'C55A11',
    'Broad deletion (≥5 Mb)':'548235',
}

def build(tsv, xlsx, title, subtitle):
    df = pd.read_csv(tsv, sep='\t')
    # enrich with burdens
    df['lof_pac'] = df['Gene'].map(lof_pac).fillna(0).astype(int)
    df['lof_evt'] = df['Gene'].map(lof_evt).fillna(0).astype(int)
    df['pa_pac']  = df['Gene'].map(pa_pac).fillna(0).astype(int)
    df['pa_evt']  = df['Gene'].map(pa_evt).fillna(0).astype(int)
    # biallelic status (option B)
    df['Bi_status'] = df['n_Bi'].apply(lambda n: 'Yes' if n>=MIN_GROUP_N else f'No (n<{MIN_GROUP_N})')

    # keep only genes with some significant finding (mono OR bi)
    keep = (df['q_Mono']<=FDR_ALPHA) | (df['q_Bi']<=FDR_ALPHA)
    df_sig = df[keep].copy()
    # order: first by smallest q between mono and bi
    df_sig['min_q'] = df_sig[['q_Mono','q_Bi']].min(axis=1)
    df_sig = df_sig.sort_values('min_q')

    cols = [c for c in COLMAP if c in df_sig.columns]
    df_sig = df_sig[cols]

    wb=Workbook(); ws=wb.active; ws.title="TSG"
    thin=Side(style='thin',color="BBBBBB"); brd=Border(left=thin,right=thin,top=thin,bottom=thin)
    ncol=len(cols)
    def C(r,c,v,fill=None,bold=False,align='center',wrap=False,sz=8,color="000000"):
        cl=ws.cell(row=r,column=c,value=v)
        if fill: cl.fill=PatternFill("solid",start_color=fill,end_color=fill)
        cl.font=Font(name='Arial',bold=bold,size=sz,color=color)
        cl.alignment=Alignment(horizontal=align,vertical='center',wrap_text=wrap)
        cl.border=brd; return cl

    ws.merge_cells(start_row=1,start_column=1,end_row=1,end_column=ncol)
    C(1,1,title,'1F3864',bold=True,sz=11,color="FFFFFF"); ws.row_dimensions[1].height=22
    ws.merge_cells(start_row=2,start_column=1,end_row=2,end_column=ncol)
    C(2,1,subtitle,'2E75B6',sz=8,color="FFFFFF"); ws.row_dimensions[2].height=26

    # groups
    col=1
    while col<=ncol:
        grp=COLMAP[cols[col-1]][1]; span=1
        while col+span<=ncol and COLMAP[cols[col+span-1]][1]==grp: span+=1
        ws.merge_cells(start_row=3,start_column=col,end_row=3,end_column=col+span-1)
        C(3,col,grp,GROUP_COLORS[grp],bold=True,color="FFFFFF"); col+=span
    ws.row_dimensions[3].height=16
    # headers
    for i,cn in enumerate(cols,1):
        C(4,i,COLMAP[cn][0],GROUP_COLORS[COLMAP[cn][1]],bold=True,wrap=True,color="FFFFFF")
    ws.row_dimensions[4].height=34
    # data
    for ri,(_,row) in enumerate(df_sig.iterrows()):
        rr=ri+5; base='F5F5F5' if ri%2==0 else None
        for ci,cn in enumerate(cols,1):
            v=row[cn]
            if pd.isna(v): v='—'
            elif isinstance(v,float): v=round(v,4)
            f=base
            if cn.startswith('q_') and isinstance(v,(int,float)) and v<=FDR_ALPHA: f='C6EFCE'
            C(rr,ci,v,f,bold=(ci==1),align='left' if ci==1 else 'center')
        ws.row_dimensions[rr].height=13
    # note
    nr=len(df_sig)+6
    ws.merge_cells(start_row=nr,start_column=1,end_row=nr,end_column=ncol)
    note=("HR = hazard ratio for death vs. wild-type. p = Cox p-value. "
          "q = FDR (Benjamini-Hochberg) across all tests. Mono and Bi treated with equal weight. "
          "Biallelic is only tested with n>=%d (column 'Biallelic evaluable?'). "
          "LoF = loss-of-function mutation (stop/frameshift/splice/start-stop lost). "
          "Point mut. = any non-synonymous variant (includes missense, inframe). "
          "Green cells: q<=0.05. Includes genes significant in mono OR bi." % MIN_GROUP_N)
    C(nr,1,note,None,sz=7,align='left',wrap=True,color="666666"); ws.row_dimensions[nr].height=46
    for i in range(1,ncol+1):
        ws.column_dimensions[get_column_letter(i)].width = 13 if i==1 else 9
    ws.freeze_panes="B5"
    wb.save(xlsx)
    print(f"  Saved: {xlsx} ({len(df_sig)} genes)")

print("\nGenerating complete tables...")
build(os.path.join(RESULTS_DIR,"ab1_perda_alelica_cox.tsv"),
      os.path.join(RESULTS_DIR,"ab1_perda_alelica_completa.xlsx"),
      "Approach 1 — Strict allelic loss (CNV only) + mutational burden — CoMMpass",
      "Genes significant in mono OR biallelic inactivation (q<=0.05). Biallelic = homozygous deletion; mutations do not enter the allelic classification.")
build(os.path.join(RESULTS_DIR,"ab2_inativacao_combinada_cox.tsv"),
      os.path.join(RESULTS_DIR,"ab2_inativacao_combinada_completa.xlsx"),
      "Approach 2 — Combined inactivation (CNV + LoF) + mutational burden — CoMMpass",
      "Genes significant in mono OR biallelic inactivation (q<=0.05). Biallelic = homozygous deletion, het deletion + LoF, or >=2 LoF.")
print("\n[OK] Done.")
