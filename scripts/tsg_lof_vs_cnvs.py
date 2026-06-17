"""
═══════════════════════════════════════════════════════════════════════════
Association: TSG LoF mutation × CNVs (classical secondary + top recurrent)
CoMMpass — replicates the logic of Wobst et al. (Leukemia 2026)
═══════════════════════════════════════════════════════════════════════════
For EACH TSG (COSMIC Tier 1 autosomal) with a loss-of-function mutation, tests
whether the presence of LoF associates with CNVs. The mutation is independent of
location, which avoids the trivial co-occurrence by physical proximity that
affects allelic loss.

CNVs tested:
  (A) Classical MM secondary events (cytogenetic band, cytoBand hg38):
        del(1p32), +1q(1q21), del(17p13)
  (B) Top 10 deletions + top 10 gains, empirical to this study
        (derived from cnv_recurrence_by_cytoband.tsv, after removing artifacts:
         pericentromeric p11/q11, IGH 14q32, IGK 2p11, IGL 22q11, sex chromosomes)

Test: Fisher's exact (TSG LoF present/absent x CNV present/absent) + FDR (BH).
Co-localization (gene inside the CNV band) is flagged.

SOURCES (nothing imputed):
  COSMIC CGC v104 GRCh38 Tier 1 autosomal
  cytoBand_hg38.tsv (pipeline)
  cnv_recurrence_by_cytoband.tsv (study)
  combined_cnvs_filtrado_somatica.txt (per-patient segments)
  MMRF-Commpass_somaticmutations_all.xlsx (LoF)

Output: tsg_lof_vs_cnvs.tsv / .xlsx
═══════════════════════════════════════════════════════════════════════════
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

RESULTS_DIR = r"X:\DowOutroGoo\Nova versão da analise\results-20260609T150727Z-3-001\results"
CNV_SEGMENTS_FILE = r"X:\DowOutroGoo\Nova versão da analise\run_20260123_154712\processed\combined_cnvs_filtrado_somatica.txt"
CYTOBAND_FILE = r"X:\DowOutroGoo\Nova versão da analise\run_20260123_154712\processed\cytoBand_hg38.tsv"
RECURR_CYTO_FILE = os.path.join(RESULTS_DIR, "cnv_recurrence_by_cytoband.tsv")
COSMIC_FILE   = os.path.join(RESULTS_DIR, "Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz")
MUTATIONS_FILE= os.path.join(RESULTS_DIR, "MMRF-Commpass_somaticmutations_all.xlsx")

FDR_ALPHA = 0.05
MIN_LOF_PATIENTS = 5       # minimum n patients with LoF to test the gene
TOP_N_CNV = 10            # top deletions and top gains

LOF_EFFECTS = {'stop_gained','frameshift_variant','splice_donor_variant',
               'splice_acceptor_variant','stop_lost','start_lost'}

# ── COSMIC TSGs ───────────────────────────────────────────────────
print("Reading COSMIC...")
cgc = pd.read_csv(COSMIC_FILE, sep='\t', compression='gzip')
cgc['ROLE_IN_CANCER']=cgc['ROLE_IN_CANCER'].fillna('')
cgc['CHROMOSOME']=cgc['CHROMOSOME'].astype(str).str.replace('chr','',regex=False)
tsg=cgc[cgc['ROLE_IN_CANCER'].str.contains('TSG') & cgc['TIER'].isin([1])].copy()
tsg=tsg.dropna(subset=['CHROMOSOME','GENOME_START','GENOME_STOP'])
tsg=tsg[~tsg['CHROMOSOME'].isin(['X','Y','23','24'])]
tsg['GENOME_START']=tsg['GENOME_START'].astype(int); tsg['GENOME_STOP']=tsg['GENOME_STOP'].astype(int)
TSG_GENES=set(tsg['GENE_SYMBOL'])
gene_coord={r['GENE_SYMBOL']:(r['CHROMOSOME'],int(r['GENOME_START']),int(r['GENOME_STOP'])) for _,r in tsg.iterrows()}
print(f"  Autosomal TSGs Tier 1: {len(tsg)}")

# ── cytoBand ──────────────────────────────────────────────────────
cyto = pd.read_csv(CYTOBAND_FILE, sep='\t')
cyto.columns=[str(x).strip().lower() for x in cyto.columns]
cyto=cyto.rename(columns={'chromosome':'chrom','cytoband':'band'})
cyto['chrom']=cyto['chrom'].astype(str).str.replace('chr','',regex=False)
cyto['cytoband']=cyto['chrom']+cyto['band']

def band_region(bands):
    sub=cyto[cyto['cytoband'].isin(bands)]
    if len(sub)==0: return None
    return (sub['chrom'].iloc[0], int(sub['start'].min()), int(sub['end'].max()))

def single_band_region(band_full):
    # band_full e.g. '16p13.11' -> chrom '16', band 'p13.11'
    sub=cyto[cyto['cytoband']==band_full]
    if len(sub)==0: return None
    return (sub['chrom'].iloc[0], int(sub['start'].min()), int(sub['end'].max()))

# ── CLASSICAL SECONDARY CNVs ──────────────────────────────────────
SEC = {
    'del(1p32)':  (['1p32.1','1p32.2','1p32.3'], 'del'),
    '+1q(1q21)':  (['1q21.1','1q21.2','1q21.3'], 'gain'),
    'del(17p13)': (['17p13.1','17p13.2','17p13.3'], 'del'),
}
cnv_defs = {}  # name -> (chrom,start,end,type,origin)
for name,(bands,typ) in SEC.items():
    reg=band_region(bands)
    if reg: cnv_defs[name]=(reg[0],reg[1],reg[2],typ,'classical secondary')

# ── EMPIRICAL TOP RECURRENT (after artifact filtering) ────────────
rec = pd.read_csv(RECURR_CYTO_FILE, sep='\t')
rec['Chromosome']=rec['Chromosome'].astype(str)
rec['band_full']=rec['Chromosome']+rec['Cytoband']
def is_artifact_band(chrom,band):
    chrom=str(chrom); b=str(band)
    if any(b.startswith(x) for x in ['p11','q11','p10','q10','cen']): return True
    if chrom=='14' and b.startswith('q32'): return True
    return False
rec['art']=rec.apply(lambda r: is_artifact_band(r['Chromosome'],r['Cytoband']),axis=1)
rec=rec[(~rec['art'])&(~rec['Chromosome'].isin(['X','Y']))]
dels=rec[rec['CNV_Type_Ajustado'].str.contains('Loss|Homozygous')].sort_values('n_patients',ascending=False).drop_duplicates('band_full').head(TOP_N_CNV)
gains=rec[rec['CNV_Type_Ajustado'].str.contains('Gain|amplification|≥4')].sort_values('n_patients',ascending=False).drop_duplicates('band_full').head(TOP_N_CNV)

for _,r in dels.iterrows():
    reg=single_band_region(r['band_full'])
    if reg: cnv_defs[f"del {r['band_full']}"]=(reg[0],reg[1],reg[2],'del','top deletion')
for _,r in gains.iterrows():
    reg=single_band_region(r['band_full'])
    if reg: cnv_defs[f"gain {r['band_full']}"]=(reg[0],reg[1],reg[2],'gain','top gain')
print(f"  CNVs to test: {len(cnv_defs)} (3 secondary + top {TOP_N_CNV} del + top {TOP_N_CNV} gain)")

# ── SEGMENTS: presence of each CNV per patient ────────────────────
print("Reading CNV segments...")
cnv=pd.read_csv(CNV_SEGMENTS_FILE, sep='\t')
cnv['Chromosome']=cnv['Chromosome'].astype(str).str.replace('chr','',regex=False)
cnv['pid']=cnv['Participant_ID'].astype(str).str.extract(r'(MMRF_\d+)')
cnv['Start']=pd.to_numeric(cnv['Start'],errors='coerce'); cnv['End']=pd.to_numeric(cnv['End'],errors='coerce')
cnv=cnv.dropna(subset=['Start','End','pid'])
all_pids=set(cnv['pid'].unique())
def is_del(t): t=str(t).lower(); return 'loss' in t or 'homozygous' in t or '0 cop' in t or '1 cop' in t
def is_gain(t): t=str(t).lower(); return 'gain' in t or 'amplif' in t or '3 cop' in t or '4 cop' in t

cnv_patients={}
for name,(chrom,s,e,typ,origin) in cnv_defs.items():
    sub=cnv[(cnv['Chromosome']==chrom)&(cnv['Start']<=e)&(cnv['End']>=s)]
    sub=sub[sub['CNV_Type_Ajustado'].apply(is_del if typ=='del' else is_gain)]
    cnv_patients[name]=set(sub['pid'].unique())

# ── TSG LoF MUTATIONS ─────────────────────────────────────────────
print("Reading LoF mutations...")
muts=pd.read_excel(MUTATIONS_FILE); muts['pid']=muts['sample'].str.extract(r'(MMRF_\d+)')
lof=muts[muts['effect'].isin(LOF_EFFECTS)&muts['gene'].isin(TSG_GENES)]
lof_patients=lof.groupby('gene')['pid'].apply(set).to_dict()

# ── Fisher ASSOCIATION ────────────────────────────────────────────
print("Testing associations...")
def gene_in_cnv(gene,cnv_name):
    if gene not in gene_coord: return False
    gc,gs,ge=gene_coord[gene]; c,s,e,_,_=cnv_defs[cnv_name]
    return gc==c and gs<=e and ge>=s

rows=[]
for gene,gpids in lof_patients.items():
    if len(gpids)<MIN_LOF_PATIENTS: continue
    for cnv_name in cnv_defs:
        sec=cnv_patients[cnv_name]
        a=len(gpids&sec); b=len(gpids-sec)
        c=len((all_pids-gpids)&sec); d=len((all_pids-gpids)-sec)
        if (a+b)==0 or (c+d)==0: continue
        OR,p=fisher_exact([[a,b],[c,d]])
        rows.append({
            'TSG':gene,'CNV':cnv_name,'CNV_origin':cnv_defs[cnv_name][4],
            'n_LoF':len(gpids),
            'pct_CNV_among_LoF':round(a/(a+b)*100,1),
            'pct_CNV_among_nonLoF':round(c/(c+d)*100,1),
            'odds_ratio':round(OR,2) if np.isfinite(OR) else np.nan,
            'p':p,
            'co_localized':'Yes' if gene_in_cnv(gene,cnv_name) else 'No'
        })
res=pd.DataFrame(rows)
if len(res)==0:
    raise SystemExit("No tests generated.")

# PER-FAMILY FDR (Option A — mirrors the Wobst et al. design):
#   Family 1 (confirmatory): classical secondary CNVs — pre-specified hypothesis
#   Family 2 (exploratory):  empirical top recurrent — descriptive scan
# Each family receives an independent Benjamini-Hochberg correction.
res['family'] = res['CNV_origin'].apply(
    lambda o: 'confirmatory' if o == 'classical secondary' else 'exploratory')
res['q'] = float('nan')
for fam in ['confirmatory','exploratory']:
    m = res['family']==fam
    if m.sum()>0:
        res.loc[m,'q'] = multipletests(res.loc[m,'p'], method='fdr_bh')[1]
print(f"  Per-family FDR: confirmatory={int((res['family']=='confirmatory').sum())} tests, "
      f"exploratory={int((res['family']=='exploratory').sum())} tests")
res['p']=res['p'].round(4); res['q']=res['q'].round(4)
res=res.sort_values(['family','co_localized','q'])
res.to_csv(os.path.join(RESULTS_DIR,'tsg_lof_vs_cnvs.tsv'),sep='\t',index=False)

for fam in ['confirmatory','exploratory']:
    sub=res[res['family']==fam]
    sig=sub[(sub['q']<=FDR_ALPHA)&(sub['co_localized']=='No')]
    print(f"\n[{fam}] tests={len(sub)} | significant non-co-localized (q<=0.05): {len(sig)}")
    if len(sig):
        print(sig[['TSG','CNV','pct_CNV_among_LoF','pct_CNV_among_nonLoF','odds_ratio','p','q']].to_string(index=False))
    # also show the nominal ones of interest
    nom=sub[(sub['p']<0.05)&(sub['co_localized']=='No')].sort_values('p')
    if len(nom):
        print(f"  -- nominal (p<0.05) in family {fam}:")
        print(nom[['TSG','CNV','pct_CNV_among_LoF','pct_CNV_among_nonLoF','odds_ratio','p','q']].head(10).to_string(index=False))

# ── EXCEL ─────────────────────────────────────────────────────────
from openpyxl import Workbook
from openpyxl.styles import Font,PatternFill,Alignment,Border,Side
from openpyxl.utils import get_column_letter
HEAD={'TSG':'Gene (TSG)','CNV':'CNV','CNV_origin':'CNV origin',
      'family':'Hypothesis\nfamily',
      'n_LoF':'Patients\nwith LoF','pct_CNV_among_LoF':'% with the CNV\n(among LoF)',
      'pct_CNV_among_nonLoF':'% with the CNV\n(no LoF)','odds_ratio':'Odds ratio',
      'p':'p (Fisher)','q':'q (per-family FDR)','co_localized':'Co-localized?'}
cols=list(HEAD.keys())
wb=Workbook(); ws=wb.active; ws.title="LoF x CNV"
thin=Side(style='thin',color="BBBBBB"); brd=Border(left=thin,right=thin,top=thin,bottom=thin)
def C(r,c,v,fill=None,bold=False,align='center',wrap=False,sz=8,color="000000"):
    cl=ws.cell(row=r,column=c,value=v)
    if fill: cl.fill=PatternFill("solid",start_color=fill,end_color=fill)
    cl.font=Font(name='Arial',bold=bold,size=sz,color=color)
    cl.alignment=Alignment(horizontal=align,vertical='center',wrap_text=wrap); cl.border=brd
ws.merge_cells(start_row=1,start_column=1,end_row=1,end_column=len(cols))
C(1,1,"Association of TSG LoF mutation x CNVs (secondary + top recurrent) — CoMMpass",'1F3864',bold=True,sz=11,color="FFFFFF")
ws.row_dimensions[1].height=22
for i,cn in enumerate(cols,1): C(2,i,HEAD[cn],'2E75B6',bold=True,wrap=True,color="FFFFFF")
ws.row_dimensions[2].height=30
for ri,(_,row) in enumerate(res.iterrows()):
    for ci,cn in enumerate(cols,1):
        v=row[cn]
        if pd.isna(v): v='—'
        base='F5F5F5' if ri%2==0 else None; f=base
        if cn=='q' and isinstance(v,(int,float)) and v<=FDR_ALPHA: f='C6EFCE'
        if cn=='co_localized' and v=='Yes': f='FCE4D6'
        C(ri+3,ci,v,f,bold=(ci==1),align='left' if ci<=3 else 'center')
nr=len(res)+4
ws.merge_cells(start_row=nr,start_column=1,end_row=nr,end_column=len(cols))
C(nr,1,"Fisher's exact test (presence of TSG LoF mutation x presence of the CNV). FDR (Benjamini-Hochberg) applied "
       "SEPARATELY per hypothesis family: confirmatory (3 classical secondary CNVs, pre-specified) and "
       "exploratory (study top recurrent). LoF mutation = stop/frameshift/splice/start-stop lost. "
       "Green: q<=0.05. Orange: gene co-localized within the CNV region.",None,sz=7,align='left',wrap=True,color="666666")
ws.row_dimensions[nr].height=44
for i,cn in enumerate(cols,1): ws.column_dimensions[get_column_letter(i)].width=14 if i<=3 else 10
ws.freeze_panes="A3"
wb.save(os.path.join(RESULTS_DIR,'tsg_lof_vs_cnvs.xlsx'))
print(f"\n[OK] Saved: tsg_lof_vs_cnvs.tsv / .xlsx")
