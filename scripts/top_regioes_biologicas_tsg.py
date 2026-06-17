"""
═══════════════════════════════════════════════════════════════════════════
TOP 10 BIOLOGICAL RECURRENT REGIONS (filtered) + TSG annotation — CoMMpass
═══════════════════════════════════════════════════════════════════════════
The pipeline does NOT mask centromeric/Ig regions. The raw most-recurrent
regions are dominated by technical artifacts (centromeres, the IGH locus, chr Y).
This script removes those regions and identifies the top 10 REAL (potentially
oncogenic) ones, by 1 Mb bins and by exact segments, annotating COSMIC TSGs.

FILTERS applied (hg38):
  - Pericentromeric regions (centromere +/- 3 Mb, UCSC hg38 table)
  - Immunoglobulin and TCR loci (IGH, IGK, IGL, TRA, TRB, TRG) — physiological rearrangement
  - Sex chromosomes (X, Y)

For each retained top region, annotates the COSMIC TSGs (Tier 1 autosomal) it contains.

Outputs:
  top10_bins_biologicas_anotadas.tsv / .xlsx
  top10_segmentos_biologicas_anotados.tsv / .xlsx
═══════════════════════════════════════════════════════════════════════════
"""
import os
import pandas as pd

RESULTS_DIR = r"X:\DowOutroGoo\Nova versão da analise\results-20260609T150727Z-3-001\results"
BINS_FILE   = os.path.join(RESULTS_DIR, "cnv_recurrence_by_bins_1Mb.tsv")
SEGEX_FILE  = os.path.join(RESULTS_DIR, "cnv_recurrence_by_segmentid_exact__by_patient.tsv")
COSMIC_FILE = os.path.join(RESULTS_DIR, "Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz")
N = 908
TOP_N = 10

# ── Regions to exclude (hg38) ─────────────────────────────────────
CENTROMERES_HG38 = {
    '1':123400000,'2':93900000,'3':90900000,'4':50000000,'5':48800000,
    '6':59800000,'7':60100000,'8':45200000,'9':43000000,'10':39800000,
    '11':53400000,'12':35500000,'13':17700000,'14':17200000,'15':19000000,
    '16':36800000,'17':25100000,'18':18500000,'19':26200000,'20':28100000,
    '21':12000000,'22':15000000,
}
PERICENTRO_MARGIN = 3_000_000
IG_TCR_LOCI = [
    ('14',105550000,106880000,'IGH'),('2',88800000,90240000,'IGK'),
    ('22',22020000,22920000,'IGL'),('14',21620000,22550000,'TRA'),
    ('7',142290000,142810000,'TRB'),('7',38240000,38370000,'TRG'),
]

def artifact_label(chrom, start, end):
    chrom = str(chrom).replace('chr','')
    if chrom in ('X','Y','23','24'): return 'sex chromosome'
    if chrom in CENTROMERES_HG38:
        cen = CENTROMERES_HG38[chrom]
        if start <= cen+PERICENTRO_MARGIN and end >= cen-PERICENTRO_MARGIN:
            return 'pericentromeric'
    for ic,is_,ie,name in IG_TCR_LOCI:
        if chrom==ic and start<=ie and end>=is_:
            return f'locus {name}'
    return None

# ── COSMIC TSGs ───────────────────────────────────────────────────
cgc = pd.read_csv(COSMIC_FILE, sep='\t', compression='gzip')
cgc['ROLE_IN_CANCER']=cgc['ROLE_IN_CANCER'].fillna('')
tsg=cgc[cgc['ROLE_IN_CANCER'].str.contains('TSG') & cgc['TIER'].isin([1])].copy()
tsg=tsg.dropna(subset=['CHROMOSOME','GENOME_START','GENOME_STOP'])
tsg['CHROMOSOME']=tsg['CHROMOSOME'].astype(str).str.replace('chr','',regex=False)
tsg=tsg[~tsg['CHROMOSOME'].isin(['X','Y','23','24'])]
tsg['GENOME_START']=tsg['GENOME_START'].astype(int); tsg['GENOME_STOP']=tsg['GENOME_STOP'].astype(int)

def tsgs_in(chrom, start, end):
    chrom=str(chrom).replace('chr','')
    h=tsg[(tsg['CHROMOSOME']==chrom)&(tsg['GENOME_START']<=end)&(tsg['GENOME_STOP']>=start)]
    return ", ".join(f"{r['GENE_SYMBOL']} ({r['CHR_BAND']})" for _,r in h.iterrows()) if len(h) else "—"

# ── BINS ──────────────────────────────────────────────────────────
print("Processing 1 Mb bins...")
bins = pd.read_csv(BINS_FILE, sep='\t')
bins['Chromosome']=bins['Chromosome'].astype(str).str.replace('chr','',regex=False)
bins['artifact']=bins.apply(lambda r: artifact_label(r['Chromosome'],r['BinStart'],r['BinEnd']),axis=1)
bins_bio = bins[bins['artifact'].isna()].copy()
bins_top = bins_bio.sort_values('n_patients',ascending=False).head(TOP_N).copy()
bins_top['pct']=(bins_top['n_patients']/N*100).round(1)
bins_top['TSGs_contained']=bins_top.apply(lambda r: tsgs_in(r['Chromosome'],r['BinStart'],r['BinEnd']),axis=1)
bins_out = bins_top[['BinID','Chromosome','BinStart','BinEnd','CNV_Type_Ajustado','n_patients','pct','TSGs_contained']]
bins_out.columns=['Region (bin)','Chromosome','Start','End','CNV type','Patients','%','TSGs contained']
bins_out.to_csv(os.path.join(RESULTS_DIR,'top10_bins_biologicas_anotadas.tsv'),sep='\t',index=False)
print(f"  Top 10 biological bins:\n{bins_out.to_string(index=False)}")

# ── EXACT SEGMENTS ────────────────────────────────────────────────
print("\nProcessing exact segments...")
seg = pd.read_csv(SEGEX_FILE, sep='\t')
# parse coordinates
if 'Chromosome' not in seg.columns:
    seg[['Chromosome','pos']]=seg['SegmentID_exact'].str.split(':',expand=True)
    seg[['Start','End']]=seg['pos'].str.split('-',expand=True).astype(int)
seg['Chromosome']=seg['Chromosome'].astype(str).str.replace('chr','',regex=False)
seg['artifact']=seg.apply(lambda r: artifact_label(r['Chromosome'],int(r['Start']),int(r['End'])),axis=1)
seg_bio = seg[seg['artifact'].isna()].copy()
# dedup by SegmentID (the by_patient file may have multiple rows)
if 'n_patients' not in seg_bio.columns:
    grp = seg_bio.groupby('SegmentID_exact').size().reset_index(name='n_patients')
    seg_bio = seg_bio.drop_duplicates('SegmentID_exact').merge(grp,on='SegmentID_exact')
seg_top = seg_bio.sort_values('n_patients',ascending=False).head(TOP_N).copy()
seg_top['pct']=(seg_top['n_patients']/N*100).round(1)
seg_top['TSGs_contained']=seg_top.apply(lambda r: tsgs_in(r['Chromosome'],int(r['Start']),int(r['End'])),axis=1)
cols=['SegmentID_exact','Chromosome','Start','End','CNV_Type_Ajustado','n_patients','pct','TSGs_contained']
cols=[c for c in cols if c in seg_top.columns]
seg_out=seg_top[cols].copy()
seg_out.to_csv(os.path.join(RESULTS_DIR,'top10_segmentos_biologicas_anotados.tsv'),sep='\t',index=False)
print(f"  Top 10 biological segments:\n{seg_out.to_string(index=False)}")

# ── EXCEL ─────────────────────────────────────────────────────────
from openpyxl import Workbook
from openpyxl.styles import Font,PatternFill,Alignment,Border,Side
from openpyxl.utils import get_column_letter

def to_excel(df,path,title):
    wb=Workbook(); ws=wb.active; ws.title="Top regions"
    thin=Side(style='thin',color="BBBBBB"); brd=Border(left=thin,right=thin,top=thin,bottom=thin)
    nc=len(df.columns)
    def C(r,c,v,fill=None,bold=False,align='center',wrap=False,sz=9,color="000000"):
        cl=ws.cell(row=r,column=c,value=v)
        if fill: cl.fill=PatternFill("solid",start_color=fill,end_color=fill)
        cl.font=Font(name='Arial',bold=bold,size=sz,color=color)
        cl.alignment=Alignment(horizontal=align,vertical='center',wrap_text=wrap); cl.border=brd
    ws.merge_cells(start_row=1,start_column=1,end_row=1,end_column=nc)
    C(1,1,title,'1F3864',bold=True,sz=11,color="FFFFFF"); ws.row_dimensions[1].height=22
    for i,cn in enumerate(df.columns,1): C(2,i,cn,'2E75B6',bold=True,wrap=True,color="FFFFFF")
    ws.row_dimensions[2].height=28
    for ri,(_,row) in enumerate(df.iterrows()):
        for ci,cn in enumerate(df.columns,1):
            v=row[cn]; base='F5F5F5' if ri%2==0 else None
            C(ri+3,ci,v,base,bold=(ci==1),align='left' if cn=='TSGs contained' or ci==1 else 'center',
              wrap=(cn=='TSGs contained'),sz=8)
    widths=[16,9,11,11,18,9,6,40][:nc]
    for i,w in enumerate(widths,1): ws.column_dimensions[get_column_letter(i)].width=w
    wb.save(path); print(f"  Excel: {path}")

to_excel(bins_out,os.path.join(RESULTS_DIR,'top10_bins_biologicas_anotadas.xlsx'),
         "Top 10 biological recurrent regions (1 Mb bins, artifacts removed) — CoMMpass")
seg_out_x=seg_out.rename(columns={'SegmentID_exact':'Segment','CNV_Type_Ajustado':'CNV type',
                                  'n_patients':'Patients','pct':'%','TSGs_contained':'TSGs contained'})
to_excel(seg_out_x,os.path.join(RESULTS_DIR,'top10_segmentos_biologicas_anotados.xlsx'),
         "Top 10 biological recurrent segments (exact, artifacts removed) — CoMMpass")

print("\n[OK] Done.")
