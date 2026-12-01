"""Export frozen modules with observed expression directions, not weight signs."""
from pathlib import Path
import json,hashlib
import pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'output/gprofiler';O.mkdir(exist_ok=True,parents=True)
wp=R/'data/frozen_module_weights.csv';w=pd.read_csv(wp)
D=R/'results/discovery_composition/20261012T122143+0300_20768/tables'
raw=pd.read_csv(D/'gene_paired_effects_raw.csv');adj=pd.read_csv(D/'gene_paired_effects_immune_stromal.csv')
assert raw.gene.is_unique and adj.gene.is_unique
def sign(x):return 'NA' if pd.isna(x) else '+' if x>0 else '-' if x<0 else '0'
summary=[]
for module,n,cell,patients,path,qcol in [
 ('black',94,'T cells',10,R/'results/black_T_followup/gene_consistency.csv','q'),
 ('turquoise',914,'balanced Stem/TA-like epithelial cE01',18,R/'results/turquoise_patient_gene_audit/gene_consistency.csv','BH_q')]:
    base=w[w.module.eq(module)].copy();assert len(base)==n and base.gene.is_unique
    base=base.rename(columns={'weight':'frozen_signed_weight'})
    for data,label in [(raw,'bulk_raw'),(adj,'bulk_composition_proxy_adjusted')]:
        part=data[['gene','logFC','adj.P.Val']].rename(columns={'logFC':label+'_log2FC','adj.P.Val':label+'_FDR'})
        base=base.merge(part,on='gene',how='left',validate='one_to_one')
        base[label+'_sign']=base[label+'_log2FC'].map(sign)
    c=pd.read_csv(path);assert c.gene.is_unique
    c=c[['gene','mean_expression_change','patients_increased','patients_decreased',qcol]].rename(columns={'mean_expression_change':'cell_mean_log1pCPM_change',qcol:'cell_gene_FDR'})
    base=base.merge(c,on='gene',how='left',validate='one_to_one')
    base['cell_expression_sign']=base.cell_mean_log1pCPM_change.map(sign)
    base['cell_context']=cell;base['cell_paired_patients']=patients
    base['patients_unchanged']=patients-base.patients_increased-base.patients_decreased
    base['bulk_paired_patients']=49
    front=['gene','bulk_raw_sign','bulk_raw_log2FC','bulk_raw_FDR','bulk_composition_proxy_adjusted_sign','bulk_composition_proxy_adjusted_log2FC','bulk_composition_proxy_adjusted_FDR','cell_expression_sign','cell_mean_log1pCPM_change','cell_gene_FDR','patients_increased','patients_decreased','patients_unchanged','cell_paired_patients','cell_context','bulk_paired_patients','module','frozen_signed_weight']
    base[front].to_csv(O/(module+'_genes_with_directions.csv'),index=False,encoding='utf-8-sig',na_rep='NA')
    counts={k:base[k].value_counts().to_dict() for k in ['bulk_raw_sign','bulk_composition_proxy_adjusted_sign','cell_expression_sign']}
    for col,context in [('bulk_raw_sign','bulk_raw'),('bulk_composition_proxy_adjusted_sign','bulk_proxy_adjusted'),('cell_expression_sign','cell_context')]:
        for direction,symbol in [('up','+'),('down','-')]:
            (O/f'{module}_{context}_{direction}.txt').write_text('\n'.join(base.loc[base[col].eq(symbol),'gene'])+'\n',encoding='utf-8')
    summary.append(dict(module=module,genes=n,directions=counts,cell_context=cell,cell_patients=patients,cell_source=str(path)))
(O/'DIRECTION_README.txt').write_text('Expression direction is tumor minus normal: + increased, - decreased, 0 unchanged, NA unavailable. Direction alone does not imply statistically significant regulation. FDR columns are included.\nBulk raw: archived paired limma analysis, GSE271719, 49 patients, log2 expression differences.\nBulk proxy adjusted: archived immune/stromal proxy-adjusted paired gene model; this is NOT single-cell dtangle-adjusted gene DE.\nCell context: black in GSE132465 reference-decontaminated T cells, 10 pairs; turquoise in GSE178341 balanced cE01 Stem/TA-like cells, all 18 pairs retained. Natural-log log1p CPM differences are NOT log2 fold changes. Cell gene tests are exploratory paired t tests with BH within the measured module.\nFrozen weight signs represent coexpression loading; they do not determine up/down expression direction. Missing cell measurements are NA, not zero.\nTXT subsets split by direction WITHOUT significance filtering. Use gene symbols only in g:Profiler; do not paste + or - signs. Choose the context before interpreting enrichment.\n',encoding='utf-8')
inputs=[wp,D/'gene_paired_effects_raw.csv',D/'gene_paired_effects_immune_stromal.csv',R/'results/black_T_followup/gene_consistency.csv',R/'results/turquoise_patient_gene_audit/gene_consistency.csv',Path(__file__)]
(O/'direction_export_manifest.json').write_text(json.dumps(dict(summary=summary,inputs=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in inputs]),indent=2))
print(json.dumps(summary,indent=2))
