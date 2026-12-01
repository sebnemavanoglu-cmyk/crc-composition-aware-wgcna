from pathlib import Path
import json,hashlib,os
import numpy as np,pandas as pd,sqlite3
from scipy.stats import t,ttest_1samp,hypergeom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];O=R/'results/black_T_followup';S=R/'results/discovery_celltype_extension/20261012T132122_9488';REF=R/'results/all_module_clinical/reference'
wp=R/'data/frozen_module_weights.csv';assert hashlib.sha256(wp.read_bytes()).hexdigest()=='e9afda89b13e15fcf79dce1c050c03234a1cf22be2a1eed75a90b2ef422e3783'
w=pd.read_csv(wp).query("module=='black'");assert len(w)==94
md=pd.read_csv(O/'T_full_metadata.csv');x=pd.read_csv(O/'T_full_expression.csv.gz',index_col=0);x.columns=x.columns.astype(str)
anchors=pd.read_csv(S/'anchors.csv');anchors=anchors[anchors.Cell_type.eq('T cells')].set_index('gene')
primary=md[md.stage.eq('reference_decont_primary')];norm=primary[primary.Class.eq('Normal')];tumor=primary[primary.Class.eq('Tumor')];patients=sorted(set(norm.Patient)&set(tumor.Patient));assert len(patients)==10
delta=pd.DataFrame({pat:x[[str(i) for i in tumor.loc[tumor.Patient.eq(pat),'group_id']]].mean(axis=1)-x[[str(i) for i in norm.loc[norm.Patient.eq(pat),'group_id']]].mean(axis=1) for pat in patients})
have=w[w.gene.isin(x.index)&w.gene.isin(anchors.index)].copy();cal=anchors.loc[have.gene];d=delta.loc[have.gene].to_numpy().T
con=np.divide(d,cal.SD.to_numpy(),out=np.zeros_like(d),where=cal.SD.to_numpy()>0)*have.weight.to_numpy()/have.weight.abs().sum()
old=pd.read_csv(S/'paired_patient_differences.csv');old=old[old.stage.eq('reference_decont_primary')&old.Cell_type.eq('T cells')&old.module.eq('black')].set_index('Patient')
assert np.allclose(con.sum(1),old.loc[patients,'difference'])
def bh(p):
 p=np.asarray(p,dtype=float);order=np.argsort(p);q=np.empty(len(p));q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q
pv=ttest_1samp(d,0,axis=0).pvalue;pv=np.where(np.isfinite(pv),pv,1)
gene=pd.DataFrame(dict(gene=have.gene,weight=have.weight,mean_expression_change=d.mean(0),patients_increased=(d>0).sum(0),patients_decreased=(d<0).sum(0),mean_score_contribution=con.mean(0),patients_positive_contribution=(con>0).sum(0),p=pv,q=bh(pv)))
gene.to_csv(O/'gene_consistency.csv',index=False);delta.to_csv(O/'primary_full_gene_changes.csv');pd.DataFrame(con,index=patients,columns=have.gene).to_csv(O/'patient_frozen_score_contributions.csv')
sets={threshold:set(gene.loc[gene.patients_increased>=threshold,'gene']) for threshold in [9,10]}
db = Path(os.environ.get('ORG_HS_EG_DB_SQLITE', R/'data/reference/org.Hs.eg.db/annotation.sqlite'))
gp = Path(os.environ.get('GO_DB_SQLITE', R/'data/reference/GO.db/GO.sqlite'))
if not db.is_file() or not gp.is_file():
    raise FileNotFoundError(
        'Provide annotation SQLite files with ORG_HS_EG_DB_SQLITE and GO_DB_SQLITE, '
        'or place them under data/reference/. Local R-library paths must not be hard-coded.'
    )
c=sqlite3.connect(f'file:{db}?mode=ro',uri=True);g=sqlite3.connect(f'file:{gp}?mode=ro',uri=True)
mapping=pd.read_sql_query('select distinct i.symbol,i._id,b.go_id from gene_info i join go_bp_all b on i._id=b._id',c);uni=pd.read_sql_query('select symbol,count(distinct _id) n from gene_info group by symbol',c);mapping=mapping[mapping.symbol.isin(uni[uni.n.eq(1)].symbol)];names=dict(pd.read_sql_query("select go_id,term from go_term where ontology='BP'",g).values);mapping=mapping[mapping.go_id.isin(names)]
background=set(have.gene)&set(mapping.symbol);groups={key:set(a.symbol)&background for key,a in mapping.groupby('go_id')};groups={key:members for key,members in groups.items() if 5<=len(members)<=300};enrich=[]
for threshold,geneset in sets.items():
 fg=geneset&background;rows=[]
 for key,members in groups.items():
  hits=members&fg;rows.append(dict(threshold=threshold,GO_ID=key,term=names[key],background=len(background),foreground=len(fg),term_genes=len(members),hits=len(hits),p=hypergeom.sf(len(hits)-1,len(background),len(members),len(fg)),hit_genes=';'.join(sorted(hits))))
 a=pd.DataFrame(rows);a['q']=bh(a.p);enrich.append(a)
enrichment=pd.concat(enrich);enrichment.to_csv(O/'module_restricted_GO_enrichment.csv',index=False)
ai=[str(i) for i in md.loc[md.stage.eq('anchor_author_raw'),'group_id']];sd=x[ai].std(axis=1);eligible=sd.gt(0)&np.isfinite(sd)&delta.notna().all(axis=1);z=delta.loc[eligible].div(sd[eligible],axis=0)
expressed=(x>np.log1p(1)).sum(axis=1)>=x.shape[1]/2;baseline=z.loc[z.index.intersection(x.index[expressed])].median(axis=0);pathrows=[];pathvalues=[];zgenes=set(z.index)
for key,a in mapping.groupby('go_id'):
 members=sorted(set(a.symbol)&zgenes)
 if not 10<=len(members)<=300:continue
 v=z.loc[members].mean(axis=0).to_numpy();margin=t.ppf(.975,9)*v.std(ddof=1)/np.sqrt(10);test=ttest_1samp(v,0)
 stable=[gene for gene in members if expressed[gene] and not gene.startswith('MT-')];rv=z.loc[stable].mean(axis=0).to_numpy()-baseline.to_numpy() if len(stable)>=10 else np.full(10,np.nan);rp=ttest_1samp(rv,0).pvalue
 pathrows.append(dict(GO_ID=key,term=names[key],genes=len(members),mean=v.mean(),ci_low=v.mean()-margin,ci_high=v.mean()+margin,positive=int((v>0).sum()),p=float(test.pvalue) if np.isfinite(test.pvalue) else 1,sensitivity_genes=len(stable),sensitivity_mean=np.mean(rv),sensitivity_p=float(rp) if np.isfinite(rp) else 1));pathvalues.append(v)
pathways=pd.DataFrame(pathrows);pathways['q']=bh(pathways.p);pathways['sensitivity_q']=bh(pathways.sensitivity_p);pathways.sort_values('q').to_csv(O/'full_transcriptome_GO_patient_tests.csv',index=False);pd.DataFrame(np.asarray(pathvalues).T,index=patients,columns=pathways.GO_ID).to_csv(O/'primary_patient_pathway_changes.csv')
def test_values(v,seed):
 v=np.asarray(v);n=len(v);low=high=p=np.nan
 if n>=5:
  margin=t.ppf(.975,n-1)*v.std(ddof=1)/np.sqrt(n);low=v.mean()-margin;high=v.mean()+margin
  if n<=20:
   null=np.array([0.])
   for value in v:null=np.concatenate([null-value,null+value])
   p=float((abs(null/n)>=abs(v.mean())-1e-12).mean())
  else:
   rng=np.random.default_rng(seed);hits=0
   for start in range(0,99999,1000):
    null=rng.choice([-1,1],size=(min(1000,99999-start),n))@v/n;hits+=int((abs(null)>=abs(v.mean())-1e-12).sum())
   p=(hits+1)/100000
 return dict(n_patients=n,mean=float(v.mean()) if n else np.nan,ci_low=low,ci_high=high,p=p,positive=int((v>0).sum()),negative=int((v<0).sum()))
rm=pd.read_csv(REF/'reference_metadata.csv');rx=pd.read_csv(REF/'reference_log2CPM.csv.gz',index_col=0)*np.log(2);rm=rm[rm.lineage.eq('T')&rm.eligible.eq(True)];pairs=sorted(set(rm.loc[rm.tissue.eq('N'),'patient'])&set(rm.loc[rm.tissue.eq('T'),'patient']))
rd=pd.DataFrame({pat:rx[rm.loc[rm.patient.eq(pat)&rm.tissue.eq('T'),'reference_id']].mean(axis=1)-rx[rm.loc[rm.patient.eq(pat)&rm.tissue.eq('N'),'reference_id']].mean(axis=1) for pat in pairs});rd.to_csv(O/'independent_T_gene_changes.csv')
validation=[];contrasts=[]
for j,endpoint in enumerate(['frozen_black','consistent_9_of_10','consistent_10_of_10']):
 desired=list(have.gene) if endpoint=='frozen_black' else sorted(sets[9 if j==1 else 10]);observed=[gene for gene in desired if gene in rd.index and rd.loc[gene].notna().all()];coverage=len(observed)/len(desired) if desired else 0;wc=np.nan
 if endpoint=='frozen_black':
  ww=w.set_index('gene').loc[observed,'weight'];wc=ww.abs().sum()/w.weight.abs().sum();zs=rd.loc[observed].div(anchors.loc[observed,'SD'].replace(0,np.inf),axis=0);values=ww.to_numpy()@zs.to_numpy()/ww.abs().sum()
 else:values=rd.loc[observed].mean(axis=0).to_numpy() if observed else np.full(len(pairs),np.nan)
 ok=coverage>=.8 and (np.isnan(wc) or wc>=.8);row=dict(endpoint=endpoint,genes_total=len(desired),genes_observed=len(observed),coverage=coverage,weight_coverage=wc,eligible=ok)
 row.update(test_values(values,132465+j) if ok else dict(n_patients=len(pairs),mean=np.nan,ci_low=np.nan,ci_high=np.nan,p=np.nan,positive=0,negative=0));validation.append(row)
 if ok:contrasts.extend(dict(endpoint=endpoint,patient=pat,difference=value) for pat,value in zip(pairs,values))
v=pd.DataFrame(validation);v['q_three_endpoints']=bh(v.p.fillna(1));v.to_csv(O/'independent_broad_T_validation.csv',index=False);pd.DataFrame(contrasts).to_csv(O/'independent_broad_T_patient_contrasts.csv',index=False)
sm=pd.read_csv(O/'independent_T_subtype_metadata.csv');sx=np.load(O/'independent_T_subtype_expression.npz');sg=sx['genes'];sw=w.set_index('gene').loc[sg,'weight'];scal=anchors.loc[sg];scz=np.divide(sx['expression']-scal['mean'].to_numpy(),scal.SD.to_numpy(),out=np.zeros_like(sx['expression']),where=scal.SD.to_numpy()>0);sm['score']=scz@sw.to_numpy()/sw.abs().sum();sm.to_csv(O/'independent_T_subtype_scores.csv',index=False);subtests=[];subpairs=[]
assert len(sg)/len(w)>=.8 and sw.abs().sum()/w.weight.abs().sum()>=.8
for k,subtype in enumerate(['TCD4','TCD8','Tgd','TZBTB16']):
 a=sm[sm.subtype.eq(subtype)&sm.eligible.eq(True)];p=a.pivot(index='patient',columns='tissue',values='score').reindex(columns=['N','T']).dropna();vals=p['T']-p['N'];row=dict(subtype=subtype);row.update(test_values(vals.to_numpy(),178341+k));subtests.append(row);subpairs.extend(dict(subtype=subtype,patient=pat,difference=value) for pat,value in vals.items())
st=pd.DataFrame(subtests);st['q_four_subtypes']=bh(st.p.fillna(1));st.loc[st.p.isna(),'q_four_subtypes']=np.nan;st.to_csv(O/'independent_T_subtype_tests.csv',index=False);pd.DataFrame(subpairs).to_csv(O/'independent_T_subtype_patient_contrasts.csv',index=False)
fig,axes=plt.subplots(1,3,figsize=(16,6));top=np.argsort(-con.mean(0))[:20];lim=np.quantile(abs(con[:,top]),.98);im=axes[0].imshow(con[:,top].T,cmap='RdBu_r',aspect='auto',vmin=-lim,vmax=lim);axes[0].set_xticks(range(10),patients,rotation=90);axes[0].set_yticks(range(20),have.gene.iloc[top]);axes[0].set_title('Largest positive frozen-score contributions\nAll ten primary T-labeled pairs');fig.colorbar(im,ax=axes[0],label='Signed score contribution')
for i,row in v.iterrows():
 if pd.notna(row.ci_low):axes[1].plot([row.ci_low,row.ci_high],[i,i],color='black');axes[1].plot(row['mean'],i,'o',color='black')
axes[1].axvline(0,color='gray',ls='--');axes[1].set_yticks(range(3),v.endpoint);axes[1].set_title('Independent broad T lineage\nScore and gene-set contrasts use different units');axes[1].set_xlabel('Tumor minus normal')
for i,row in st.iterrows():
 if pd.notna(row.ci_low):axes[2].plot([row.ci_low,row.ci_high],[i,i],color='black');axes[2].plot(row['mean'],i,'o',color='black')
axes[2].axvline(0,color='gray',ls='--');axes[2].set_yticks(range(4),[(f'{r.subtype}: n={r.n_patients}, q={r.q_four_subtypes:.3g}' if pd.notna(r.p) else f'{r.subtype}: n={r.n_patients}; not evaluated') for r in st.itertuples()]);axes[2].set_title('Independent source-defined T subtypes');axes[2].set_xlabel('Frozen anchored score change');fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(O/f'black_T_followup.{ext}',dpi=170)
plt.close(fig)
lines=['# Frozen black T-cell follow-up','',f'All ten original eligible paired patients retained; {int((con.sum(1)>0).sum())}/10 have higher black score. Original patient score changes reconstructed exactly. {len(have)}/94 genes measured.','',f'Genes increased in >=9/10: {len(sets[9])}; in all ten: {len(sets[10])}. Exploratory BH-significant increasing genes: {int(((gene.q<.05)&(gene.mean_expression_change>0)).sum())}. Largest positive contributions: '+', '.join(have.gene.iloc[top[:10]])+'.','',f'Module-restricted GO enrichment: {int((enrichment[enrichment.threshold.eq(9)].q<.05).sum())} primary terms pass BH among {len(groups)} terms; background {len(background)} annotated black genes.','',f'Full-transcriptome expression summaries: {len(z)} variable genes; {len(pathways)} GO terms tested. These are self-contained patient tests, not competitive enrichment or activity measurements.','']
for row in pathways[pathways.q.lt(.05)&pathways['mean'].gt(0)].sort_values('q').head(12).itertuples():lines.append(f'- {row.term}: mean {row.mean:+.3f}, {row.positive}/10 increases, q={row.q:.4g}; nuclear/expressed/global-shift sensitivity q={row.sensitivity_q:.4g}.')
lines+=['','## Independent broad-lineage validation',v.to_string(index=False),'','## Independent subtype sensitivity',st.to_string(index=False),'','The independent cohort reuses source QC and annotations, unlike the decontaminated reference-labeled primary analysis. TCD4/TCD8 are broad classes; activation, exhaustion, proliferation and finer subtype composition are not matched. No cellular source of MSI differences, cell-intrinsic mechanism, pathway activity or regulator necessity is established. Clinical composition-adjusted association and T-cell expression changes remain distinct findings. Regulatory follow-up remains gated; respiratory enrichment alone does not nominate a validated upstream regulator.']
(O/'FINDINGS.md').write_text('\n'.join(lines),encoding='utf-8')
inputs=[wp,O/'T_full_expression.csv.gz',O/'T_full_metadata.csv',S/'anchors.csv',S/'paired_patient_differences.csv',REF/'reference_log2CPM.csv.gz',REF/'reference_metadata.csv',O/'independent_T_subtype_expression.npz',O/'independent_T_subtype_metadata.csv',db,gp,Path(__file__),Path(__file__).with_name('BLACK_TCELL_FOLLOWUP_PROTOCOL.md'),Path(__file__).with_name('export_black_T_full.R'),Path(__file__).with_name('build_black_T_subtypes.py')]
(O/'manifest.json').write_text(json.dumps(dict(status='COMPLETED',score_reconstruction='PASSED',inputs=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in inputs],limits=['Source single-cell count stream cache reused without rehashing','Broad subtypes not matched activation states','Exploratory selected module']),indent=2));print('\n'.join(lines).replace('\u2212','-'))
