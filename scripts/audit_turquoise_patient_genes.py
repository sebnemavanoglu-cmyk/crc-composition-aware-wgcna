"""Exploratory paired gene audit; no selection or refitting of the frozen score."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]
D=R/'results/turquoise_common_support/20261012T223426Z'
V=R/'results/turquoise_epithelial_validation/20261012T221621Z'
O=R/'results/turquoise_patient_gene_audit';O.mkdir(exist_ok=True)
s=pd.read_csv(D/'pseudobulk_scores.csv');cal=pd.read_csv(V/'score_calibration.csv')
data=np.load(D/'pseudobulk_expression.npz');x=data['log1p_CPM']
assert list(data['genes'])==cal.gene.tolist() and len(x)==len(s)
sub=s[s.layer.eq('balanced') & s.state.eq('cE01 (Stem/TA-like)')]
pairs=sub.pivot(index='patient',columns='tissue',values='score').dropna()
assert len(pairs)==18
diff=[]
for pat in pairs.index:
    q=sub[sub.patient.eq(pat)]
    diff.append(x[q[q.tissue.eq('T')].index[0]]-x[q[q.tissue.eq('N')].index[0]])
diff=np.asarray(diff)
con=np.divide(diff,cal.sd.to_numpy(),out=np.zeros_like(diff),where=cal.sd.to_numpy()>0)*cal.weight.to_numpy()/cal.weight.abs().sum()
assert np.allclose(con.sum(1),pairs['T']-pairs['N'])
pd.DataFrame(diff,index=pairs.index,columns=cal.gene).to_csv(O/'patient_gene_expression_changes.csv')
pd.DataFrame(con,index=pairs.index,columns=cal.gene).to_csv(O/'patient_frozen_score_contributions.csv')
test=ttest_1samp(diff,0,axis=0);pv=np.where(np.isfinite(test.pvalue),test.pvalue,1)
order=np.argsort(pv);q=np.empty(len(pv));q[order]=np.minimum(1,np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1])
g=pd.DataFrame({'gene':cal.gene,'weight':cal.weight,'mean_expression_change':diff.mean(0),'patients_decreased':(diff<0).sum(0),'patients_increased':(diff>0).sum(0),'patients_unchanged':(diff==0).sum(0),'mean_score_contribution':con.mean(0),'patients_negative_contribution':(con<0).sum(0),'paired_t_p':pv,'BH_q':q})
g.to_csv(O/'gene_consistency.csv',index=False)
similarity=np.corrcoef(diff);pd.DataFrame(similarity,index=pairs.index,columns=pairs.index).to_csv(O/'patient_profile_correlations.csv')
top=np.argsort(con.mean(0))[:30]
fig,ax=plt.subplots(figsize=(12,9));values=con[:,top].T
lim=np.quantile(abs(values),.98);im=ax.imshow(values,aspect='auto',cmap='RdBu_r',vmin=-lim,vmax=lim)
ax.set_xticks(range(18),pairs.index,rotation=90);ax.set_yticks(range(30),cal.gene.iloc[top]);ax.set_title('Largest negative mean contributions to frozen turquoise score\nAll 18 balanced Stem/TA-like patient pairs; exploratory display')
fig.colorbar(im,ax=ax,label='Signed contribution: tumor minus normal');fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(O/f'patient_gene_contributions.{ext}',dpi=170)
plt.close(fig)
negative=(pairs['T']-pairs['N'])<0
median=np.median(similarity[np.triu_indices(18,1)])
report=f'''# Turquoise patient-level gene audit

The balanced Stem/TA-like comparison contains 18 paired patients, of whom {negative.sum()} have a lower frozen score. All 18 are retained; selecting only the 17 decreases would bias the audit.

Mapped genes: {len(g)}. Genes decreased in all 18: {int((g.patients_decreased==18).sum())}; in at least 17: {int((g.patients_decreased>=17).sum())}; in at least 15: {int((g.patients_decreased>=15).sum())}.

Exploratory paired gene tests across all mapped genes: {int(((g.BH_q<.05)&(g.mean_expression_change<0)).sum())} decreased at BH q<0.05. These gene tests are post-hoc, use paired t tests, and require independent replication. Median patient-to-patient correlation of gene-change profiles: {median:.3f}.

Genes contributing most strongly to the score decrease: {', '.join(cal.gene.iloc[top[:10]])}.

Raw expression decrease and negative score contribution are different when weights are negative. Frozen genes, weights, calibration and the full denominator are unchanged. The contribution matrix exactly reconstructs every patient's score change. The top-30 figure is a descriptive display selected by mean contribution, not a new signature.

Pathway enrichment should use independent versioned gene sets, the measured-gene background, and all 18 paired patients. A decrease restricted to turquoise genes can describe processes represented in this module but cannot establish genome-wide pathway suppression. Expression associations cannot establish that a pathway is required to drive a mechanism; that requires perturbation evidence.
'''
(O/'FINDINGS.md').write_text(report,encoding='utf-8')
inputs=[D/'pseudobulk_scores.csv',D/'pseudobulk_expression.npz',V/'score_calibration.csv',Path(__file__)]
(O/'manifest.json').write_text(json.dumps({'status':'COMPLETED','score_reconstruction':'PASSED','inputs':[{'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in inputs]},indent=2))
print(report)
