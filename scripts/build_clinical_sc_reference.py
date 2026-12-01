"""Donor/specimen pseudobulks for frozen-module clinical composition sensitivity."""
from pathlib import Path
from collections import Counter
import json, logging, hashlib
import numpy as np
import pandas as pd
import h5py
from scipy.sparse import csc_matrix

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data/reference/GSE178341'
O=ROOT/'results/all_module_clinical/reference'
O.mkdir(parents=True,exist_ok=True)
logging.basicConfig(level=logging.INFO,handlers=[logging.StreamHandler(),logging.FileHandler(O/'execution.log')])
mapping={'Epi':'epithelial','TCD4':'T','TCD8':'T','Tgd':'T','TZBTB16':'T','B':'B_plasma','Plasma':'B_plasma','Macro':'myeloid','Mono':'myeloid','DC':'myeloid','Granulo':'myeloid','Endo':'endothelial','Fibro':'fibroblast','Peri':'mural','SmoothMuscle':'mural','Mast':'mast'}
md=pd.read_csv(D/'GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz').merge(pd.read_csv(D/'GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz'),left_on='sampleID',right_on='cellID',validate='one_to_one').set_index('sampleID')
md['lineage']=md.clMidwayPr.map(mapping)
md.groupby(['clMidwayPr','PROCESSING_TYPE'],dropna=False).size().rename('cells').to_csv(O/'source_cell_inventory.csv')
md=md[md.PROCESSING_TYPE.eq('unsorted') & md.SPECIMEN_TYPE.isin(['N','T']) & md.PID.notna() & md.lineage.notna()]
cache=json.loads((D/'stream_cache/manifest.json').read_text());assert cache['status']=='COMPLETED'
a={r['name']:np.memmap(r['path'],dtype=r['dtype'],mode='r',shape=(r['length'],)) for r in cache['arrays']}
dec=lambda v:[x.decode() if isinstance(x,bytes) else str(x) for x in v]
agg={}
with h5py.File(D/'GSE178341_crc10x_full_c295v4_submit.h5') as h:
 g=h['matrix'];names=dec(g['features/name'][:]);bars=dec(g['barcodes'][:]);ptr=g['indptr'][:];shape=tuple(g['shape'][:]);freq=Counter(names)
 ix=np.array([i for i,v in enumerate(names) if freq[v]==1]);genes=np.array(names)[ix]
 for start in range(0,len(bars),4096):
  stop=min(start+4096,len(bars));m=md.reindex(bars[start:stop]);keep=m.PID.notna().to_numpy()
  if not keep.any():continue
  lo=int(ptr[start]);hi=int(ptr[stop]);b=csc_matrix((np.asarray(a['data'][lo:hi]),np.asarray(a['indices'][lo:hi]),ptr[start:stop+1]-lo),shape=(shape[0],stop-start))
  lib=np.asarray(b.sum(0)).ravel();m=m.assign(index=np.arange(stop-start));m=m[keep & (lib>0)];sub=b[ix,:]
  for key,v in m.groupby(['PID','SPECIMEN_TYPE','lineage']):
   ii=v['index'].to_numpy()
   if key not in agg:agg[key]=[0,0.,np.zeros(len(ix))]
   q=agg[key];q[0]+=len(ii);q[1]+=lib[ii].sum();q[2]+=np.asarray(sub[:,ii].sum(1)).ravel()
  if start%32768==0:logging.info('processed %s/%s',stop,len(bars))
rows=[];expr=[]
for (p,t,l),(n,lib,v) in sorted(agg.items()):
 rows.append(dict(patient=p,tissue=t,lineage=l,cells=n,library=lib,eligible=n>=50));expr.append(np.log2(v/lib*1e6+1))
meta=pd.DataFrame(rows);meta['reference_id']=['ref_%04d'%i for i in range(len(meta))];meta.to_csv(O/'reference_metadata.csv',index=False)
pd.DataFrame(np.asarray(expr).T,index=genes,columns=meta.reference_id).to_csv(O/'reference_log2CPM.csv.gz',index_label='gene')
(O/'manifest.json').write_text(json.dumps(dict(status='COMPLETED',classes=mapping,pseudobulks=len(meta),eligible=int(meta.eligible.sum()),normalization='log2(CPM+1); unique gene symbols only',limitations=['Source annotations reused','Relative RNA mixtures need not equal cell proportions','Cache binaries reused without rehashing']),indent=2))
logging.info('COMPLETED %s',O)
