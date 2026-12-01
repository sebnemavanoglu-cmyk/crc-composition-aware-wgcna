from pathlib import Path
import json,csv,collections
o=Path.cwd()/'output/all_module_GO_spatial'
audit=[]; summary=[]; intersections=[]
for k in range(1,12):
 d=json.loads((o/f'api_responses/Module_{k:02}_response.json').read_text())
 gm=d['meta']['genes_metadata']; mapping=gm['query']['query_1']['mapping']
 genes=(o/f'gene_lists/Module_{k:02}.txt').read_text().splitlines()
 counts=collections.Counter()
 for gene in genes:
  ids=mapping.get(gene,[]); status='unique' if len(ids)==1 else ('ambiguous' if len(ids)>1 else 'unmapped')
  counts[status]+=1;audit.append(dict(module=k,gene=gene,status=status,ensembl_ids=';'.join(ids)))
 sig=[r for r in d['result'] if r['significant']]; bp=sorted([r for r in sig if r['source']=='GO:BP'],key=lambda r:r['p_value'])
 ensgs=gm['query']['query_1']['ensgs']; reverse={e:g for g,ids in mapping.items() for e in ids}
 for r in sig:
  hit=[e for e,codes in zip(ensgs,r.get('intersections',[])) if codes]
  intersections.append(dict(module=k,source=r['source'],term_id=r['native'],term_name=r['name'],adjusted_p=r['p_value'],intersection_size=r['intersection_size'],genes=';'.join(reverse.get(e,e) for e in hit),ensembl_ids=';'.join(hit)))
 summary.append(dict(module=k,n_input=len(genes),n_unique=counts['unique'],n_ambiguous=counts['ambiguous'],n_unmapped=counts['unmapped'],n_sig_BP=sum(r['source']=='GO:BP' for r in sig),n_sig_MF=sum(r['source']=='GO:MF' for r in sig),n_sig_CC=sum(r['source']=='GO:CC' for r in sig),strongest_BP=bp[0]['name'] if bp else '',version=d['meta']['version']))
for name,rows in [('gene_identifier_audit.csv',audit),('GO_module_overview.csv',summary),('GO_significant_gene_intersections.csv',intersections)]:
 with (o/name).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(json.dumps(summary,indent=2))
