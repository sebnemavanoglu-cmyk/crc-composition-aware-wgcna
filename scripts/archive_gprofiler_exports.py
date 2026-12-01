"""Archive supplied enrichment outputs; no enrichment is rerun."""
from pathlib import Path
import hashlib,json,shutil,os
import pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'results/gprofiler_user_exports/20261013';O.mkdir(parents=True,exist_ok=True)
files=['gProfiler_hsapiens_2026-10-13_'+v+'__intersections.csv' for v in ['16-27-51','16-27-39','16-25-23','16-25-20']]
expected={'16-27-51':'turquoise_cell_context_down','16-27-39':'turquoise_cell_context_up','16-25-23':'black_cell_context_down','16-25-20':'black_cell_context_up'}
queries={n:set((R/'output/gprofiler'/f'{n}.txt').read_text().split()) for n in expected.values()}
rows=[];terms=[];audit=[]
download_dir = Path(os.environ.get('GPROFILER_EXPORT_DIR', 'data/gprofiler_exports'))
if not download_dir.is_dir():
    raise FileNotFoundError(
        'Set GPROFILER_EXPORT_DIR to the directory that contains the four downloaded '
        'g:Profiler intersection CSV files; do not commit those files unless their reuse terms permit it.'
    )
for f in files:
    source=download_dir/f;dest=O/f;shutil.copy2(source,dest);df=pd.read_csv(dest)
    assert {'term_id','adjusted_p_value','intersections','query_size','effective_domain_size'}<=set(df)
    hitset=set(g.strip() for s in df.intersections.fillna('') for g in s.split(',') if g.strip())
    match=[]
    for name,q in queries.items():
        overlap={g for g in hitset if g.upper() in {v.upper() for v in q}}
        match.append(dict(query=name,matched_intersection_symbols=len(overlap),unmatched_intersection_symbols=sorted(hitset-overlap),match_fraction=len(overlap)/len(hitset)))
    match.sort(key=lambda a:a['match_fraction'],reverse=True)
    key=next(k for k in expected if k in f);label=expected[key];assert match[0]['query']==label,'Unexpected list assignment'
    rows.append(dict(file=f,assigned_query=label,assignment_basis='intersection overlap and screenshot terms; submitted list not embedded in export',sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),terms=len(df),submitted_candidate_genes=len(queries[label]),intersection_union=len(hitset),query_sizes=sorted(df.query_size.unique().tolist()),effective_domain_sizes=sorted(df.effective_domain_size.unique().tolist())))
    audit.append(dict(file=f,comparisons=match))
    df.insert(0,'query_context',label);terms.append(df)
combined=pd.concat(terms,ignore_index=True);combined.to_csv(O/'all_four_enrichment_results.csv',index=False)
long=[]
for row in combined.itertuples(index=False):
    for gene in str(row.intersections).split(','):
        long.append(dict(query_context=row.query_context,source=row.source,term_id=row.term_id,term_name=row.term_name,adjusted_p_value=row.adjusted_p_value,gene=gene.strip()))
pd.DataFrame(long).to_csv(O/'term_gene_intersections_long.csv',index=False)
pd.DataFrame(rows).to_csv(O/'export_inventory.csv',index=False)
(O/'assignment_audit.json').write_text(json.dumps(audit,indent=2))
(O/'manifest.json').write_text(json.dumps(dict(status='ARCHIVED_NOT_RERUN',exports=rows,missing_metadata=['exact submitted query','database release','correction method','background setting/custom background list','ordered-query setting','selected sources','ambiguous-ID choices'],notes=['query_size may depend on annotation source; it is not necessarily submitted gene count','highlighted means highlighted export term; completeness of unhighlighted results not established','gene direction is cell-context mean change without gene-level significance filtering']),indent=2))
lines=['# Archived g:Profiler exports','', 'Four original intersection exports supplied by the user were copied unchanged and SHA256-hashed. Matching is based on intersection symbols and screenshot terms; exact submitted lists are not present inside the exports. No enrichment was rerun.','', '| Query | Candidate list genes | Export query sizes | Export rows |','|---|---:|---|---:|']
for r in rows:lines.append(f'| {r["assigned_query"]} | {r["submitted_candidate_genes"]} | {r["query_sizes"]} | {r["terms"]} |')
lines+=['', 'Query-size differences can reflect recognized/annotated genes and source-specific domains; do not label all differences unrecognized IDs. Exports contain term intersections, adjusted p values, query/term sizes and effective domain sizes. They do not establish the correction method or the background setting. GO domain sizes are broad and do not document a module-restricted custom background.', '', 'Direction-only enrichment is exploratory and differs from the earlier module-restricted consistency-subset enrichment. Therefore a new significant term does not overturn the earlier null result: foreground and possibly background differ.', '', 'Black-down PKA binding is driven by EZR and AKAP1; apical-cell annotation by EZR, DCXR, EMP2 and ATP1B3. Those small, borderline terms do not establish pathway inhibition.', '', 'For exact reproduction, save the g:Profiler query/settings report or screenshot including database version, correction, organism, background, selected sources, ordering and ID-disambiguation choices. Use the identical foreground and background on replay.', '', 'Combined export: all_four_enrichment_results.csv. Gene-level intersections: term_gene_intersections_long.csv. Input assignment checks: assignment_audit.json.']
(O/'README.md').write_text('\n'.join(lines),encoding='utf-8')
print(pd.DataFrame(rows)[['assigned_query','terms','submitted_candidate_genes','query_sizes']].to_string(index=False))
print(combined[combined.term_id.isin(['GO:0022904','GO:0006629','GO:0034237'])][['query_context','term_name','adjusted_p_value','intersection_size']].to_string(index=False))
