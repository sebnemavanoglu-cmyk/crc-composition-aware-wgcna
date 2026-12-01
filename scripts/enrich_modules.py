"""Export fixed module queries and archive public g:Profiler GO responses.
Run from project root with Python 3; standard library only. No installation.
"""
from pathlib import Path
import csv, json, hashlib, urllib.request, datetime, time, subprocess
ROOT = Path.cwd()
OUT = ROOT / 'output/all_module_GO_spatial'
OUT.mkdir(parents=True, exist_ok=True)
for d in ['gene_lists','api_responses']: (OUT/d).mkdir(exist_ok=True)
WEIGHTS = ROOT/'data/frozen_module_weights.csv'
ASSIGN = ROOT/'data/discovery_network_assignments.csv'
colors = ['turquoise','blue','brown','yellow','green','red','black','pink','magenta','purple','greenyellow']
rows = list(csv.DictReader(WEIGHTS.open(encoding='utf-8-sig')))
assign = list(csv.DictReader(ASSIGN.open(encoding='utf-8-sig')))
background = sorted(set(r['gene'] for r in assign))
assert len(background)==5000
(OUT/'gene_lists/network_background_5000.txt').write_text('\n'.join(background)+'\n')
summary=[]; combined=[]
for num,color in enumerate(colors,1):
    genes=sorted(set(r['gene'] for r in rows if r['module']==color))
    assert genes and set(genes)<=set(background)
    assert set(genes)==set(r['gene'] for r in assign if r['archived_color']==color)
    (OUT/f'gene_lists/Module_{num:02}.txt').write_text('\n'.join(genes)+'\n')
    payload=dict(organism='hsapiens',query=genes,sources=['GO:BP','GO:MF','GO:CC'],ordered=False,
                 no_iea=False,all_results=True,measure_underrepresentation=False,
                 domain_scope='custom',background=background,significance_threshold_method='g_SCS',
                 user_threshold=0.05,no_evidences=False)
    (OUT/f'api_responses/Module_{num:02}_request.json').write_text(json.dumps(payload,indent=2))
    responsefile=OUT/f'api_responses/Module_{num:02}_response.json'
    status='COMPLETED'; err=''
    try:
        if responsefile.exists(): response=json.loads(responsefile.read_text())
        else:
            req=urllib.request.Request('https://biit.cs.ut.ee/gprofiler/api/gost/profile/',data=json.dumps(payload).encode(),headers={'Content-Type':'application/json','User-Agent':'CRC-fixed-module-reproducibility/1.0'})
            try:
                with urllib.request.urlopen(req,timeout=180) as conn: response=json.load(conn)
            except urllib.error.URLError as error:
                # Use Windows' trusted certificate store; TLS validation remains enabled.
                if 'CERTIFICATE_VERIFY_FAILED' not in str(error): raise
                ps="""$ErrorActionPreference='Stop'; $p=Join-Path (Get-Location) 'output/all_module_GO_spatial/api_responses/Module_%02d_request.json'; $b=[System.IO.File]::ReadAllText($p); $r=Invoke-WebRequest -Uri 'https://biit.cs.ut.ee/gprofiler/api/gost/profile/' -Method Post -Body $b -ContentType 'application/json' -UseBasicParsing -TimeoutSec 180; $r.Content""" % num
                done=subprocess.run(['powershell','-NoProfile','-Command',ps],capture_output=True,text=True,check=True)
                response=json.loads(done.stdout)
            responsefile.write_text(json.dumps(response,indent=2))
        if 'result' not in response: raise ValueError(str(response)[:400])
        for r in response['result']:
            combined.append(dict(module=f'Module {num}',module_number=num,source=r['source'],term_id=r['native'],term_name=r['name'],adjusted_p=r['p_value'],significant=r['significant'],query_size=r['query_size'],intersection_size=r['intersection_size'],term_size=r['term_size'],effective_domain_size=r['effective_domain_size']))
        count=sum(r['significant'] for r in response['result'])
    except Exception as e: status='FAILED';err=str(e);count=''
    summary.append(dict(module=f'Module {num}',archived_color=color,n_genes=len(genes),status=status,n_significant_GO=count,error=err))
    print(summary[-1],flush=True)
    time.sleep(0.2)
def save(name,records):
    if records:
        with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
save('module_query_manifest.csv',summary);save('all_modules_GO_full_results.csv',combined)
save('all_modules_GO_significant.csv',[r for r in combined if r['significant']])
(OUT/'enrichment_provenance.json').write_text(json.dumps(dict(timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),background='All 5000 discovery network genes including unassigned grey genes',inputs=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [WEIGHTS,ASSIGN,Path(__file__)]],multiplicity='g:SCS within each module query; no additional across-module correction claimed',interpretation='Whole-module membership enrichment, not directional expression or pathway activity'),indent=2))
