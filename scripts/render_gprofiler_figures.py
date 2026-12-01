from pathlib import Path
import csv,math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path.cwd();O=R/'output/full_paper/gprofiler_figures';O.mkdir(exist_ok=True)
rows=list(csv.DictReader((R/'results/gprofiler_user_exports/20261013/all_four_enrichment_results.csv').open(encoding='utf-8-sig')))
for ctx,title in [('black_cell_context_up','Module 7 increasing T-cell genes'),('black_cell_context_down','Module 7 decreasing T-cell genes'),('turquoise_cell_context_down','Module 1 decreasing epithelial genes'),('turquoise_cell_context_up','Module 1 increasing epithelial genes')]:
 a=[x for x in rows if x['query_context']==ctx];a.sort(key=lambda x:(x['source'],float(x['adjusted_p_value'])))
 fig,ax=plt.subplots(figsize=(12,max(3,len(a)*.29+1.8)))
 labels=[x['term_name']+' ['+x['source']+']' for x in a];vals=[-math.log10(float(x['adjusted_p_value'])) for x in a]
 colors={'GO:BP':'#227c9d','GO:MF':'#b36a2e','GO:CC':'#6c5998'}
 ax.barh(range(len(a)),vals,color=[colors.get(x['source'],'gray') for x in a]);ax.set_yticks(range(len(a)),labels,fontsize=9);ax.invert_yaxis();ax.set_xlabel('−log10(reported adjusted P value)');ax.set_title(title,fontsize=13,pad=12);ax.axvline(-math.log10(.05),color='gray',linestyle=':',linewidth=1)
 ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(O/(ctx+'.png'),dpi=220);fig.savefig(O/(ctx+'.pdf'));plt.close(fig)
print('Rendered all 62 exported terms in four figures; no enrichment rerun')
