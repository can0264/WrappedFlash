"""Build the full appendix from the individual trial records; run after experiment.py."""
from collections import defaultdict
import csv,math,statistics
from pathlib import Path
g=defaultdict(list)
for r in csv.DictReader(open('trials.csv')):
    g[r['case'],int(r['n']),int(r['span']),r['method']].append(r)
assert len(g)==120
methods=['Raw','Shortest','Largest gap','Pair only','Unique only','Consensus']
lines=[r'\clearpage\onecolumn\appendix']
for ix,n in enumerate([4,8,16,0]):
    if ix:lines.append(r'\clearpage')
    title=f'Exact measurements: {n} cameras' if n else 'Image noise and span misspecification: 8 cameras'
    lines.append(r'\section{'+title+'}')
    lines.append(r'\noindent '+(r'Each block uses 500 arrays with period 128 and the indicated true span $B$. The estimator receives the correct bound. A slip changes the delay by one full period, so every nonzero error also violates the zero-error bound.' if n else r'The true span is 88. Peak denotes flash intensity; the image trials use $B=88$ and $e=2$. Bound 72 and Bound 104 reuse exact phases with $e=0$ and deliberately change the supplied span limit. The image arrays satisfying the localization assumption number 500, 464, and 4, respectively.'))
    lines.append(r'\par\medskip\noindent\textbf{Reading the table.} Kept counts accepted pairs out of '+f'{500*(n or 8)*((n or 8)-1)//2:,}'+r' per row. Coverage and its standard error (SE) are in percentage points. Slip and violation rates use accepted pairs as their denominator. A slip has absolute error at least 64 rows; a violation exceeds $2e$. MAE is the mean absolute error in rows. A dash denotes no accepted pairs.\par\medskip')
    lines.append(r'\begin{center}\small\renewcommand{\arraystretch}{1.13}\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrrrrr@{}}\toprule Setting & Rule & Kept & Cover. & SE & Slips & Slip (\%) & Viol. (\%) & MAE\\\midrule')
    cases=[('Exact',n,b,'$B='+str(b)+'$') for b in [48,72,88,104,112]] if n else [(c,8,88,label) for c,label in zip(['Image64','Image16','Image8','Under','Over'],['Peak 64','Peak 16','Peak 8','Bound 72','Bound 104'])]
    for k,(case,num,b,label) in enumerate(cases):
        if k:lines.append(r'\midrule')
        for j,m in enumerate(methods):
            rows=g[case,num,b,m]
            assert len(rows)==len(set(x['trial'] for x in rows))==500
            p,a,s,v,d=[sum(int(x[f]) for x in rows) for f in ['pairs','accepted','slips','beyond_bound','abs_sum']]
            se=statistics.stdev([100*int(x['accepted'])/int(x['pairs']) for x in rows])/math.sqrt(len(rows))
            assert 0<=s<=v<=a<=p
            if m=='Consensus' and case not in ['Under','Over']:assert not any(int(x['beyond_bound']) and int(x['detector_ok']) for x in rows)
            cells=[label if j==0 else '',m,f'{a:,}',f'{100*a/p:.2f}',f'{se:.2f}',f'{s:,}']+([f'{100*s/a:.2f}',f'{100*v/a:.2f}',f'{d/a:.2f}'] if a else ['--']*3)
            lines.append(' & '.join(cells)+r'\\')
    lines.append(r'\bottomrule\end{tabular*}\end{center}')
    lines.append(r'\noindent\textbf{'+['Four cameras.','Eight cameras.','Sixteen cameras.','Negative controls.'][ix]+'} '+[r'At span 88, two of the four cameras are fixed endpoints. Interior observations can invalidate a competing cut, but there are only two such observations. The experiment therefore exposes ambiguity even without detector noise.',r'The 88-row block reproduces the main comparison. The difference between the two array rules is 1,505 accepted pairs; both exclude every pair whose delay is ambiguous under their respective acceptance policies.',r'Adding cameras increases the number of pair queries per array to 120. Standard errors use the 500 independent arrays, not 60,000 independent pairs. The wide-span blocks retain ambiguity even with sixteen views.',r'When the bound is too small, only six of 500 arrays admit a cut. Their 168 accepted pairs include 72 slips. These are failures of the supplied bound, not errors under the assumptions of the proposition.'][ix])
Path('results.tex').write_text('\n'.join(lines)+'\n',encoding='utf8')
print('Validated all 120 rows, 60,000 trial-method records.')
