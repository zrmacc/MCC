"""Write the high-frailty investigation as Markdown and standalone HTML."""
from pathlib import Path
import csv, html, json, math

RUN=Path(__file__).resolve().parents[1]
def read(name):
    with (RUN/name).open() as f:return list(csv.DictReader(f))
s=read('tables/summary.csv');a=json.loads((RUN/'checks/completion.json').read_text())
def select(**kwargs):return [r for r in s if all(str(r.get(k))==str(v) for k,v in kwargs.items())]
def fnum(v,d=3):
    try:return f'{float(v):.{d}g}' if math.isfinite(float(v)) else 'NA'
    except (ValueError,TypeError):return str(v)
def pct(v):return f'{100*float(v):.1f}%'
def cint(r):return f"{pct(r['coverage'])} [{pct(r['coverage_lower'])}, {pct(r['coverage_upper'])}]"
md=[];body=[]
def heading(text,n=2):md.extend(['#'*n+' '+text,'']);body.append(f'<h{n}>{html.escape(text)}</h{n}>')
def para(text):md.extend([text,'']);body.append('<p>'+html.escape(text)+'</p>')
def link(text,path):md.extend([f'[{text}]({path})','']);body.append(f'<p><a href="{html.escape(path)}">{html.escape(text)}</a></p>')
def table(rows,cols):
    md.extend(['| '+' | '.join(cols.values())+' |','| '+' | '.join(['---']*len(cols))+' |'])
    body.append('<div class="table"><table><thead><tr>'+''.join('<th>'+html.escape(h)+'</th>' for h in cols.values())+'</tr></thead><tbody>')
    for r in rows:
        vals=[('AUMCF' if k=='type' and r.get(k)=='AUC' else str(r.get(k,''))) for k in cols]
        md.append('| '+' | '.join(vals)+' |');body.append('<tr>'+''.join('<td>'+html.escape(v)+'</td>' for v in vals)+'</tr>')
    md.append('');body.append('</tbody></table></div>')
complete=a['records']==600000 and a['result_files']==1500
heading('High-frailty undercoverage: sample-size investigation',1)
para(('Completed targeted follow-up. ' if complete else 'Incomplete follow-up; consult actual denominators. ')+
     f"The analysis contains {a['distinct_datasets']:,} distinct datasets and {a['records']:,} marginal/coefficient records. "
     'The fixed design adds 17,000 new datasets and reuses 3,000 original datasets; paired package versions are not counted as separate datasets. '
     'The fixed design uses 1,000 replicates per scenario/sample-size cell at total N=100, 300, 600, 1200, and 2400, for horizons 2 and 3.5 and both estimands. '
     'The inherited cutoff is November 8, 2026, 8:00 a.m. PST (16:00 UTC).')
para('N3 has a prognostic covariate in both recurrence and death rates, with no treatment effect. B3 has a recurrent-event treatment rate ratio of 0.75 and covariate rate ratio 1.5, with covariate-independent death. '
     'Both use shared mean-one gamma frailty with variance 3 and independent exponential random censoring of rate 0.25. '
     'Both pre-change and exact-derivative implementations were evaluated on identical censored records. The complete-follow-up controls remove random censoring and use independent datasets.')
heading('Does undercoverage diminish with N?')
change_all=read('tables/coverage_change_100_to_2400.csv')
target_changes=[r for r in change_all if r['implementation']=='updated' and r['stage']=='censored' and r['method']=='regression' and r['term'] in ('(Intercept)','Z')]
if target_changes:
    improved=sum(float(r['coverage_change'])>0 for r in target_changes)
    positive_mc=sum(float(r['change_lower'])>0 for r in target_changes)
    para(f"From N=100 to N=2400, estimated coverage increased in {improved} of {len(target_changes)} targeted intercept/covariate cells; "
         f"{positive_mc} cellwise Monte Carlo intervals for the change excluded zero in the direction of improvement. "
         f"The observed endpoint changes ranged from {100*min(float(r['coverage_change']) for r in target_changes):+.2f} to "
         f"{100*max(float(r['coverage_change']) for r in target_changes):+.2f} percentage points. "
         'These endpoint comparisons summarize the evidence without imposing monotonicity at intermediate sample sizes or making a simultaneous-inference claim.')
    big=[r for r in s if r['implementation']=='updated' and r['stage']=='censored' and r['method']=='regression' and r['term'] in ('(Intercept)','Z') and r['n']=='2400']
    if big:
        para(f"At N=2400, coverage in these cells ranged from {pct(min(float(r['coverage']) for r in big))} to "
             f"{pct(max(float(r['coverage']) for r in big))}. "
             f"In {sum(float(r['coverage_upper'])<.95 for r in big)} cells the upper end of the cellwise 95% Monte Carlo interval remained below 95%. "
             'An interval including 95% is not proof of exact nominal coverage, and larger samples do not guarantee satisfactory finite-sample behavior for every coefficient.')
    para('The simulations support diminishing undercoverage in these selected high-frailty settings. Improvement is clearest for the originally undercovered reference-arm intercepts and B3 covariate slopes; N3 covariate coverage was already closer to nominal. '
         'The evidence supports a finite-sample convergence pattern, not a proof of the asymptotic limit or a universal sample-size threshold.')
para('The following tables retain the coefficients with the clearest original undercoverage. They show coverage and 95% Wilson Monte Carlo intervals, rather than treating an individual increase or an interval containing 95% as proof of asymptotic correctness. '
     'All four regression coefficients, marginal estimators, both horizons, and both implementations are retained in the linked tables and figures.')
for tau in ('2','3.5'):
    heading('Updated censored regression, horizon '+tau,3)
    rows=[]
    for sc in ('N3','B3'):
        for tp in ('MCF','AUC'):
            for term in ('(Intercept)','Z'):
                row={'scenario':sc,'type':tp,'term':term}
                for n in ('100','300','600','1200','2400'):
                    found=select(implementation='updated',stage='censored',scenario=sc,n=n,tau=tau,type=tp,method='regression',term=term)
                    row[n]=cint(found[0]) if found else 'Not available'
                rows.append(row)
    table(rows,{'scenario':'Scenario','type':'Estimand','term':'Coefficient','100':'N=100','300':'N=300','600':'N=600','1200':'N=1200','2400':'N=2400'})
changes=change_all
chosen=[r for r in changes if r['implementation']=='updated' and r['stage']=='censored' and r['method']=='regression' and r['term'] in ('(Intercept)','Z')]
for r in chosen:
    r['change']=f"{100*float(r['coverage_change']):+.2f} pp"
    r['interval']=f"[{100*float(r['change_lower']):+.2f}, {100*float(r['change_upper']):+.2f}] pp"
table(chosen,{'scenario':'Scenario','type':'Estimand','tau':'Horizon','term':'Coefficient','change':'N=2400 minus N=100','interval':'95% Monte Carlo interval'})
para('The change intervals use independent-replicate Monte Carlo SEs across sample sizes. They are descriptive cellwise intervals without multiplicity adjustment. '
     'The B3 N=100 and N=300 estimates combine the original 500 replicates with 500 new replicates; the original-versus-new table below separates this top-up from the sample-size comparison. '
     'Adjacent sample-size results need not be monotone because coverage is estimated with finite Monte Carlo precision.')
link('All coverage, tail, bias, SE, and score-concentration summaries','tables/summary.csv')
heading('Marginal estimators and null treatment contrasts',3)
rows=[]
for sc in ('N3','B3'):
    for tp in ('MCF','AUC'):
        row={'scenario':sc,'type':tp}
        for n in ('100','300','600','1200','2400'):
            found=select(implementation='updated',stage='censored',scenario=sc,n=n,tau='3.5',type=tp,method='marginal',term='marginal')
            row[n]=cint(found[0]) if found else 'Not available'
        rows.append(row)
table(rows,{'scenario':'Scenario','type':'Marginal estimand','100':'N=100','300':'N=300','600':'N=600','1200':'N=1200','2400':'N=2400'})
para('These are marginal 95% interval coverages at horizon 3.5. Marginal estimators do not involve the reference-arm regression parameterization; their small-sample coverage must be assessed separately. Both horizons are retained in the complete summaries.')
rows=[]
for tp in ('MCF','AUC'):
    for term in ('A','A:Z'):
        row={'type':tp,'term':term}
        for n in ('100','300','600','1200','2400'):
            found=select(implementation='updated',stage='censored',scenario='N3',n=n,tau='3.5',type=tp,method='regression',term=term)
            if found:
                r=found[0]
                row[n]=f"{pct(1-float(r['coverage']))} [{pct(1-float(r['coverage_upper']))}, {pct(1-float(r['coverage_lower']))}]"
            else:row[n]='Not available'
        rows.append(row)
table(rows,{'type':'Estimand','term':'N3 null coefficient','100':'N=100','300':'N=300','600':'N=600','1200':'N=1200','2400':'N=2400'})
para('The N3 treatment and interaction targets are exactly zero. This table reports two-sided 5% Wald type I error and its 95% Monte Carlo interval at horizon 3.5, computed as one minus coverage. B3 has nonzero treatment projection coefficients and a generally nonzero additive interaction projection, so its rejection rates are not labeled type I error.')
heading('What explains the small-sample behavior?')
para('A normal-Wald interval depends on the distribution of the studentized error, not only on unbiased point estimation or the average SE scale. '
     'Positive association between estimation error and estimated SE means that negative errors tend to be divided by smaller SEs, while positive errors tend to be divided by larger SEs. '
     'This can produce a heavy negative studentized tail even when unstudentized errors are positively skewed and RMS SE is close to empirical SD. '
     'The diagnostics below assess this explanation; correlations are associations rather than a complete causal decomposition.')
rows=[]
for sc in ('N3','B3'):
    for n in ('100','300','600','1200','2400'):
        for term in ('(Intercept)','Z'):
            found=select(implementation='updated',stage='censored',scenario=sc,n=n,tau='3.5',type='MCF',method='regression',term=term)
            if not found:continue
            row=dict(found[0])
            for k in ('standardized_bias','se_sd_ratio','se_cv','error_SE_correlation','error_skew','studentized_skew','median_max_variance_share'):
                row[k]=fnum(row[k])
            row['wald']=pct(row['coverage']);row['oracle']=pct(row['oracle_constant_SE_coverage'])
            row['tails']=pct(row['left_tail'])+' / '+pct(row['right_tail'])
            rows.append(row)
table(rows,{'scenario':'Scenario','n':'N','term':'Term','wald':'Wald coverage','oracle':'Constant-SD diagnostic',
            'standardized_bias':'Bias / SD','se_sd_ratio':'RMS SE / SD','se_cv':'SE CV','error_SE_correlation':'Error-SE correlation',
            'tails':'Lower / upper tail','median_max_variance_share':'Median largest variance share'})
para('The constant-SD diagnostic replaces replicate-specific SEs by the empirical sampling SD within a cell. It uses simulation truth and a common SD estimated from the same Monte Carlo replicates. '
     'It is neither an implementable interval nor an independently calibrated oracle benchmark; ordinary binomial intervals are deliberately not attached to it. '
     'Error-SE correlation can remain positive as N increases: shrinking relative SE variation, rather than vanishing correlation, is what makes this source of studentization distortion less important.')
target_s=[r for r in s if r['implementation']=='updated' and r['stage']=='censored' and r['method']=='regression' and r['term'] in ('(Intercept)','Z')]
if complete:
    lo=select(implementation='updated',stage='censored',scenario='B3',n='100',tau='3.5',type='MCF',method='regression',term='Z')[0]
    hi=select(implementation='updated',stage='censored',scenario='B3',n='2400',tau='3.5',type='MCF',method='regression',term='Z')[0]
    tail=select(implementation='updated',stage='censored',scenario='B3',n='2400',tau='3.5',type='AUC',method='regression',term='Z')[0]
    para(f"Across the targeted censored regression cells, absolute estimated bias was at most {fnum(max(abs(float(r['standardized_bias'])) for r in target_s))} sampling SD. "
         f"For the B3 MCF covariate slope at horizon 3.5, SE CV declined from {fnum(lo['se_cv'])} to {fnum(hi['se_cv'])}, "
         f"while the median largest subject variance share declined from {pct(lo['median_max_variance_share'])} to {pct(hi['median_max_variance_share'])}. "
         'Thus variance contributions remain concentrated even in the largest samples. '
         f"At N=2400, B3 AUMCF slope tail errors were still {pct(tail['left_tail'])} and {pct(tail['right_tail'])}, versus nominal 2.5% each. "
         'Two-sided coverage approaching 95% should not be confused with symmetric or fully calibrated one-sided tails.')
para('The interaction model also matters. It is equivalent to separate arm-specific regressions with intercepts alpha_0 and alpha_1 and slopes gamma_0 and gamma_1: '
     'the reported intercept is alpha_0, the Z coefficient is gamma_0, treatment is alpha_1-alpha_0, and interaction is gamma_1-gamma_0. '
     'The reference-arm coefficients are therefore estimated from an OLS regression with roughly N/2 rows, although censored pseudo-responses depend on the pooled sample. '
     'Under N3, treatment is null and swapping arm labels reverses treatment and interaction estimates while preserving their SEs. Their null studentized distributions are symmetric in law, unlike the reference-arm coefficients. '
     'This explains why substantial asymmetry can be coefficient-specific rather than a failure affecting every Wald contrast equally.')
para('This reparameterization is explanatory, not an interval correction. Transforming an alternative parameterization back to the original reference-arm coefficients reproduces the original estimates and covariance, so centering treatment alone cannot repair coverage for those original targets.')
para('The two high-frailty scenarios have different covariate-tail behavior. In N3 the rate ratio lambda/delta is at most 4, so the conditional MCF is bounded by 4. '
     'In B3 death rate is independent of Z and the conditional MCF is proportional to the floored log-linear recurrent rate. '
     'Large positive Z can therefore create more concentrated outcome and regression-score contributions in B3. The observed variance-share trends and differing coverage curves should be interpreted in that light, not attributed to frailty alone.')
heading('Context: undercoverage is not exclusive to high frailty',3)
f0=read('inputs/zero_frailty_context.csv')
context=[r for r in f0 if r['tau']=='3.5' and r['term'] in ('(Intercept)','Z')]
for row in context:row['coverage_ci']=cint(row)
table(context,{'scenario':'Original scenario','n':'N','type':'Estimand','term':'Coefficient','attempted':'Replicates','coverage_ci':'Coverage [95% MC interval]'})
para('B1 has the same recurrent-event and death rate specifications as B3 but zero shared-frailty variance. These original-study results use 500 replicates per cell and are contextual, not additional follow-up observations. '
     'They show why a blanket explanation in terms of frailty alone would be incomplete: some reference-arm covariate undercoverage was already present without shared frailty. '
     'The targeted larger-N and complete-follow-up comparisons assess the behavior of the selected high-frailty settings directly.')
heading('Complete-follow-up controls')
para('With no random censoring, exact derivative pseudo-values equal observed individual complete-data MCF or AUMCF outcomes and the second-order contribution is zero. '
     'These controls use ordinary OLS with HC3 on independent outcomes. They test whether pseudo-value dependence and censoring are necessary for the coverage pattern, without proposing an alternative interval for censored data. '
     'All population targets remain unchanged. The independently checked public-package identities are reported below.')
rows=[]
for sc in ('N3','B3'):
    for tp in ('MCF','AUC'):
        for term in ('(Intercept)','Z'):
            row={'scenario':sc,'type':tp,'term':term}
            for n in ('100','300','600','1200','2400'):
                found=select(implementation='updated',stage='complete',scenario=sc,n=n,tau='3.5',type=tp,method='regression',term=term)
                row[n]=cint(found[0]) if found else 'Not available'
            rows.append(row)
table(rows,{'scenario':'Scenario','type':'Estimand','term':'Term','100':'N=100','300':'N=300','600':'N=600','1200':'N=1200','2400':'N=2400'})
if complete:
    lo=select(implementation='updated',stage='complete',scenario='B3',n='100',tau='3.5',type='MCF',method='regression',term='Z')[0]
    hi=select(implementation='updated',stage='complete',scenario='B3',n='2400',tau='3.5',type='MCF',method='regression',term='Z')[0]
    para(f"Undercoverage persists for ordinary HC3 regression on independent complete-data outcomes. For the B3 MCF covariate slope at horizon 3.5, coverage increases from {cint(lo)} "
         f"at N=100 to {cint(hi)} at N=2400; the latter cellwise Monte Carlo interval still excludes 95%. "
         'Censoring and pseudo-value dependence are therefore not necessary for this pattern, and even N=2400 does not uniformly eliminate undercoverage. '
         'Differences between controls and censored analyses do not identify an additive causal contribution of censoring, because removing censoring also changes the information available and the sampling distribution.')
else:
    para('The complete-follow-up controls must finish before drawing conclusions about whether undercoverage persists for independent outcomes.')
heading('Original and independent B3 small-sample replication')
topup=read('tables/B3_original_and_topup.csv')
rows=[r for r in topup if r['implementation']=='updated' and r['method']=='regression' and r['term'] in ('(Intercept)','Z') and r['tau']=='3.5']
for r in rows:r['coverage_ci']=cint(r)
table(rows,{'n':'N','type':'Estimand','term':'Coefficient','cohort':'Cohort','attempted':'Replicates','coverage_ci':'Coverage [95% MC interval]'})
para('The scenarios were selected because of their original coverage findings. Reporting original and fresh replicates separately prevents regression to the mean from being mistaken for an effect of increasing N. '
     'The pooled small-sample summaries use all specified replicates; no unfavorable replicates were discarded or replaced.')
fresh_changes=read('tables/B3_fresh_coverage_change_100_to_2400.csv')
fresh_rows=[r for r in fresh_changes if r['implementation']=='updated' and r['method']=='regression' and r['term'] in ('(Intercept)','Z')]
for r in fresh_rows:
    r['change']=f"{100*float(r['coverage_change']):+.2f} pp"
    r['interval']=f"[{100*float(r['change_lower']):+.2f}, {100*float(r['change_upper']):+.2f}] pp"
table(fresh_rows,{'type':'Estimand','tau':'Horizon','term':'Coefficient','n100':'Fresh low-N replicates','n2400':'Large-N replicates','change':'Fresh N=2400 minus fresh N=100','interval':'95% MC interval'})
para('This last comparison uses only the independent new B3 small-sample replicates and the fresh N=2400 replicates. It avoids including the original low-coverage observations that motivated selection of B3, at the cost of wider Monte Carlo uncertainty from 500 rather than 1,000 low-N replicates.')
if fresh_rows:
    positive=sum(float(r['change_lower'])>0 for r in fresh_rows)
    para(f"In this independent replication comparison, coverage changes ranged from {100*min(float(r['coverage_change']) for r in fresh_rows):+.2f} "
         f"to {100*max(float(r['coverage_change']) for r in fresh_rows):+.2f} percentage points; "
         f"{positive} of {len(fresh_rows)} cellwise Monte Carlo intervals for the change excluded zero in the direction of improvement. "
         'This comparison is stronger evidence about the sample-size trend than the selected original observations alone.')
heading('Paired package comparison and validation')
pair=read('tables/paired_implementations.csv')
valid=[abs(float(r['coverage_difference'])) for r in pair if r['method']=='regression' and r['coverage_difference'] not in ('','NA')]
para(f"The maximum absolute paired old/new regression-coverage difference was {100*max(valid):.2f} percentage points. "
     'Each difference is based on identical censored records, with the original baseline imported for the inherited cases and both packages run on the fresh cases. '
     'The paired table retains discordance counts and Monte Carlo SEs; absence of observed discordance is not proof of exact equality or equivalence.')
link('Paired old/new coverage and estimate comparisons','tables/paired_implementations.csv')
table(read('checks/numerical_validation.csv'),{'check':'Check','value':'Error / discrepancy','tolerance':'Tolerance','passed':'Passed'})
para(f"The combined results contain {a['point_failures']} invalid point-estimate records and {a['inference_failures']} undefined inference records. "
     'Actual attempted and evaluable denominators, all-attempted coverage bounds, and operation conditions are retained in the saved output. '
     'The original study and its package libraries were not modified. No package inference was tuned to the observed results.')
para('Execution note: a validation-only edit to the running R script caused four post-save parsing errors. The complete atomic output files were retained and checked against the planned inputs; '
     'the affected batches were independently replayed from the same saved data using the stable script. These replays do not add Monte Carlo observations. '
     'A numerical comparison of all result fields, estimates, and SEs is retained. Process logs and batch files were subsequently removed with the raw simulation artifacts at the user\'s request.')
link('Post-save batch replay verification','checks/post_save_numeric_replay.csv')
heading('Artifacts and reproducibility')
link('Prespecified follow-up protocol','protocol.md');link('Scripts and reproduction instructions','README.md')
if (RUN/'tables/replicate_results.csv.gz').exists():
    link('Full replicate data','tables/replicate_results.csv.gz')
else:
    para('After verification, generated subject records, replicate-level outputs, cached inherited results, installed package copies, and temporary artifacts were removed at the user\'s request. Final aggregate results, figures, numerical checks, seeds, and source scripts remain. The reported counts describe the completed execution; reproducing replicate-level calculations requires regenerating the simulations.')
link('Sample-size coverage changes and Monte Carlo uncertainty','tables/coverage_change_100_to_2400.csv')
link('Complete-data package/OLS identity checks','checks/complete_data_identities.csv');link('Inherited-result replay check','checks/replay_identity.csv')
link('Combined vector figure atlas','figures/figure_atlas.pdf')
heading('Figures')
for item in read('figures/catalog.csv'):
    heading(item['title'],3);png='figures/'+item['file'];pdf='figures/'+item['pdf']
    md.extend([f"![{item['title']}]({png})",'',f'[Vector PDF]({pdf})',''])
    body.append(f'<figure><a href="{html.escape(pdf)}"><img src="{html.escape(png)}" alt="{html.escape(item["title"])}"></a></figure>')
(RUN/'report.md').write_text('\n'.join(md).rstrip()+'\n')
css='body{font:16px/1.55 system-ui,sans-serif;color:#192b3c;max-width:1500px;margin:auto;padding:32px}h1,h2,h3{line-height:1.2;color:#174a6e}h2{margin-top:2em;border-bottom:1px solid #d9e3eb;padding-bottom:.3em}p{max-width:1150px}a{color:#176699}table{border-collapse:collapse;font-size:13px;width:100%}th,td{padding:8px 10px;text-align:left;border-bottom:1px solid #dce4eb}th{background:#eaf2f8}tbody tr:nth-child(even){background:#f7f9fb}.table{overflow-x:auto}img{width:100%;height:auto}figure{margin:20px 0}'
(RUN/'report.html').write_text('<!doctype html><html lang="en"><head><meta charset="utf-8"><title>High-frailty coverage follow-up</title><style>'+css+'</style></head><body>'+'\n'.join(body)+'</body></html>\n')
print('Wrote high-frailty follow-up report')
