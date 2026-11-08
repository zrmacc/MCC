"""Write a readable Markdown/HTML report from complete or cutoff results."""
from pathlib import Path
import csv, datetime, html, json, math

RUN = Path(__file__).resolve().parents[1]
def load(name):
    with (RUN / name).open() as f: return list(csv.DictReader(f))
def number(value, digits=4):
    try:
        x=float(value)
        return f"{x:.{digits}g}" if math.isfinite(x) else "NA"
    except (ValueError,TypeError): return str(value)
def percent(value): return f"{100*float(value):.2f}%"
audit=json.loads((RUN/"checks/completion_audit.json").read_text())
stats=json.loads((RUN/"tables/key_findings.json").read_text())
runner=json.loads((RUN/"runner_status.json").read_text())
manifest=json.loads((RUN/"inputs/manifest.json").read_text())
complete=audit["coefficient_and_marginal_rows"]==800000 and audit["analysis_files"]==480
md=[];body=[]
def heading(text,level=2):
    md.extend(["#"*level+" "+text,""]);body.append(f"<h{level}>{html.escape(text)}</h{level}>")
def paragraph(text):
    md.extend([text,""]);body.append("<p>"+html.escape(text)+"</p>")
def link(label,target):
    md.extend([f"[{label}]({target})",""])
    body.append(f'<p><a href="{html.escape(target)}">{html.escape(label)}</a></p>')
def table(rows,columns):
    headers=list(columns.values())
    md.extend(["| "+" | ".join(headers)+" |","| "+" | ".join(["---"]*len(headers))+" |"])
    body.append("<div class='table'><table><thead><tr>"+"".join(f"<th>{html.escape(h)}</th>" for h in headers)+"</tr></thead><tbody>")
    for row in rows:
        vals=["AUMCF" if k=="type" and row.get(k)=="AUC" else str(row.get(k,"")) for k in columns]
        md.append("| "+" | ".join(vals)+" |")
        body.append("<tr>"+"".join(f"<td>{html.escape(x)}</td>" for x in vals)+"</tr>")
    md.append("");body.append("</tbody></table></div>")
heading("Exact empirical derivative update: simulation results",1)
paragraph(("Completed fixed-budget study. " if complete else "Cutoff or interim study; the fixed budget is incomplete. ")+
          f"The run generated {audit['distinct_datasets']:,} distinct datasets and produced {audit['analysis_files']} of 480 planned analysis batches. "
          f"The tables contain {audit['coefficient_and_marginal_rows']:,} of 800,000 planned marginal/coefficient records.")
paragraph("The administrative cutoff was November 8, 2026, 8:00 a.m. PST (16:00 UTC). "
          f"Summary completion: {audit['finished_utc']} UTC. Total N denotes subjects across both arms. "
          "Every dataset was reused at horizons 2 and 3.5, for MCF and AUMCF, and in both package versions.")
heading("Findings")
paragraph("Rejection and coverage rates below are conditional on evaluable inference. Failure counts, actual denominators, "
          "and all-attempted rejection bounds are retained in the linked tables. Bias summaries also retain valid point estimates from failed inference evaluations.")
paragraph(f"In the updated unweighted primary null study, treatment and interaction rejection rates ranged from "
          f"{percent(stats['primary_null_range'][0])} to {percent(stats['primary_null_range'][1])}. "
          f"Including the two targeted controls, the range was {percent(stats['null_range'][0])} to {percent(stats['null_range'][1])}. "
          f"Across primary null cells, {stats['primary_null_outside_wilson']} of {stats['primary_null_cells']} "
          "cellwise Wilson intervals excluded 5%. These are descriptive multiple-cell comparisons, not a familywise significance assessment.")
paragraph(f"The largest absolute paired change in a null rejection rate was "
          f"{100*stats['max_null_pair_abs']:.2f} percentage points. "
          "The paired table below distinguishes changed rejection decisions from Monte Carlo variation. "
          "Small differences or intervals containing zero do not establish equivalence or rule out modest deterioration.")
paragraph(f"Updated unweighted regression coverage across all four coefficients and scenarios ranged from "
          f"{percent(stats['regression_coverage_range'][0])} to {percent(stats['regression_coverage_range'][1])}. "
          f"The largest absolute bias divided by empirical SD was {stats['max_abs_standardized_bias']:.3f}. "
          "These ranges include the intercept and high-frailty settings, rather than only the treatment coefficient.")
paragraph(f"Paired changes in unweighted coefficient coverage ranged from "
          f"{100*stats['paired_coverage_change_range'][0]:+.2f} to {100*stats['paired_coverage_change_range'][1]:+.2f} percentage points. "
          "The strongest undercoverage occurred in high-frailty intercept and covariate coefficients and was also present in the baseline version. "
          "The updates therefore do not remove the existing normal-Wald calibration limitation.")
paragraph(f"Unweighted marginal point estimates agreed across versions to maximum absolute difference "
          f"{stats['max_unweighted_marginal_change']:.3g}. "
          "Changes in their standard errors therefore reflect the inference updates rather than changes in the estimated marginal functional.")
paragraph("The weighted-AUMCF results and single-event variance control must be assessed against independent truth: "
          "reproducing the previous unweighted pseudo-value offset or cumulative-maximum variance would reproduce known bugs. "
          f"For nonunit-weight AUMCF intercepts, baseline standardized biases ranged from "
          f"{stats['weighted_intercept_baseline_standardized_bias'][0]:.3f} to {stats['weighted_intercept_baseline_standardized_bias'][1]:.3f}; "
          f"the updated range was {stats['weighted_intercept_updated_standardized_bias'][0]:.3f} to "
          f"{stats['weighted_intercept_updated_standardized_bias'][1]:.3f}.")
heading("Null cells with the highest updated rejection rates")
rows=load("tables/report_null_cells.csv")[:12]
for r in rows:
    r['rate_ci']=f"{percent(r['reject_zero'])} [{percent(r['reject_zero_lower'])}, {percent(r['reject_zero_upper'])}]"
table(rows,{"scenario":"Scenario","n":"Total N","tau":"Horizon","type":"Estimand","term":"Term",
            "inference_evaluable":"Evaluable","rate_ci":"Rejection [95% MC interval]"})
link("Complete type I error table, including both versions and weighted analyses","tables/type_I_error.csv")
heading("Largest paired changes in null rejection")
rows=load("tables/report_paired_null_cells.csv")[:10]
for r in rows:
    r['difference_pp']=f"{100*float(r['rejection_difference']):+.2f}"
    r['mcse_pp']=f"{100*float(r['rejection_difference_mcse']):.2f}"
    r['interval_pp']=f"[{100*float(r['rejection_difference_lower']):+.2f}, {100*float(r['rejection_difference_upper']):+.2f}]"
table(rows,{"scenario":"Scenario","n":"N","tau":"Horizon","type":"Estimand","term":"Term",
            "difference_pp":"Updated - baseline (pp)","mcse_pp":"MCSE (pp)","interval_pp":"95% MC interval (pp)",
            "updated_only_reject":"Updated only","baseline_only_reject":"Baseline only"})
paragraph("Paired comparisons use the same generated subjects and event records. Positive rejection differences mean more rejections under the update. "
          "Normal Monte Carlo intervals for paired differences are descriptive; zero discordances yield zero estimated MCSE and do not prove zero population difference.")
heading("Lowest updated coefficient coverage")
rows=load("tables/report_coverage_cells.csv")[:12]
for r in rows:
    r['coverage_ci']=f"{percent(r['coverage'])} [{percent(r['coverage_lower'])}, {percent(r['coverage_upper'])}]"
    r['baseline_coverage']=percent(r['baseline_coverage'])
    r['coverage_change_pp']=f"{100*float(r['coverage_difference']):+.2f}"
    for k in ('se_sd_ratio','z025','z975'):r[k]=number(r[k],3)
table(rows,{"scenario":"Scenario","n":"N","tau":"Horizon","type":"Estimand","term":"Term",
            "coverage_ci":"Updated coverage [95% MC interval]","baseline_coverage":"Baseline coverage",
            "coverage_change_pp":"Change (pp)","se_sd_ratio":"RMS SE / SD","z025":"z 2.5%","z975":"z 97.5%"})
paragraph("High-frailty intercept asymmetry and coverage limitations were also present in earlier validation. "
          "Compare paired versions here before attributing a limitation to the derivative change. "
          "A well-scaled average SE does not by itself ensure symmetric studentized errors or nominal normal-Wald coverage.")
heading("Largest updated standardized biases")
rows=load("tables/report_bias_cells.csv")[:10]
for r in rows:
    for k in ('truth','bias','bias_mcse','standardized_bias'):r[k]=number(r[k],4)
table(rows,{"scenario":"Scenario","n":"N","tau":"Horizon","type":"Estimand","term":"Term",
            "truth":"Population target","bias":"Bias","bias_mcse":"MCSE","standardized_bias":"Bias / SD"})
link("All coefficient and marginal summaries","tables/summary.csv")
link("Weighted AUMCF intercept results","tables/report_weighted_intercept.csv")
heading("Single-event variance control")
rows=load("tables/T2_analytic_variance.csv")
for r in rows:
    for k in ('analytic_estimator_variance','expected_unadjusted_plugin_variance','empirical_variance','mean_estimated_variance'):
        r[k]=number(r[k],5)
table(rows,{"implementation":"Version","tau":"Horizon","type":"Estimand",
            "analytic_estimator_variance":"Analytic sampling variance","empirical_variance":"Empirical variance",
            "mean_estimated_variance":"Mean reported variance","expected_unadjusted_plugin_variance":"Expected unadjusted plug-in variance"})
paragraph("For this complete-data control, the unadjusted mean-squared-IF variance has expectation (N-1)/N times the sampling variance. "
          "That ordinary finite-sample factor is distinct from the old cumulative-maximum adjustment. "
          "The MCF sampling variance decreases from 0.0025 at horizon 2 to 0.00109375 at horizon 3.5 for N=100.")
heading("Validation, failures, and precision")
table(load("checks/numerical_validation.csv"),{"check":"Independent check","value":"Maximum error / bound","tolerance":"Numerical tolerance","passed":"Passed"})
paragraph("Population targets were obtained by quadrature over the specified covariate distribution, including rate floors and event weights, "
          "with shared gamma frailty integrated analytically. Refinement changed integration tolerance and normal-tail truncation from +/-10 to +/-12. "
          "Closed-form normal-moment checks and an explicit tail bound provide independent controls. "
          "Targets for added recurrence at death include the Bernoulli-mark contribution; T2 uses analytic complete-data moments.")
paragraph("A structural audit checked all 12,000 generated datasets (2.3 million subjects): one terminal row per subject, "
          "no recurrence after follow-up, consistent covariates and stream identifiers, correct subject-specific rate floors and frailty multiplication, "
          "the marked recurrent events at death, and exactly one event per subject in T2.")
link("Generated-data audit and distribution diagnostics","checks/generation_summary.csv")
diagnostics=load("tables/diagnostic_summary.csv")
fail={v:sum(int(r['attempted'])-int(r['inference_evaluable']) for r in diagnostics if r['implementation']==v)
      for v in ('updated','baseline')}
paragraph(f"Regression analysis evaluations with incomplete coefficient inference: updated {fail['updated']:,}; baseline {fail['baseline']:,}. "
          "Errors were retained rather than replaced. Bias uses valid point estimates, including separately labeled GenPseudo-plus-lm fallbacks where regression inference failed. "
          "Coverage and SE calibration use their actual inference-evaluable subsets. All-attempted rejection bounds are retained in the summary tables.")
sparse=next(r for r in diagnostics if r['implementation']=='updated' and r['scenario']=='N2' and r['n']=='100' and r['tau']=='3.5' and r['type']=='MCF')
zero=next(r for r in diagnostics if r['implementation']=='updated' and r['scenario']=='T2' and r['tau']=='3.5' and r['type']=='MCF')
zero_count=int(zero['attempted'])-int(zero['inference_evaluable'])
paragraph(f"Specifically, {sparse['risk_zero']} of {sparse['attempted']} N2 datasets at total N=100 had nobody observed through horizon 3.5; "
          "both MCF and AUMCF regression inference failed for those same datasets in both versions. "
          f"An additional {zero_count} T2 MCF regression evaluation(s) at horizon 3.5 had incomplete coefficient inference in each version, "
          "due to a zero estimated SE for the covariate coefficient. Undefined Wald tests were retained as inference failures, not counted as nonrejections. "
          "Marginal calculations remained finite in these datasets; risk-set counts are retained separately.")
link("Fit diagnostics and evaluable counts","tables/diagnostic_summary.csv")
link("Operation-condition summary","tables/condition_summary.csv")
paragraph("At a true 5% rejection probability, MCSE is about 0.69 percentage points for 1,000 evaluable replicates and 0.97 percentage points for 500. "
          "The fixed budget was not enlarged based on observed results. There is no binary statistical pass/fail threshold, no model-family extrapolation, "
          "and no claim that simulations establish the theorem's analytic assumptions.")
heading("Execution and reproducibility")
commands=runner['completed_commands']
analysis_seconds=sum(x.get('seconds',0) for x in commands if x.get('stage')=='analyze')
paragraph(f"Package builds were isolated under libraries/baseline and libraries/updated; source snapshots and SHA-256 hashes are saved. "
          f"The runner used {runner['workers']} workers, with summed analysis-process elapsed time {analysis_seconds/3600:.2f} hours "
          f"and maximum observed child-process RSS {runner['children_peak_rss_bytes']/2**20:.1f} MiB. "
          "This RSS is the maximum for one child, not the sum across concurrent workers. "
          "L'Ecuyer-CMRG streams start from seed 2026110701, with one stored stream per dataset. "
          "The initial timing batches are included in the fixed budget, not additional replicates.")
paragraph("Implementation notes: infinite-interval quadrature initially encountered exponential overflow in extreme normal tails; "
          "finite-tail quadrature with a saved error bound resolved this before simulation generation. "
          "Partial-summary bookkeeping was corrected during development. "
          "The unavailable SVG graphics backend was replaced by PNG and vector PDF export; its default R plot output was relocated into checks, and implicit plot output was disabled. "
          "No subject samples were replaced or resimulated in response to an estimate, p-value, or coverage result.")
link("Frozen final plan","inputs/plan.md")
link("Source manifest","inputs/manifest.json")
link("Reproduction instructions","README.md")
if (RUN/'tables/replicate_results.csv.gz').exists():
    link("Replicate-level estimates and inference","tables/replicate_results.csv.gz")
    link("Paired replicate results","tables/paired_replicates.csv.gz")
else:
    paragraph("After verification, generated subject records, replicate-level outputs, installed package copies, and temporary artifacts were removed at the user's request. Final aggregate results, figures, numerical checks, seeds, and source scripts remain. Reproducing replicate-level analyses requires regenerating the simulations; the saved final results are unchanged.")
link("Population targets and refinement changes","inputs/population_targets.csv")
link("Combined vector figure atlas","figures/figure_atlas.pdf")
heading("Figures")
for item in load("figures/catalog.csv"):
    title=item['title'];png="figures/"+item['file'];pdf="figures/"+item['pdf']
    heading(title,3)
    md.extend([f"![{title}]({png})","",f"[Vector PDF]({pdf})",""])
    body.append(f'<figure><a href="{html.escape(pdf)}"><img src="{html.escape(png)}" alt="{html.escape(title)}"></a></figure>')
(RUN/"report.md").write_text("\n".join(md).rstrip()+"\n")
css="""body{font:16px/1.55 system-ui,sans-serif;color:#192b3c;max-width:1400px;margin:auto;padding:32px}h1,h2,h3{line-height:1.2;color:#174a6e}h2{margin-top:2em;border-bottom:1px solid #d9e3eb;padding-bottom:.3em}p{max-width:1100px}a{color:#176699}table{border-collapse:collapse;font-size:13px;width:100%}th,td{padding:8px 10px;text-align:left;border-bottom:1px solid #dce4eb}th{background:#eaf2f8}tbody tr:nth-child(even){background:#f7f9fb}.table{overflow-x:auto}img{width:100%;height:auto}figure{margin:20px 0} @media print{body{padding:0}h2{page-break-before:auto}figure{page-break-inside:avoid}}"""
(RUN/"report.html").write_text('<!doctype html><html lang="en"><head><meta charset="utf-8"><title>MCC simulation results</title><style>'+css+'</style></head><body>'+"\n".join(body)+'</body></html>\n')
print("Wrote report.md and report.html")
