"""Compare fixed MISP scores with locally reapplied published binary rules.

Primary family: eight two-sided Wilcoxon/Mann-Whitney comparisons across
two cohorts, two classifiers and two fixed scores. No score or cutoff fitting.
TCGA ESTIMATE-adjusted partial rank correlations are a separate 4-test family.
"""
from pathlib import Path
import json, hashlib, sys
import numpy as np
import pandas as pd
from scipy import stats

R = Path(__file__).resolve().parents[1]
O = R / 'Analysis/Published_Immune_Classification'
D = R.parent / 'MISP_Code/data'

def bh(values):
    values = np.asarray(values, float)
    order = np.argsort(values)
    ranked = values[order] * len(values) / np.arange(1,len(values)+1)
    output = np.empty(len(values))
    output[order] = np.minimum(1,np.minimum.accumulate(ranked[::-1])[::-1])
    return output

def flag(series):
    result = series.astype(str).str.upper().map({'TRUE':True,'FALSE':False})
    assert result.notna().all()
    return result.astype(bool)

rows, partial, sensitivity, crosstabs, concordance, audit = [], [], [], [], [], []
for cohort, n in [('TCGA',371),('GEO',205)]:
    scorepath = D / ('TCGA_scores_covariates.tsv.gz' if cohort=='TCGA' else 'GEO_scores.tsv.gz')
    scores = pd.read_csv(scorepath,sep='\t')
    if cohort=='GEO':
        scores = scores.rename(columns={'GSE63898_GSM':'sample_id','patient_id_normalized':'patient_id',
            'MISP_GEO_methylation_suppression_score':'MISP_methylation_score',
            'MISP_GEO_RNA_suppression_score':'MISP_RNA_suppression_score'})
    scores = scores.set_index('sample_id')
    assert scores.index.is_unique and len(scores)==n and scores.patient_id.nunique()==n
    paths = {
        'Sia2017_NTP112':O/f'{cohort}_Sia2017_NTP_112_published_feature_rows.tsv',
        'Sia2017_NTP110_sensitivity':O/f'{cohort}_Sia2017_NTP_110_unique_published_symbols.tsv',
        'Montironi2023_20gene':O/f'{cohort}_Montironi2023_ssGSEA_20gene.tsv'}
    loaded = {name:pd.read_csv(path,sep='\t').set_index('sample_id') for name,path in paths.items()}
    for x in loaded.values():
        assert x.index.is_unique and len(x)==n and set(x.index)==set(scores.index)
    groups = {
        'Sia2017_NTP112':flag(loaded['Sia2017_NTP112'].reindex(scores.index).Immune_positive_legacy),
        'Montironi2023_20gene':flag(loaded['Montironi2023_20gene'].reindex(scores.index).Inflamed_default075),
        'Sia2017_NTP110_sensitivity':flag(loaded['Sia2017_NTP110_sensitivity'].reindex(scores.index).Immune_positive_legacy),
        'Sia2017_NTP112_standardBH_sensitivity':flag(loaded['Sia2017_NTP112'].reindex(scores.index).Immune_positive_BH)}
    ss_aligned = loaded['Montironi2023_20gene'].reindex(scores.index)
    for tag in ['none075','none025','unweighted0','sensitivity025']:
        groups[f'Montironi2023_GP_{tag}_sensitivity'] = flag(ss_aligned[f'Inflamed_{tag}'])
    for classifier, group in groups.items():
        positive = 'Immune-positive' if classifier.startswith('Sia') else 'Inflamed'
        negative = 'Not predicted Immune-positive' if classifier.startswith('Sia') else 'Non-inflamed'
        for score in ['MISP_methylation_score','MISP_RNA_suppression_score']:
            frame = pd.DataFrame({'score':scores[score],'positive':group}).dropna()
            yes, no = frame.loc[frame.positive,'score'],frame.loc[~frame.positive,'score']
            test = stats.mannwhitneyu(yes,no,alternative='two-sided',method='asymptotic',use_continuity=True)
            row = dict(cohort=cohort,classifier=classifier,score=score,positive_label=positive,negative_label=negative,
                n=len(frame),n_positive=len(yes),n_negative=len(no),median_positive=yes.median(),
                q1_positive=yes.quantile(.25),q3_positive=yes.quantile(.75),median_negative=no.median(),
                q1_negative=no.quantile(.25),q3_negative=no.quantile(.75),U_positive=test.statistic,
                rank_biserial_positive_minus_negative=2*test.statistic/(len(yes)*len(no))-1,p_two_sided=test.pvalue)
            if classifier.startswith('Montironi'):
                row['signature_genes_available'] = int(ss_aligned.n_signature_genes.iloc[0])
                row['coverage_scope'] = 'complete_20gene_signature' if cohort=='TCGA' else '19_of_20_partial_coverage_sensitivity'
            else:
                row['signature_genes_available'] = int(loaded['Sia2017_NTP112'].n_matched_unique_symbols.iloc[0])
                row['coverage_scope'] = 'published_NTP_available_feature_intersection'
            (rows if classifier in ['Sia2017_NTP112','Montironi2023_20gene'] else sensitivity).append(row)
            if cohort=='TCGA' and classifier in ['Sia2017_NTP112','Montironi2023_20gene']:
                dat = pd.DataFrame({'score':scores[score],'positive':group.astype(int),
                    'IC':scores.ESTIMATE_ImmuneScore,'Fib':scores.ESTIMATE_StromalScore}).dropna()
                rank = dat.rank(method='average')
                cov = np.column_stack([np.ones(len(rank)),rank[['IC','Fib']].to_numpy()])
                a = rank.score.to_numpy(copy=True); b = rank.positive.to_numpy(copy=True)
                a -= cov@np.linalg.lstsq(cov,a,rcond=None)[0]
                b -= cov@np.linalg.lstsq(cov,b,rcond=None)[0]
                rho = np.corrcoef(a,b)[0,1]; df = len(rank)-np.linalg.matrix_rank(cov)-1
                p = 2*stats.t.sf(abs(rho*np.sqrt(df/(1-rho*rho))),df)
                partial.append(dict(cohort=cohort,classifier=classifier,score=score,n=len(rank),
                    adjustment='rank(ESTIMATE_ImmuneScore)+rank(ESTIMATE_StromalScore)',
                    partial_rank_rho=rho,df=df,p_two_sided=p))
    ntp = loaded['Sia2017_NTP112'].reindex(scores.index)
    ss = loaded['Montironi2023_20gene'].reindex(scores.index)
    for name, series in [
        ('NTP112_legacy_vs_standard_BH',flag(ntp.Immune_positive_BH)),
        ('NTP112_vs_NTP110_unique_symbols',groups['Sia2017_NTP110_sensitivity']),
        ('ssGSEA_rank075_vs_rank0',flag(ss.Inflamed_unweighted0)),
        ('ssGSEA_rank075_vs_rank025',flag(ss.Inflamed_sensitivity025)),
        ('ssGSEA_rank075_vs_none075',flag(ss.Inflamed_none075)),
        ('ssGSEA_rank075_vs_none025',flag(ss.Inflamed_none025))]:
        baseline = groups['Sia2017_NTP112'] if name.startswith('NTP') else groups['Montironi2023_20gene']
        concordance.append(dict(cohort=cohort,comparison=name,n=n,discordant=int((baseline!=series).sum()),
            concordant_fraction=float((baseline==series).mean())))
    for immune in [False,True]:
        for inflamed in [False,True]:
            crosstabs.append(dict(cohort=cohort,NTP_Immune_positive=immune,ssGSEA_Inflamed=inflamed,
                count=int(((groups['Sia2017_NTP112']==immune)&(groups['Montironi2023_20gene']==inflamed)).sum())))
    for name,path in paths.items():
        audit.append(dict(cohort=cohort,classifier=name,input_file=str(path.relative_to(R)),
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),samples=n,unique_patients=scores.patient_id.nunique()))

primary = pd.DataFrame(rows); assert len(primary)==8
primary['q_BH_primary_8tests'] = bh(primary.p_two_sided)
primary.to_csv(O/'MISP_by_published_binary_classes_primary.tsv',sep='\t',index=False)
adjusted = pd.DataFrame(partial); assert len(adjusted)==4
adjusted['q_BH_adjusted_4tests'] = bh(adjusted.p_two_sided)
adjusted.to_csv(O/'TCGA_ESTIMATE_adjusted_class_MISP_partial_rank.tsv',sep='\t',index=False)
extra = pd.DataFrame(sensitivity)
extra['q_BH_within_sensitivity_4tests'] = extra.groupby('classifier').p_two_sided.transform(bh)
extra[extra.classifier.str.startswith('Sia')].to_csv(O/'MISP_by_NTP_classification_sensitivities.tsv',sep='\t',index=False)
extra[extra.classifier.str.startswith('Montironi')].to_csv(O/'MISP_by_ssGSEA_parameter_sensitivities.tsv',sep='\t',index=False)
pd.DataFrame(concordance).to_csv(O/'classification_parameter_concordance.tsv',sep='\t',index=False)
pd.DataFrame(crosstabs).to_csv(O/'published_binary_classifier_crosstabs.tsv',sep='\t',index=False)
pd.DataFrame(audit).to_csv(O/'comparison_input_audit.tsv',sep='\t',index=False)
print(primary[['cohort','classifier','score','n_positive','rank_biserial_positive_minus_negative','p_two_sided','q_BH_primary_8tests']].to_string(index=False))
print(adjusted.to_string(index=False))
print('COMPLETE: 8 primary comparisons and 4 TCGA adjusted sensitivities')
