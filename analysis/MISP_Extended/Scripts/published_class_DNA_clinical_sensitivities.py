"""DNA-based and complete-clinical adjustments for published binary-class comparisons."""
from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd
from scipy import stats
import os
R=Path(__file__).resolve().parents[1];V4=R.parent/'MISP_Code';INPUT=Path(os.environ['MISP_REPRO_INPUTS']);D=INPUT/'MISP_Code/data';L=INPUT/'MISP_Extended/Inputs/Published_Immune_Classification';O=Path(os.environ['MISP_REPRO_OUTPUT'])/'published_classes';O.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(V4));from analysis_core import bh
REPS=2000;SEED=20261115
specification={'planned_before_computation':True,'primary_labels':'Frozen Sia112 Immune-positive legacy FDR<.05 and frozen GenePattern Montironi rank075 upper-tertile labels; no labels fitted against MISP.','GEO_scope':'Montironi19/20 partial-coverage sensitivity; GEO is a source cohort for the Sia classifier, not independent validation.','adjustments':{'TCGA':['DNA_IC_Fib','DNA_IC_Fib_ABSOLUTE','DNA_IC_Fib_ABSOLUTE_age_sex_stage_grade'],'GEO':[]},'coding':'Continuous covariates ranked; sex0/1; stageI–IV and grade1–4 categorical dummy factors; no imputation. Raw and adjusted statistics use identical model-specific patients.','multiplicity':'One BH family over12 TCGA model/framework/fixed-score associations; earlier8 raw Wilcoxon comparisons retain their own family.','intervals':'2000 patient bootstrap replicates reranking continuous variables and scores, conditional on frozen scores/class labels. No classifier or MISP refitting.','effect':'Partial rank correlation between binary class and each fixed MISP score; not causal, not predictive accuracy.','seed':SEED,'repetitions':REPS}
(O/'analysis_specification.json').write_text(json.dumps(specification,indent=2),encoding='utf8')
def boolflag(x):
 out=x.astype(str).str.upper().map({'TRUE':True,'FALSE':False});assert out.notna().all();return out.astype(bool)
def matrix(q,model):
 names=['IC','Fib'];cont=['IC','Fib'];binary=[];cats=[]
 if 'ABSOLUTE' in model:cont+=['ABSOLUTE_purity']
 if 'clinical' in model:cont+=['age_years'];binary=['male'];cats=['stage_numeric','grade_numeric']
 columns=[stats.rankdata(q[c]) for c in cont]+[q[c].to_numpy(float) for c in binary];names=cont+binary
 for c in cats:
  for level in sorted(q[c].unique())[1:]:columns.append(q[c].eq(level).to_numpy(float));names.append(f'{c}_{int(level)}')
 return np.column_stack([np.ones(len(q)),*columns]),names
def calc(q,model,score,qr=False):
 C,names=matrix(q,model);rank=np.linalg.matrix_rank(C);rx=stats.rankdata(q[score]);ry=stats.rankdata(q['positive'])
 if qr:
  # QR on centered/scaled nuisance variables is independent of the least-squares residual implementation.
  C[:,1:]=(C[:,1:]-C[:,1:].mean(0))/C[:,1:].std(0);Q=np.linalg.qr(C,mode='reduced')[0];rx=rx-Q@(Q.T@rx);ry=ry-Q@(Q.T@ry)
 else:rx=rx-C@np.linalg.lstsq(C,rx,rcond=None)[0];ry=ry-C@np.linalg.lstsq(C,ry,rcond=None)[0]
 rho=float(np.corrcoef(rx,ry)[0,1]);df=len(q)-rank-1;p=float(2*stats.t.sf(abs(rho)*np.sqrt(df/max(1e-16,1-rho*rho)),df))
 return rho,p,df,rank,names
rows=[];case_rows=[];input_files=[]
for cohort in ['TCGA']:
 if cohort=='TCGA':
  s=pd.read_csv(D/'TCGA_scores_covariates.tsv.gz',sep='\t').set_index('sample_id');s['grade_numeric']=pd.to_numeric(s.grade.astype(str).str.extract(r'([1-4])',expand=False),errors='coerce')
  models={'DNA_IC_Fib':['IC','Fib'],'DNA_IC_Fib_ABSOLUTE':['IC','Fib','ABSOLUTE_purity'],'DNA_IC_Fib_ABSOLUTE_allclinical':['IC','Fib','ABSOLUTE_purity','age_years','male','stage_numeric','grade_numeric']}
 else:
  raw=pd.read_csv(D/'GEO_scores.tsv.gz',sep='\t');dna=pd.read_csv(D/'GEO_DNA_composition_proxies.tsv',sep='\t')
  s=raw.merge(dna,left_on='patient_id_normalized',right_on='sample_id',validate='one_to_one',how='left',suffixes=('','_DNA'))
  assert len(s)==205 and s[['IC','Fib']].notna().all().all()
  s=s.rename(columns={'GSE63898_GSM':'expression_sample_id','MISP_GEO_methylation_suppression_score':'MISP_methylation_score','MISP_GEO_RNA_suppression_score':'MISP_RNA_suppression_score'}).set_index('expression_sample_id')
  models={'DNA_IC_Fib':['IC','Fib']}
 assert s.index.is_unique
 for classifier,filename,label in [('Sia2017_NTP112',f'{cohort}_Sia2017_NTP_112_published_feature_rows.tsv','Immune_positive_legacy'),('Montironi2023',f'{cohort}_Montironi2023_ssGSEA_20gene.tsv','Inflamed_default075')]:
  path=L/filename;x=pd.read_csv(path,sep='\t').set_index('sample_id');assert set(x.index)==set(s.index)
  positive=boolflag(x.reindex(s.index)[label]);input_files.append({'file':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
  for model,needed in models.items():
   for score in ['MISP_methylation_score','MISP_RNA_suppression_score']:
    q=s[needed+[score]].join(positive.rename('positive')).dropna();C,names=matrix(q,model);assert np.linalg.matrix_rank(C)==C.shape[1]
    rho,p,df,rank,names=calc(q,model,score);rho_check=calc(q,model,score,True)[0];assert abs(rho-rho_check)<1e-11
    raw_r=stats.spearmanr(q[score],q.positive.astype(int));rng=np.random.default_rng(SEED+len(rows));boot=[]
    for _ in range(REPS):
     qb=q.iloc[rng.integers(0,len(q),len(q))]
     if qb.positive.nunique()<2:continue
     val=calc(qb,model,score)[0]
     if np.isfinite(val):boot.append(val)
    assert len(boot)>=1900;lo,hi=np.quantile(boot,[.025,.975])
    rows.append({'cohort':cohort,'classifier':classifier,'model':model,'score':score,'n':len(q),'n_positive':int(q.positive.sum()),'n_negative':int((~q.positive).sum()),'raw_same_case_rho':float(raw_r.statistic),'raw_same_case_p':float(raw_r.pvalue),'partial_rank_rho':rho,'df':df,'covariate_rank':rank-1,'p':p,'CI_lower':lo,'CI_upper':hi,'bootstrap_reps':len(boot),'QR_rho_error':abs(rho-rho_check),'covariates':';'.join(names),'coverage_scope':'GEO19gene_sensitivity' if cohort=='GEO' and classifier.startswith('Montironi') else 'published_available_feature_rule'})
    for sid in q.index:case_rows.append({'cohort':cohort,'classifier':classifier,'model':model,'score':score,'sample_id':sid})
    print(cohort,classifier,model,score,len(q),'rho',round(rho,6),flush=True)
result=pd.DataFrame(rows);assert len(result)==12;result['BH_adjusted_P_12tests']=bh(result.p)
result.to_csv(O/'MISP_published_classes_DNA_ABSOLUTE_fullclinical.tsv',sep='\t',index=False)
pd.DataFrame(case_rows).to_csv(O/'model_patient_registry.tsv.gz',sep='\t',index=False)
(O/'classification_input_manifest.json').write_text(json.dumps(input_files,indent=2),encoding='utf8')
print('COMPLETE12 TCGA adjusted class tests',flush=True)
