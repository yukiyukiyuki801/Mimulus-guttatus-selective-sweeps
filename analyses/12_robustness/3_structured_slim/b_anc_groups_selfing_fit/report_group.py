import sys,pandas as pd
pd.set_option('display.width',300);pd.set_option('display.max_columns',None)
g=sys.argv[1];S=pd.read_csv('results/model_scores.tsv',sep='\t');S=S[S.group==g]
S['Mx']=S.variant.str.extract(r'_Mx([0-9.]+)_')[0];S['Tx']=S.variant.str.extract(r'_Tx([0-9.]+)_')[0];S['self']=S.variant.str.extract(r'self([0-9.]+)')[0]
f=S[S.role=='fit'].sort_values(['all_pass','joint_score'],ascending=[False,True])
print(f[['Mx','Tx','self','joint_score','demographic_score','G_score','H_score','demographic_pass','G_pass','H_pass','all_pass','G_tail95','H_tail95']].round(3).head(8).to_string(index=False))
C=pd.read_csv('results/fit_comparison_G_and_H.tsv',sep='\t');b=f.iloc[0].variant
print('\nbest',b);print(C[(C.variant==b)].pivot_table(index='metric',columns='role',values='ratio').round(2).T.to_string())
h=S[(S.variant==b)&(S.role=='heldout')];print(h[['joint_score','demographic_pass','G_pass','H_pass','all_pass','G_tail95','H_tail95']].round(3).to_string(index=False))
