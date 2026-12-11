"""Numerical gates for independent-test accounting and the SNP classifier."""
import numpy as np
import pandas as pd
import resource_helpers as H
from analyze import independence,fit_norm,normalize,votes,summarize

def validate(i):
    # Independent reference/heldout seeds are audited before any score is used.
    d=pd.DataFrame(dict(role=['reference','reference','heldout','heldout','heldout'],
        truth=['NEUTRAL','HARD','SOFT','HARD','SOFT'],rep=[0,0,0,1,1],seed=[3,3,3,9,9]))
    z=independence(d);assert z.independent.tolist()==[False,True,False,True,False]
    # Nonzero neutral moments, neighboring frequency bins, singleton native SD,
    # and undefined constant RiHS must stay distinct.
    r=pd.DataFrame({"'1'_freq":[.1,.1,.1,.2], 'iHH1':[1.]*4,'iHH0':[1.]*4,
        'iHHL1':[1.]*4,'iHHL0':[1.]*4,'uiHS':[-1.,0.,1.,2.],
        'uRiHS1':[0.]*4,'uRiHS0':[0.]*4,'uiHSL':[-1.,0.,1.,2.]})
    m=fit_norm(r,200);a=normalize(r,m)
    assert np.allclose(a.iHSL,[-1,0,1,0])
    assert a.RiHS_selected.iloc[:3].isna().all()
    assert not a.typing_available.iloc[:3].any()
    # A query frequency absent from neutral records can still have moving-bin
    # neighbors; it is not incorrectly dropped merely for lacking an exact key.
    q=r.iloc[[0]].copy();q["'1'_freq"]=.105
    assert np.isfinite(normalize(q,m).iHSL.iloc[0])
    # A heldout point centered on a distant class must vote for that class.
    ref=pd.DataFrame(dict(case_id=[str(j) for j in range(900)],truth=np.repeat(['NEUTRAL','HARD','SOFT'],300),
        abs_iHSL=np.repeat([0.,6.,6.],300),RiHS_selected=np.repeat([0.,-5.,5.],300),typing_available=True))
    points=pd.DataFrame(dict(abs_iHSL=[0.,6.,6.],RiHS_selected=[0.,-5.,5.],typing_available=True))
    assert votes(ref,points).prediction.tolist()==['NEUTRAL','HARD','SOFT']
    # Paper-conditional denominators must include a neutral misclassification
    # and an untypable significant sweep. An undetected neutral is correct in
    # operational all-attempted accuracy.
    cases=pd.DataFrame(dict(truth=['HARD','HARD','SOFT','SOFT','NEUTRAL'],
        prediction=['HARD','NEUTRAL','SOFT','UNTYPABLE','HARD'],
        p_iHSL=[1e-6,1e-6,1e-6,1e-6,.5],p_RiHSL=[1e-6,1e-6,1e-6,np.nan,.5],
        iHSL=[5.,5.,5.,5.,0.],abs_iHSL=[5.,5.,5.,5.,0.],RiHSL=[30.,30.,30.,np.nan,0.],
        vote_HARD=[.9,.1,.1,np.nan,.9],vote_SOFT=[.1,.1,.9,np.nan,.1],
        typing_available=[True,True,True,False,True],
        s=.01,onset=500.,f0=.02,sample_selected_frequency=.6))
    tables=summarize(cases)
    summary={x['scope']:x for x in tables['summary']}
    assert summary['iHSL_p01_paper_HS_truth']['n']==4
    assert summary['iHSL_p01_paper_HS_truth']['balanced_accuracy']==.5
    assert summary['iHSL_p01_all_attempted']['accuracy']==.6
    H.write(H.directory('evalfixture',i)/'completion.json',dict(state='complete',
        collision_exclusion=True,native_moment_edge_cases=True,undefined_RiHS_preserved=True,
        nearest200_three_model_classification=True,paper_denominators_include_neutral_errors_and_untypable=True,
        undetected_neutral_counted_correct=True))
