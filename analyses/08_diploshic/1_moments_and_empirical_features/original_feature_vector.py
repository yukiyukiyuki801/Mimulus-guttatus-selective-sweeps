import numpy as np

def vector(pp,g,mask):
    import allel
    import diploshic.fvTools as fv
    names=['pi','thetaW','tajD','distVar','distSkew','distKurt','nDiplos','diplo_H1','diplo_H12','diplo_H2/H1','diplo_ZnS','diplo_Omega']
    sv={n:[[]] for n in names};ga=allel.GenotypeArray(g);ac=np.asarray(ga.count_alleles());pos=allel.SortedIndex(pp+1)
    for j in range(11):
        a=j*50000+1;b=(j+1)*50000;ii=np.flatnonzero((pp>=a-1)&(pp<b))
        if len(ii):
            sub=ga.subset(sel0=ii);dosage=sub.to_n_alt()
            for name in names:
                if name=='diplo_ZnS':
                    matrix=fv.fast_r2_matrix_diploid(dosage);n=len(matrix)
                    sv['diplo_ZnS'][0].append(float(matrix.sum()/(n*(n-1))) if n>1 else 0.)
                    sv['diplo_Omega'][0].append(float(fv.numba_omega(matrix)) if n>1 else 0.)
                else:fv.calcAndAppendStatValDiplo(ac,pos,name,a,b,sv,0,j,sub,mask,genosNAlt=dosage)
        else:
            for name in names:fv.appendStatValsForMonomorphic(name,sv,0,j)
    return np.asarray([fv.normalizeFeatureVec(sv[n][0]) for n in names]).reshape(132)
