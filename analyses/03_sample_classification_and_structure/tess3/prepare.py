"""Decode the exact existing SNP-major PLINK panel, preserving calls/missingness."""
from pathlib import Path
import csv,json,hashlib,os,sys,itertools,importlib.util
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    prefix=B/'fastmixture_shared_snps/guttatus_4fold_ldpruned_667'
    fam=pd.read_csv(str(prefix)+'.fam',sep=r'\s+',header=None,names=['FID','IID','father','mother','sex','phenotype'])
    bim=pd.read_csv(str(prefix)+'.bim',sep=r'\s+',header=None,names=['chrom','SNPID','cM','position1','A1','A2'])
    n=len(fam);L=len(bim);assert n==667 and L==120365
    accepted=pd.read_csv(B/'iqtree_plus_porch/clade_annotation/three_clade_coastal/iqtree_three_clade_coastal_assignments.tsv',sep='\t')
    assert len(accepted)==662 and not accepted.BAM.duplicated().any()
    idx=np.flatnonzero(fam.IID.isin(accepted.BAM));excluded=fam.loc[~fam.IID.isin(accepted.BAM)].copy()
    known=pd.read_csv(B/'pca_shared_snps/remove5_plink_ids.tsv',sep='\t',header=None)
    assert len(idx)==662 and set(excluded.IID)==set(known[1])
    excluded['reason']='Previouslyidentifiedcontaminant;excludedfromcurrentaccepted662/PCA';excluded.to_csv(ROOT/'inputs/excluded_known_contaminants.tsv',sep='\t',index=False)
    meta=fam.iloc[idx].copy().merge(accepted,left_on='IID',right_on='BAM',how='left',validate='one_to_one',sort=False)
    assert meta.IID.tolist()==fam.iloc[idx].IID.tolist();assert meta[['Long','Lat']].notna().all().all()
    meta['original_fam_index0']=idx;meta['tess_row0']=np.arange(len(idx));meta.to_csv(ROOT/'inputs/samples_in_genotype_order.tsv',sep='\t',index=False)
    #PLINK SNP-major:00=A1/A1,01=missing,10=heterozygote,11=A2/A2.
    path=Path(str(prefix)+'.bed');nb=(n+3)//4
    with path.open('rb') as f:assert f.read(3)==b'\x6c\x1b\x01'
    assert path.stat().st_size==3+nb*L
    raw=np.memmap(path,dtype='uint8',mode='r',offset=3,shape=(L,nb));codes=((raw[:,:,None]>>np.array([0,2,4,6],np.uint8))&3).reshape(L,nb*4)[:,:n]
    lookup=np.array([0,9,1,2],np.uint8);dose=lookup[codes[:,idx]] #loci x acceptedindividuals
    missing=(dose==9);allmissing=np.all(missing,axis=1);assert not allmissing.any()
    #Binaryiscolumn-major genotypematrix662rows x120365loci forRreadBin.
    (ROOT/'inputs/genotype_dosage_A2_uint8.column_major.bin').write_bytes(dose.tobytes(order='C'))
    bim.to_csv(ROOT/'inputs/retained_SNPs_in_order.tsv.gz',sep='\t',index=False)
    #Independent VCF audit reconciles allele orientation as well as row order.
    sys.path.insert(0,str(B/'selection_scans/window_stats_25kb_callable30_20261108/software/runtime_vendor'))
    from cyvcf2 import VCF
    v=VCF(str(B/'inputs_4fold_ldpruned/vcfs/guttatus.filtered.4fold.qc.ldpruned.vcf.gz'),samples=meta.IID.tolist(),strict_gt=True)
    assert v.samples==meta.IID.tolist();checks=[];lookupsites={(str(z.chrom),int(z.position1)):i for i,z in enumerate(bim.itertuples(index=False))}
    for rec in v:
        chrom=rec.CHROM;key=(chrom,rec.POS)
        if key not in lookupsites:
            key=(f'Chr_{int(chrom):02d}',rec.POS) if chrom.isdigit() else key
        if key not in lookupsites:continue
        j=lookupsites[key];gt=np.array(rec.genotypes,dtype=np.int16)[:,:2];called=(gt>=0).all(axis=1);alt=rec.ALT
        assert len(alt)==1
        a2=bim.iloc[j].A2
        if a2==alt[0]:expected=gt.sum(axis=1)
        elif a2==rec.REF:expected=2-gt.sum(axis=1)
        else:raise AssertionError(('Alleleframemismatch',key,a2,rec.REF,alt))
        expected[~called]=9;assert np.array_equal(expected,dose[j]),('PLINK/VCFgenotype mismatch',key)
        checks.append(dict(chrom=rec.CHROM,position1=rec.POS,individuals=662,exact_dosage_and_missingness_match=True))
        if len(checks)==50:break
    assert len(checks)==50;v.close()
    #Use actual plottedK3component names:that historicalplot swapsC01/C02
    #after the separate alignment table is written, so do not use its stalecolors.
    old=pd.read_csv(B/'fastmixture_shared_snps_10rep/plots_iqtree_clade_order/fastmixture_best_by_k_plot_data.tsv',sep='\t')
    old=old[old.K=='K=3'];q=old.pivot(index='IID',columns='component',values='ancestry').reindex(meta.IID)
    assert q.shape==(662,3) and np.isfinite(q).all().all();assert np.max(abs(q.sum(axis=1)-1))<2e-4
    q=q.div(q.sum(axis=1),axis=0)
    fast=pd.DataFrame(dict(IID=meta.IID));fast[['C01','C02','C03']]=q.to_numpy();fast.to_csv(ROOT/'inputs/fastmixture_K3_accepted662_current_plot_colors.tsv',sep='\t',index=False)
    palette=dict(C01='#D95F5F',C02='#1F78B4',C03='#E69F00')
    (ROOT/'design/component_palette.json').write_text(json.dumps(palette,indent=2)+'\n')
    inputfiles=[Path(str(prefix)+'.'+e) for e in ['bed','bim','fam']]+[B/'iqtree_plus_porch/clade_annotation/three_clade_coastal/iqtree_three_clade_coastal_assignments.tsv',B/'pca_shared_snps/remove5_plink_ids.tsv',B/'fastmixture_shared_snps_10rep/plots_iqtree_clade_order/fastmixture_best_by_k_plot_data.tsv']
    stats=dict(n_individuals=662,n_SNPs=L,original_fastmixture_n=667,known_contaminants_excluded=5,unique_sampling_coordinates=len(meta[['Long','Lat']].drop_duplicates()),
        genotype_missing_fraction=float(missing.mean()),SNP_all_missing=0,no_new_MAF_LD_or_window_filter=True,
        oldfastmixture='Original667-fit K3s1001Q,subsetandrow-normalizedfromprintedprecision;notrefitted',
        binary_shape='662individualrows x120365loci;column-major,uint8 A2dosage0/1/2;9=missing',
        orientation_and_missingness_checks=checks,source_hashes={str(p):sha(p) for p in inputfiles})
    (ROOT/'inputs/preparation.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(json.dumps({k:v for k,v in stats.items() if k not in ['orientation_and_missingness_checks','source_hashes']}))

if __name__=='__main__':main()
