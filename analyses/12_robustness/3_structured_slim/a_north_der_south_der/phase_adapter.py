from pathlib import Path
import os,json,hashlib,subprocess,numpy as np
from cyvcf2 import VCF
BASE=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4')
def write(p,v): p.write_text(json.dumps(v,indent=2))
def phase(g, pos, out, seed):
    """Erase supplied phase, standardize diploid missingness, infer with Beagle."""
    d = g.reshape(len(g), -1, 2).copy()
    missing = (d < 0).any(2)
    d[missing] = -1
    called = ~missing
    dos = d.sum(2)
    codes = np.where(missing, 3, dos)
    gt = np.array(['0/0', '0/1', '1/1', './.'])
    inp = out / 'input.vcf'
    prefix = out / 'phase'
    with inp.open('w') as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=550000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Unphased diploid genotype">\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(('s' + str(i) for i in range(d.shape[1]))) + '\n')
        for p, c in zip(pos, codes):
            f.write(f'1\t{int(p) + 1}\t.\tA\tC\t.\tPASS\t.\tGT\t' + '\t'.join(gt[c]) + '\n')
    java = os.environ.get('JAVA_BINARY', 'java')
    jar = BASE / 'argscape_test_chr1/tools/beagle.29Oct24.c8e.jar'
    threads = int(os.environ.get('SLURM_CPUS_PER_TASK', '4'))
    command = [java, '-Xmx3g', '-jar', str(jar), 'gt=' + str(inp), 'out=' + str(prefix), 'nthreads=' + str(threads), 'impute=true', 'seed=' + str(seed)]
    with (out / 'beagle.stdout.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    v = VCF(str(prefix) + '.vcf.gz')
    pp = []
    gg = []
    for s in v:
        h = np.asarray(s.genotypes, np.int16)
        assert h.shape == (d.shape[1], 3) and (h[:, :2] >= 0).all() and (h[:, :2] <= 1).all() and h[:, 2].all()
        pp.append(s.POS - 1)
        gg.append(h[:, :2].reshape(-1))
    v.close()
    pp = np.asarray(pp, np.int32)
    gg = np.asarray(gg, np.int8)
    assert np.array_equal(pp, pos)
    mismatch = int(np.sum(gg.reshape(len(g), -1, 2).sum(2)[called] != dos[called]))
    assert mismatch == 0, mismatch
    meta = dict(software='Beagle5.4 beagle.29Oct24.c8e.jar', jar_SHA256=hashlib.sha256(jar.read_bytes()).hexdigest(), seed=seed, n_samples=d.shape[1], SNPs=len(pos), impute=True, phase_erased_before_inference=True, original_called_diploid_genotypes=int(called.sum()), called_genotype_discordance=mismatch, map='Beagle default1cM/Mb; no reference panel; identical local550kb window and sample size in simulation and empirical analysis', synthetic_allele_codes='A/C encode observed REF/ALT dosage only; no reference-haplotype or nucleotide-dependent model is used')
    return (gg, pp, meta)
