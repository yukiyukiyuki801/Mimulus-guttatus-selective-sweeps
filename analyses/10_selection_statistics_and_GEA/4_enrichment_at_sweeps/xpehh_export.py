"""Export phased haplotypes (matched pair-only Beagle phases of the Relate inputs; original called genotypes preserved) per pair
and chromosome as raw uint8 matrices for rehh. Sites: all pair phase sites polymorphic within the pair."""
import json,numpy as np,glob,sys
from pathlib import Path
B=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans')
PAIRS={'north':B/'relate_north_current_windows_20261107','coast':B/'relate_coast_south_extension_20261110/coast','south':B/'relate_coast_south_extension_20261110/south'}
pair,c=sys.argv[1],int(sys.argv[2]);root=PAIRS[pair];chrom=f'Chr_{c:02d}';W=Path('/vast/palmer/scratch/coughlan/ps2327/sweep_enrichment_xpehh_work')
na=len(json.loads((root/'design/contract.json').read_text())['groups']['anc'])
parts=[np.load(f) for f in sorted(glob.glob(str(root/'inputs'/chrom/'block_*.npz')))]
pos=np.concatenate([z['positions'] for z in parts]);h=np.concatenate([z['haplotypes'] for z in parts]).astype(np.uint8)
o=np.argsort(pos,kind='stable');pos,h=pos[o],h[o];k=(h.min(1)!=h.max(1));pos,h=pos[k],h[k]
for name,sl in (('anc',slice(0,2*na)),('der',slice(2*na,h.shape[1]))):
    m=np.ascontiguousarray(h[:,sl].T)   # haplotypes x markers
    m.tofile(W/f'{pair}_{chrom}_{name}.u8');json.dump(dict(nhap=int(m.shape[0]),nmrk=int(m.shape[1])),open(W/f'{pair}_{chrom}_{name}.json','w'))
np.savetxt(W/f'{pair}_{chrom}_pos.txt',pos,fmt='%d')
