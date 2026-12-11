#!/usr/bin/env python3
"""Prepare23singleton tips using only the preferred fixed A-D Herodotools map."""
from pathlib import Path
import csv,collections,json,hashlib,math,shutil
BASE=Path(__file__).resolve().parent.parent
OUT=BASE/'herodotools/biogeobears_23tips_AD_single_region_20261027'
SRC=BASE/'herodotools/lineage_enm_current_maxent_min7_no_thin_grid0d5deg'
PREFIX='lineage_enm_current_maxent_min7_no_thin_grid0d5'
def read(p):return list(csv.DictReader(open(p),delimiter='\t'))
def write(rows,p):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def main():
 inp=OUT/'inputs';inp.mkdir(parents=True,exist_ok=True)
 cells=read(SRC/(PREFIX+'_cell_evoregion_assignments.tsv'));assert set(r['evoregion'] for r in cells)==set('ABCD')
 meta_path=BASE/'iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv'
 meta=read(meta_path);occ=read(SRC/'lineage_by_evoregion_occupation_long.tsv')
 enm=set(r['lineage'] for r in occ);assert len(enm)==18
 x0=float(cells[0]['Long']);y0=float(cells[0]['Lat'])
 grid={(round((float(r['Long'])-x0)/.5),round((float(r['Lat'])-y0)/.5)):r for r in cells}
 assignments=[];spatial=[]
 for lin in sorted(set(r['lineage_clade'] for r in meta)):
  z=[r for r in meta if r['lineage_clade']==lin];pops={r['PopCode']:(float(r['Long']),float(r['Lat'])) for r in z}
  if lin in enm:
   o=sorted((r for r in occ if r['lineage']==lin),key=lambda r:-float(r['occupation_fraction']))
   assert float(o[0]['occupation_fraction'])>float(o[1]['occupation_fraction'])
   chosen=o[0]['evoregion'];support=float(o[0]['occupation_fraction']);source='modal_ENM_occupied_grid_cells_in_existing_four_regions'
   count=int(o[0]['n_cells']);denom=int(o[0]['total_cells'])
  else:
   votes=collections.Counter()
   for pop,(lon,lat) in sorted(pops.items()):
    key=(math.floor((lon-x0)/.5+.5),math.floor((lat-y0)/.5+.5));r=grid.get(key)
    assert r is not None,f'No original four-region cell covers {lin}/{pop}; do not extrapolate'
    assert abs(lon-float(r['Long']))<=.250001 and abs(lat-float(r['Lat']))<=.250001
    votes[r['evoregion']]+=1
    spatial.append(dict(lineage=lin,PopCode=pop,Long=lon,Lat=lat,grid_cell=r['grid_cell'],cell_Long=r['Long'],cell_Lat=r['Lat'],region=r['evoregion'],method='containing_original_0d5_degree_cell_no_extrapolation'))
   assert len(votes)==1,f'Multiple observed regions for small lineage {lin}; resolve explicitly'
   chosen=next(iter(votes));support=1.;count=len(pops);denom=len(pops);source='sampled_population_locations_on_same_four_region_map'
  assignments.append(dict(lineage=lin,n_samples=len(z),n_localities=len(pops),coded_region=chosen,assignment_source=source,assigned_units=count,total_units=denom,assigned_fraction=support))
 assert len(assignments)==23 and sum(r['n_samples'] for r in assignments)==662
 assert len(spatial)==11 and set(r['coded_region'] for r in assignments)==set('ABCD')
 write(assignments,inp/'tip_region_assignments_review.tsv');write(spatial,inp/'five_small_lineages_spatial_assignment.tsv')
 with (inp/'tip_ranges.tsv').open('w') as f:
  f.write('\tA\tB\tC\tD\n')
  for r in assignments:f.write(r['lineage']+'\t'+'\t'.join(str(int(a==r['coded_region'])) for a in 'ABCD')+'\n')
 with (inp/'geography.data').open('w') as f:
  f.write('23\t4\t(A B C D)\n')
  for r in assignments:f.write(r['lineage']+'\t'+''.join(str(int(a==r['coded_region'])) for a in 'ABCD')+'\n')
 sources={SRC/(PREFIX+'_cell_evoregion_assignments.tsv'):inp/'region_cells.tsv',SRC/'lineage_by_evoregion_occupation_long.tsv':inp/'original_ENM_region_occupation.tsv',BASE/'herodotools/run_23_lineages/biogeobears_lineage_tree_grafen_ultrametric.tre':inp/'tree.nwk'}
 hashes=[]
 for s,d in sources.items():
  shutil.copy2(s,d);hashes.append(dict(source=str(s.relative_to(BASE)),copy=str(d.relative_to(OUT)),sha256=hashlib.sha256(s.read_bytes()).hexdigest()))
 (inp/'coding_mode.txt').write_text('single_representative_region_per_tip\n')
 (inp/'four_evoregions.txt').write_text('Preferred original four evoregions A-D; no new clustering or area relabeling.\n')
 (inp/'provenance.json').write_text(json.dumps({'source_metadata':str(meta_path.relative_to(BASE)),'source_metadata_sha256':hashlib.sha256(meta_path.read_bytes()).hexdigest(),'copied_sources':hashes,'areas':list('ABCD'),'n_tips':23,'tip_range_size':1,'ancestral_max_range_size':2,'state_count_including_null':11,'source_region_grid_cells':len(cells),'extra_small_lineages':sorted(set(r['lineage'] for r in spatial))},indent=2)+'\n')
 (OUT/'figure_contract.txt').write_text('All23tips; original preferred four A-D evoregions and exact Dark3 palette A#E16A86 B#909800 C#00AD9A D#9183E6. One area per tip:18modal ENM range fractions,5original-map sampled locations; no new regions. Ancestral max2;11states includingnull. Six models x3starts then100BSMs under best model. Relative Grafen depth only. R-only tree+full state pies+modal branch colors+tip area boxes+original0.5degree colored region map. PDF/SVG editabletext PNG300dpi. Source data and renderedQA retained.\n')
 print(json.dumps(assignments,indent=2))
if __name__=='__main__':main()
