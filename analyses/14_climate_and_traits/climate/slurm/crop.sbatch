#!/bin/bash
#SBATCH -p day,ycga
#SBATCH -c 8 --mem=16G -t 6:00:00 -J lgm_crop
#SBATCH -o logs/crop_%j.out
# Crop CHELSA v1.2 present (1979-2013) and CHELSA-PMIP3 LGM (CCSM4, MIROC-ESM, MPI-ESM-P) BIO layers + CHELSA-TraCE21k 20 ka glacier
# surface to western North America (lon -170..-100, lat 24..66), averaged to 2.5 arc-min. Values stay in native units (converted later).
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/climate_paleo_20261201/rasters
B=https://os.zhdk.cloud.switch.ch/chelsav1; W="-projwin -170 66 -100 24 -tr 0.0416666667 0.0416666667 -r average -co COMPRESS=DEFLATE"
for v in 01 04 05 06 12 15 17; do
  gdal_translate $W /vsicurl/$B/climatologies/bio/CHELSA_bio10_$v.tif present_bio$v.tif &
  for g in CCSM4 MIROC-ESM MPI-ESM-P; do gdal_translate $W /vsicurl/$B/pmip3/bioclim/CHELSA_PMIP_${g}_BIO_$v.tif lgm_${g}_bio$v.tif & done
  wait
done
gdal_translate -projwin -170 66 -100 24 -tr 0.0416666667 0.0416666667 -r max -co COMPRESS=DEFLATE /vsicurl/$B/chelsa_trace/orog/CHELSA_TraCE21k_glz_-200_V1.0.tif ice_glz_20ka.tif
ls -la; echo done
