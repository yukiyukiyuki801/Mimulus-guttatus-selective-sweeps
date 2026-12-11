#!/usr/bin/env python
import argparse
import math
from pathlib import Path

import pandas as pd
import shapefile


def parse_args():
    parser = argparse.ArgumentParser(
        description="Make a custom triangular FEEMS grid around sample coordinates."
    )
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--out-shp", required=True)
    parser.add_argument("--spacing", type=float, default=0.5)
    parser.add_argument("--buffer", type=float, default=1.5)
    return parser.parse_args()


def main():
    args = parse_args()
    out_shp = Path(args.out_shp)
    out_shp.parent.mkdir(parents=True, exist_ok=True)

    samples = pd.read_csv(args.samples, header=None, names=["BAM"])
    meta = pd.read_csv(args.metadata)
    meta = meta.loc[meta["BAM"].isin(samples["BAM"])].copy()

    if meta.shape[0] != samples.shape[0]:
        missing = sorted(set(samples["BAM"]) - set(meta["BAM"]))
        raise ValueError(f"{len(missing)} samples missing metadata; first few: {missing[:10]}")

    min_lon = math.floor((meta["Long"].min() - args.buffer) / args.spacing) * args.spacing
    max_lon = math.ceil((meta["Long"].max() + args.buffer) / args.spacing) * args.spacing
    min_lat = math.floor((meta["Lat"].min() - args.buffer) / args.spacing) * args.spacing
    max_lat = math.ceil((meta["Lat"].max() + args.buffer) / args.spacing) * args.spacing

    for ext in [".shp", ".shx", ".dbf", ".prj", ".cpg"]:
        path = out_shp.with_suffix(ext)
        if path.exists():
            path.unlink()

    feature_id = 0
    with shapefile.Writer(str(out_shp)) as sink:
        sink.field("id", "N", decimal=0)
        lon = min_lon
        i = 0
        while lon < max_lon:
            lat = min_lat
            j = 0
            while lat < max_lat:
                x0, x1 = lon, lon + args.spacing
                y0, y1 = lat, lat + args.spacing
                if (i + j) % 2 == 0:
                    tris = [
                        [(x0, y0), (x1, y0), (x1, y1), (x0, y0)],
                        [(x0, y0), (x1, y1), (x0, y1), (x0, y0)],
                    ]
                else:
                    tris = [
                        [(x0, y0), (x1, y0), (x0, y1), (x0, y0)],
                        [(x1, y0), (x1, y1), (x0, y1), (x1, y0)],
                    ]
                for tri in tris:
                    sink.poly([tri])
                    sink.record(feature_id)
                    feature_id += 1
                lat += args.spacing
                j += 1
            lon += args.spacing
            i += 1

    out_shp.with_suffix(".prj").write_text(
        'GEOGCS["WGS 84",DATUM["WGS_1984",'
        'SPHEROID["WGS 84",6378137,298.257223563]],'
        'PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]]\n',
        encoding="ascii",
    )

    print(f"Wrote {feature_id} triangular tiles to {out_shp}")
    print(f"Bounds: lon {min_lon}..{max_lon}, lat {min_lat}..{max_lat}")
    print(f"Spacing: {args.spacing}")


if __name__ == "__main__":
    main()
