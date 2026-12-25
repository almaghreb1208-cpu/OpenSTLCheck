#!/usr/bin/env python3
"""Inspect STL mesh integrity locally, without third-party dependencies."""
from __future__ import annotations
import argparse
import collections
import json
import math
import pathlib
import re
import struct
import sys

def read_stl(path):
    raw = pathlib.Path(path).read_bytes()
    if len(raw) >= 84:
        count = struct.unpack_from("<I", raw, 80)[0]
        if len(raw) == 84 + 50 * count:
            triangles = []
            for off in range(84, len(raw), 50):
                vals = struct.unpack_from("<12fH", raw, off)
                triangles.append(tuple(tuple(vals[i:i+3]) for i in (3, 6, 9)))
            return triangles, "binary"
    # Require distinct complete ASCII facets rather than accidentally joining partial ones.
    try:
        text = raw.decode("ascii")
    except UnicodeDecodeError as e:
        raise ValueError("Invalid binary STL length or non-ASCII text") from e
    facets = re.findall(r"\bfacet\s+normal\s+[^\n\r]+\s+(.*?)\bendfacet\b", text, re.I | re.S)
    if not re.match(r"\s*solid\b", text, re.I) or not re.search(r"\bendsolid\b", text, re.I):
        raise ValueError("Missing ASCII solid/endsolid or invalid binary size")
    if len(facets) != len(re.findall(r"\bfacet\b", text, re.I)):
        raise ValueError("Incomplete ASCII facet")
    tris = []
    for facet in facets:
        if not re.search(r"\bouter\s+loop\b", facet, re.I) or not re.search(r"\bendloop\b", facet, re.I):
            raise ValueError("Malformed ASCII outer loop")
        rows = re.findall(r"\bvertex\s+(\S+)\s+(\S+)\s+(\S+)", facet, re.I)
        if len(rows) != 3:
            raise ValueError("Each facet needs exactly three vertices")
        tris.append(tuple(tuple(map(float, row)) for row in rows))
    if not tris:
        raise ValueError("No triangles")
    return tris, "ascii"

def sub(a, b): return tuple(x-y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def dot(a,b): return sum(x*y for x,y in zip(a,b))

def inspect_mesh(triangles, tolerance=0.0):
    # Exact coordinates by default. Optional grid snapping is deliberately
    # described as quantization, not a guarantee of distance-based welding.
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("Grid size must be finite and nonnegative")
    def key(v): return tuple(round(x/tolerance) for x in v) if tolerance else v
    counts = collections.Counter()
    direction = collections.defaultdict(list)
    faces = collections.Counter()
    degenerate = nonfinite = 0
    volume_terms=[]
    low=[math.inf]*3; high=[-math.inf]*3
    valid=0
    for tri in triangles:
        if not all(math.isfinite(x) for v in tri for x in v):
            nonfinite += 1; continue
        for v in tri:
            for i,x in enumerate(v):
                low[i]=min(low[i],x); high[i]=max(high[i],x)
        a,b,c=tri; ids=tuple(map(key,tri))
        if len(set(ids))<3 or dot(cross(sub(b,a),sub(c,a)),cross(sub(b,a),sub(c,a)))==0:
            degenerate += 1; continue
        valid += 1
        faces[tuple(sorted(ids))]+=1
        volume_terms.append(dot(a,cross(b,c))/6)
        for i,j in ((0,1),(1,2),(2,0)):
            pair=tuple(sorted((ids[i], ids[j])))
            counts[pair]+=1
            direction[pair].append(ids[i]==pair[0])
    boundary=sum(n==1 for n in counts.values())
    nonmanifold=sum(n>2 for n in counts.values())
    winding=sum(len(ds)==2 and ds[0]==ds[1] for ds in direction.values())
    duplicates=sum(n-1 for n in faces.values())
    ok=valid>0 and not any((boundary,nonmanifold,winding,duplicates,degenerate,nonfinite))
    bbox=None if low[0]==math.inf else {"min":low,"max":high,"dimensions":[b-a for a,b in zip(low,high)]}
    signed=math.fsum(volume_terms)
    return {"triangles":len(triangles),"valid_triangles":valid,"nonfinite_triangles":nonfinite,
        "degenerate_triangles":degenerate,"duplicate_triangles":duplicates,"boundary_edges":boundary,
        "nonmanifold_edges":nonmanifold,"inconsistent_winding_edges":winding,
        "bounding_box":bbox,"signed_volume":signed if ok else None,"grid_size":tolerance,
        "basic_integrity_pass":ok,
        "limitations":"No self-intersection, enclosed-shell orientation, wall thickness, manufacturing tolerance, slicer, or physical print verification. STL has no encoded units."}
def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("file",type=pathlib.Path);p.add_argument("--grid",type=float,default=0.0,help="Optional vertex coordinate grid quantization")
    p.add_argument("--json",action="store_true",help="Emit machine-readable JSON")
    args=p.parse_args(argv)
    try:
        mesh,fmt=read_stl(args.file); report={"format":fmt,**inspect_mesh(mesh,args.grid)}
        print(json.dumps(report,indent=2,allow_nan=False) if args.json else "\n".join(f"{k}: {v}" for k,v in report.items()))
        return 0 if report["basic_integrity_pass"] else 1
    except (OSError,ValueError,OverflowError) as e:
        print(f"STL read/inspection error: {e}",file=sys.stderr); return 2
if __name__ == "__main__": raise SystemExit(main())
