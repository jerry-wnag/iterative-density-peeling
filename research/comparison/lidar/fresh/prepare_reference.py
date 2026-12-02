"""Prepare point clouds in the native Sydney Velodyne frame from the authors' archive."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import tarfile
import tempfile
import zipfile

import numpy as np

SOURCE_URL = "https://www.acfr.usyd.edu.au/papers/data/sydney-urban-objects-dataset.tar.gz"
SOURCE_SHA = "8b6adb81d4ca18bb4d03cf78aca7b840e5b0769e4df0187e14b98fff41e3cbf3"
OLD = {0, 3725, 4043}
ROOT = "sydney-urban-objects-dataset"
OBJECT = re.compile(r".*/objects/([^/]+)\.(\d+)\.(\d+)\.bin$")
SCHEMA = np.dtype([("t","<i8"), ("i","u1"), ("laser","u1"),
                   ("x","<f4"), ("y","<f4"), ("z","<f4"),
                   ("azimuth","<f4"), ("range","<f4"), ("pid","<i4")])


def checksum(data):
    return hashlib.sha256(data).hexdigest()


def parse_time(s):
    iso = s[:4] + "-" + s[4:6] + "-" + s[6:8] + "T" + s[9:11] + ":" + s[11:13] + ":" + s[13:]
    return np.datetime64(iso).astype("datetime64[us]").astype(np.int64).item()


def write_csv(path, records):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)


class JoinError(ValueError):
    pass


def join_objects(tar, sid, objects):
    raw_scan = tar.extractfile(f"{ROOT}/scans/scan.{sid}.csv").read()
    members = {f"scans/scan.{sid}.csv":checksum(raw_scan)}
    cols = np.loadtxt(io.BytesIO(raw_scan), delimiter=",", dtype=str)
    xyz = cols[:,1:4].astype(float)
    times = {s:parse_time(s) for s in np.unique(cols[:,0])}
    lookup = defaultdict(list)
    for j,(stamp,intensity,z) in enumerate(zip(cols[:,0], cols[:,4].astype(int), xyz[:,2].astype(np.float32))):
        lookup[times[stamp],int(intensity),float(z)].append(j)
    points, indexes, labels, pids = [], [], [], []
    for label,(name,path) in enumerate(objects):
        raw = tar.extractfile(path).read()
        members[path.removeprefix(ROOT + "/")] = checksum(raw)
        array = np.frombuffer(raw, SCHEMA)
        for row in array:
            candidates = lookup.get((int(row["t"]),int(row["i"]),float(row["z"])), [])
            if not candidates:
                raise JoinError("record_key_missing")
            coord = np.array([row["x"],row["y"],row["z"]],dtype=float)
            dist = np.linalg.norm(xyz[candidates] - coord,axis=1)
            if not np.all(np.isfinite(dist)) or np.sum(dist == np.min(dist)) != 1:
                raise JoinError("non_unique_or_nonfinite_record_join")
            k = int(np.argmin(dist))
            if dist[k] > .03:
                raise JoinError("distance_above_3cm")
            points.append(float(dist[k]))
            indexes.append(candidates[k])
            labels.append(label)
            pids.append(int(row["pid"]))
    if len(set(indexes)) != len(indexes) or len(set(pids)) != len(pids):
        raise JoinError("conflicting_foreground_rows_or_duplicate_point_ids")
    order = np.argsort(indexes,kind="stable")
    index = np.array(indexes,dtype=np.int64)[order]
    y = np.array(labels,dtype=np.int64)[order]
    if len(index)>2048:
        ranks = [checksum(f"idp-sydney-030-v1/{sid}/{r}".encode()) for r in index]
        keep = np.sort(np.argsort(ranks,kind="stable")[:2048])
    else:
        keep = np.arange(len(index))
    categories = np.array([obj[0] for obj in objects])
    buffer = io.BytesIO()
    np.savez_compressed(buffer, X=xyz[index[keep]], y=y[keep], full_scan_row=index[keep],
                        point_id=np.array(pids,dtype=np.int64)[order][keep], objects=categories)
    return (buffer.getvalue(),len(xyz),np.bincount(y,minlength=len(objects)),
            np.bincount(y[keep],minlength=len(objects)),max(points),members)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("official_tar_gz",type=Path)
    parser.add_argument("--output",type=Path,default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    out=args.output
    out.mkdir(exist_ok=True, parents=True)
    if checksum(args.official_tar_gz.read_bytes()) != SOURCE_SHA:
        raise ValueError("Source hash differs from protocol")
    with tempfile.TemporaryFile() as native:
        with gzip.open(args.official_tar_gz,"rb") as src:
            shutil.copyfileobj(src,native)
        native.seek(0)
        with tarfile.open(fileobj=native,mode="r:") as archive:
            scans=defaultdict(dict)
            for member in archive.getmembers():
                match=OBJECT.fullmatch(member.name)
                if match:
                    name=match[1]+"."+match[2]
                    sid=int(match[3])
                    if name in scans[sid] or member.size%SCHEMA.itemsize:
                        raise ValueError("Duplicate object key or invalid binary length")
                    scans[sid][name]=(member.name,member.size//SCHEMA.itemsize)
            history=set().union(*(set(scans[sid]) for sid in OLD))
            used=set()
            audit,manifest,raw_records=[],[],{}
            with zipfile.ZipFile(out/"inputs.zip","w") as pack:
                for sid,items in sorted(scans.items()):
                    names=set(items)
                    counts=[v[1] for v in items.values()]
                    row=dict(scan_id=sid,n_objects=len(names),annotated_points=sum(counts),
                             min_n=min(counts),history_overlap="|".join(sorted(names & history)),
                             selected_overlap="|".join(sorted(names & used)),status="")
                    audit.append(row)
                    if sid in OLD: row["status"]="development_scan"
                    elif names & history: row["status"]="development_instance"
                    elif names & used: row["status"]="prior_blind_instance"
                    elif len(names)<2: row["status"]="single_instance"
                    elif min(counts)<4: row["status"]="unfiltered_instance_below_4"
                    elif len(manifest)>=12: row["status"]="fixed_cap_reached"
                    if row["status"]:
                        continue
                    objects=[(name,items[name][0]) for name in sorted(names)]
                    try:
                        blob,nfull,before,after,err,members=join_objects(archive,sid,objects)
                    except JoinError as exc:
                        row["status"]=str(exc)
                        continue
                    row["status"]="selected"
                    used.update(names)
                    key=f"sydney_ext_{sid:05d}"
                    pack.writestr(key+".npz",blob)
                    raw_records[key]=members
                    manifest.append(dict(case=key,family="sydney_foreground_xyz",fit_seed=20261201,
                                         n=sum(after).item(), scan_id=sid,full_scan_rows=nfull,
                                         foreground_before=sum(before).item(),k_before=len(objects),
                                         k_after=int(np.count_nonzero(after)),
                                         smallest_retained=int(np.min(after[after>0])),
                                         max_join_error_m=err, sha256=checksum(blob),
                                         ordered_objects="|".join(n[0] for n in objects),
                                         counts_before="|".join(map(str,before)),
                                         counts_after="|".join(map(str,after))))
    write_csv(out/"audit.csv",audit)
    if manifest: write_csv(out/"manifest.csv",manifest)
    evidence=dict(dataset="Sydney Urban Objects",archive_url=SOURCE_URL,archive_sha256=SOURCE_SHA,
                  historical_scans=sorted(OLD),historical_instances=sorted(history),
                  official_members_sha256=raw_records)
    (out/"source.json").write_text(json.dumps(evidence,indent=2)+"\n",encoding="utf-8")
    print("selected",len(manifest), [(r["scan_id"],r["n"],r["k_before"],r["k_after"]) for r in manifest])

if __name__=="__main__":
    main()
