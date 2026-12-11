import base64
import collections
import csv
import hashlib
import io
import json
import subprocess
import sys

SOURCES = {"flights200k": "4722e02637cf5f38ad9ea5d1f48cae7872dce22d","flights": "769a34f3d0442be8f356651463fe925ad8b3759d",
           "birdstrikes": "1b8b190c9bc02ef7bcbfe5a8a70f61b1616d3f6c"}

def load(name, gh="gh"):
    sha = SOURCES[name]
    obj = json.loads(subprocess.check_output([gh, "api", "repos/vega/vega-datasets/git/blobs/"+sha], timeout=60))
    raw = base64.b64decode(obj["content"])
    if hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()!=sha:
        raise ValueError("data blob mismatch")
    if name=="flights200k":
        rows=json.loads(raw)
        rows.sort(key=lambda x:x["time"])
        return [(x["distance"],x["delay"]) for x in rows]
    if name=="flights":
        rows=json.loads(raw)
        rows.sort(key=lambda x:x["date"])
        return [(x["origin"],x["destination"]) for x in rows]
    rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    rows=[x for x in rows if x["Flight Date"] and x["Airport Name"] and x["Wildlife Species"]]
    rows.sort(key=lambda x:x["Flight Date"])
    return [(x["Airport Name"],x["Wildlife Species"]) for x in rows[:10000]]

def encode(seq,w=256):
    if not 1<=w<len(seq):
        raise ValueError("invalid window")
    h=collections.Counter(seq[:w])
    ids={}
    a=[]
    p=[0]
    def flip(k,t):
        z=(k,t)
        if z not in ids:
            ids[z]=len(ids)
        a.append(ids[z])
    for i in range(1,len(seq)-w+1):
        k,v=seq[i-1],seq[i+w-1]
        if k!=v:
            flip(k,h[k])
            h[k]-=1
            h[v]+=1
            flip(v,h[v])
        p.append(len(a))
    return f"{len(p)} {len(ids)} {len(a)}\n"+" ".join(map(str,p))+"\n"+" ".join(map(str,a))+"\n"

if __name__=="__main__":
    if len(sys.argv) not in (2,3) or sys.argv[1] not in SOURCES:
        raise SystemExit("usage: extract_rolling.py flights|birdstrikes|flights200k [gh executable]")
    print(encode(load(sys.argv[1],sys.argv[2] if len(sys.argv)==3 else "gh")),end="")
