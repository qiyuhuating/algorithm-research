import subprocess,json,base64,hashlib,pathlib,tempfile,gzip,collections
repo="repos/qiyuhuating/algorithm-research"
def api(path,method="GET",body=None):
 args=["gh","api",path,"--method",method]
 if body is not None:args+=["--input","-"]
 return json.loads(subprocess.check_output(args,input=None if body is None else json.dumps(body).encode(),timeout=90))
def blob(repo,sha):
 obj=api("repos/"+repo+"/git/blobs/"+sha)
 raw=base64.b64decode(obj["content"])
 assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==sha
 return raw
def graph_text(raw):
 e=[]
 for line in raw.splitlines():
  if not line.strip() or line.lstrip().startswith((b"#",b"%")):continue
  parts=line.split()
  if len(parts)!=2:raise ValueError("non-edge line")
  a,b=map(int,parts)
  if a!=b:e.append((a,b))
 return e
def encode(e):
 ids={x:i for i,x in enumerate(sorted({x for a,b in e for x in (a,b)}))}
 return (f"{len(ids)} {len(e)}\n"+"\n".join(f"{ids[a]} {ids[b]}" for a,b in e)+"\n").encode()
def load():
 sha="070071b8f01403bb59a5dce585f1606c62f71581"
 raw=blob("GregoryMorse/dyngraph",sha)
 yield "web-Stanford",graph_text(raw),{"source":"GregoryMorse/dyngraph/cfgs/web-Stanford.txt","blob":sha,"sha256":hashlib.sha256(raw).hexdigest()}
def second():
 # Use a verified public flight dataset as a smaller real-network control.
 sha="769a34f3d0442be8f356651463fe925ad8b3759d"
 raw=blob("vega/vega-datasets",sha)
 rows=json.loads(raw);pairs=[(x["origin"],x["destination"]) for x in rows if x["origin"]!=x["destination"]]
 return "flights10k-route-graph",pairs,{"source":"vega/vega-datasets/data/flights-10k.json","blob":sha,"sha256":hashlib.sha256(raw).hexdigest()}

if __name__=="__main__":
 import sys
 if len(sys.argv)!=2 or sys.argv[1] not in ("flights","stanford"):raise SystemExit("usage: reference_join_reproduce.py flights|stanford")
 name,e,meta=second() if sys.argv[1]=="flights" else next(load())
 sys.stdout.buffer.write(encode(e))
