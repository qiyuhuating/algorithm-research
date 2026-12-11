"""Regenerate controlled packs from pinned public file histories, then benchmark."""
import argparse
import base64
import hashlib
import json
import pathlib
import subprocess
import tempfile
from pack_prefix import measure

def run(args, **kwargs):
    return subprocess.check_output(args, timeout=60, **kwargs)

def reproduce(record, temp_root, gh):
    with tempfile.TemporaryDirectory(prefix="pack-public-history-", dir=temp_root) as td:
        root=pathlib.Path(td)
        for entry in record["sources"]:
            upstream,file=entry["repo"],entry["path"]
            target=root/upstream.replace("/","-")
            target.mkdir()
            run(["git","init","--bare","--object-format=sha1",str(target)],stderr=subprocess.DEVNULL)
            seen=set()
            for obj in entry["objects"]:
                response=json.loads(run([gh,"api","repos/"+upstream+"/contents/"+file+"?ref="+obj["commit"]]))
                data=base64.b64decode(response["content"])
                oid=hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
                assert oid==obj["blob"]==response["sha"] and len(data)==obj["size"]
                assert run(["git","-C",str(target),"hash-object","-w","--stdin"],input=data).decode().strip()==oid
                seen.add(oid)
            packid=run(["git","-C",str(target),"pack-objects","--window=50","--depth=50","--threads=1","--compression=6",str(target/"sample")],input=("\n".join(sorted(seen))+"\n").encode()).decode().strip()
            result=measure(target/("sample-"+packid+".pack"))
            assert result["blobs"]==len(seen)
            result["expected_pack_sha256"]=entry["pack_sha256"]
            result["same_pack"]=result["pack_sha256"]==entry["pack_sha256"]
            result["repo"]=upstream
            print(json.dumps(result),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--record",type=pathlib.Path,default=pathlib.Path(__file__).with_name("pack_public_history_results.json"))
    p.add_argument("--temp-root",type=pathlib.Path,required=True)
    p.add_argument("--gh",default="gh")
    args=p.parse_args()
    reproduce(json.loads(args.record.read_text()),args.temp_root,args.gh)
