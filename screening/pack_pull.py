import argparse
import hashlib
import json
import pathlib
import struct
import subprocess
import time
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass

@dataclass
class Node:
    oid: str
    kind: int
    base: int | None
    data: bytes
    size: int
    ops: list

def varint(data, p):
    x = shift = 0
    while True:
        b = data[p]; p += 1
        x |= (b & 127) << shift
        if not b & 128:
            return x, p
        shift += 7

def read_pack(path):
    raw = path.read_bytes()
    assert raw[:4] == b"PACK" and struct.unpack(">I",raw[4:8])[0] in (2,3)
    assert hashlib.sha1(raw[:-20]).digest() == raw[-20:]
    index = subprocess.check_output(["git","show-index"],input=path.with_suffix(".idx").read_bytes())
    entries = sorted((int(line.split()[0]),line.split()[1].decode()) for line in index.splitlines())
    assert len(entries) == struct.unpack(">I",raw[8:12])[0]
    offsets = {oid:off for off,oid in entries}
    nodes = {}
    for i,(off,oid) in enumerate(entries):
        end = entries[i+1][0] if i+1<len(entries) else len(raw)-20
        p=off; b=raw[p];p+=1; kind=(b>>4)&7; size=b&15;shift=4
        while b&128:
            b=raw[p];p+=1;size|=(b&127)<<shift;shift+=7
        base=None
        if kind==6:
            b=raw[p];p+=1;dist=b&127
            while b&128:
                b=raw[p];p+=1;dist=((dist+1)<<7)|(b&127)
            base=off-dist
        elif kind==7:
            base=offsets[raw[p:p+20].hex()];p+=20
        elif kind not in (1,2,3,4):
            raise ValueError("unknown pack entry type")
        data=zlib.decompress(raw[p:end])
        assert len(data)==size
        ops=[]
        if base is not None:
            base_size,p=varint(data,0);size,p=varint(data,p)
            out=0
            while p<len(data):
                cmd=data[p];p+=1
                if cmd&128:
                    source=length=0
                    for j in range(4):
                        if cmd&(1<<j):
                            source|=data[p]<<(8*j);p+=1
                    for j in range(3):
                        if cmd&(1<<(4+j)):
                            length|=data[p]<<(8*j);p+=1
                    length=length or 65536
                    assert source+length<=base_size
                    ops.append((out,out+length,source,True));out+=length
                else:
                    assert cmd and p+cmd<=len(data)
                    ops.append((out,out+cmd,p,False));p+=cmd;out+=cmd
            assert out==size
        nodes[off]=Node(oid,kind,base,data,size,ops)
    ordered=[];done=set();active=set()
    def visit(k):
        if k in done:return
        assert k not in active;active.add(k)
        node=nodes[k]
        if node.base is not None:
            visit(node.base)
            assert varint(node.data,0)[0]==nodes[node.base].size
            node.kind=nodes[node.base].kind
        ordered.append(k);active.remove(k);done.add(k)
    for k in nodes:visit(k)
    return nodes,[k for k in ordered if nodes[k].kind==3],hashlib.sha256(raw).hexdigest(),len(raw)

def materialize(nodes,order,verify=False):
    refs=Counter(nodes[k].base for k in order if nodes[k].base is not None)
    cache={};counts=[0,0,0];copied=0;live=peak=0
    for k in order:
        n=nodes[k]
        if n.base is None:
            data=n.data
        else:
            base=cache[n.base]
            data=b"".join((base if cp else n.data)[s:s+b-a] for a,b,s,cp in n.ops)
            copied+=len(data)
            refs[n.base]-=1
            if not refs[n.base]:
                live-=len(cache.pop(n.base))
        assert len(data)==n.size
        if verify:
            assert hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()==n.oid
        counts[0]+=len(data);counts[1]+=data.count(b"\n");counts[2]+=data.count(b"\0")
        if refs[k]:
            cache[k]=data;live+=len(data);peak=max(peak,live)
    return counts,{"materialized_delta_bytes":copied,"cached_logical_bytes_peak":peak}

def reverse(nodes,order):
    demands=defaultdict(Counter)
    counts=[0,0,0];fragments=points=scan=peak=live=0
    def bump(k,p,v):
        nonlocal live,peak
        d=demands[k]
        if p not in d:live+=1
        d[p]+=v
        if not d[p]:
            del d[p];live-=1
        peak=max(peak,live)
    for k in reversed(order):
        n=nodes[k]
        if not n.size:
            assert not demands.pop(k,{});continue
        d=demands.pop(k,Counter());live-=len(d)
        d[0]+=1;d[n.size]-=1
        points+=len(d)
        pos=weight=0;j=0
        for end,change in sorted(d.items()):
            assert pos<=end<=n.size
            if end>pos and weight:
                if n.base is None:
                    length=end-pos;scan+=length;fragments+=1
                    counts[0]+=weight*length
                    counts[1]+=weight*n.data.count(b"\n",pos,end)
                    counts[2]+=weight*n.data.count(b"\0",pos,end)
                else:
                    while pos<end:
                        a,b,s,cp=n.ops[j]
                        assert a<=pos<b
                        stop=min(b,end);length=stop-pos;src=s+pos-a
                        fragments+=1
                        if cp:
                            bump(n.base,src,weight);bump(n.base,src+length,-weight)
                        else:
                            scan+=length;counts[0]+=weight*length
                            counts[1]+=weight*n.data.count(b"\n",src,src+length)
                            counts[2]+=weight*n.data.count(b"\0",src,src+length)
                        pos=stop
                        if pos==b:j+=1
            pos=end;weight+=change
            assert weight>=0
        assert pos==n.size and weight==0
    assert not demands and live==0
    return counts,{"literal_and_base_bytes_scanned":scan,"interval_fragments":fragments,"processed_endpoints":points,"pending_unique_endpoints_peak":peak}

def measure(path):
    t=time.perf_counter();nodes,order,sha,packed=read_pack(path);parse=time.perf_counter()-t
    if not order:return None
    a,ma=materialize(nodes,order,True);b,mb=reverse(nodes,order);assert a==b
    times=[[],[]]
    for r in range(5):
        for i in (r%2,1-r%2):
            t=time.perf_counter();v,_=(materialize if i==0 else reverse)(nodes,order)
            times[i].append(time.perf_counter()-t);assert v==a
    return {"pack_sha256":sha,"packed_bytes":packed,"blob_objects":len(order),"delta_blob_objects":sum(nodes[k].base is not None for k in order),"inflated_blob_instruction_and_base_bytes":sum(len(nodes[k].data) for k in order),"copy_commands":sum(cp for k in order for _,_,_,cp in nodes[k].ops),"literal_commands":sum(not cp for k in order for _,_,_,cp in nodes[k].ops),"counts":{"bytes":a[0],"newlines":a[1],"nuls":a[2]},"parse_ms":parse*1000,"materialize_ms":sorted(times[0])[2]*1000,"reverse_ms":sorted(times[1])[2]*1000,**ma,**mb,"all_blob_sha1_verified":True,"equal":True}

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("packs",nargs="+",type=pathlib.Path)
    args=parser.parse_args()
    for p in args.packs:
        row=measure(p)
        if row is not None:print(json.dumps(row),flush=True)
