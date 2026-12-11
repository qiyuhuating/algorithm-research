"""Exact per-blob byte rank via a batched prefix-dependency closure."""
from collections import Counter
import argparse
import json
import pathlib
import time
from pack_pull import read_pack

def baseline(nodes, order):
    refs=Counter(nodes[k].base for k in order if nodes[k].base is not None)
    cache={}
    result={}
    for k in order:
        n=nodes[k]
        if n.base is None:
            data=n.data
        else:
            b=cache[n.base]
            data=b"".join((b if cp else n.data)[s:s+end-start] for start,end,s,cp in n.ops)
            refs[n.base]-=1
            if not refs[n.base]:del cache[n.base]
        assert len(data)==n.size
        result[k]=(data.count(b"\n"),data.count(b"\0"))
        if refs[k]:cache[k]=data
    return result

def prefix(nodes,order):
    need={k:{0,nodes[k].size} for k in order}
    depth={};copies=0
    for k in order:
        n=nodes[k]
        depth[k]=0 if n.base is None else depth[n.base]+1
        if n.base is not None:
            base=need[n.base]
            for a,b,s,cp in n.ops:
                if cp:
                    base.add(s);base.add(s+b-a);copies+=1
    # All boundary dependencies are seeded. A partial prefix introduces
    # at most ONE new base endpoint, since its COPY start was seeded.
    for k in reversed(order):
        n=nodes[k]
        if n.base is None:continue
        j=0
        for t in sorted(need[k]):
            if not t or t==n.size:continue
            while n.ops[j][1]<t:j+=1
            a,b,s,cp=n.ops[j]
            if cp and a<t<b:need[n.base].add(s+t-a)
    K=sum(map(len,need.values()))
    h=max(depth.values(),default=0)
    bound=2*len(order)+2*copies*(h+1)
    assert K<=bound,(K,bound)
    ranks={};results={};scanned=0
    refs=Counter(nodes[k].base for k in order if nodes[k].base is not None)
    live=peak=0
    for k in order:
        n=nodes[k];targets=sorted(need.pop(k));out={0:(0,0)};j=1
        x=y=0
        if n.base is None:
            prev=0
            for t in targets[1:]:
                x+=n.data.count(b"\n",prev,t);y+=n.data.count(b"\0",prev,t)
                scanned+=t-prev;out[t]=(x,y);prev=t
        else:
            base=ranks[n.base]
            for a,b,s,cp in n.ops:
                if cp:
                    u,v=base[s]
                    while j<len(targets) and targets[j]<=b:
                        t=targets[j];r,z=base[s+t-a];out[t]=(x+r-u,y+z-v);j+=1
                    r,z=base[s+b-a];x+=r-u;y+=z-v
                else:
                    prev=a
                    while j<len(targets) and targets[j]<=b:
                        t=targets[j];x+=n.data.count(b"\n",s+prev-a,s+t-a);y+=n.data.count(b"\0",s+prev-a,s+t-a)
                        scanned+=t-prev;out[t]=(x,y);j+=1;prev=t
                    x+=n.data.count(b"\n",s+prev-a,s+b-a);y+=n.data.count(b"\0",s+prev-a,s+b-a)
                    scanned+=b-prev
            assert j==len(targets)
            refs[n.base]-=1
            if not refs[n.base]:
                live-=len(ranks.pop(n.base))
        results[k]=out[n.size]
        if refs[k]:
            ranks[k]=out;live+=len(out);peak=max(peak,live)
    assert not ranks and not need and live==0
    return results,{"prefix_endpoints":K,"copy_commands":copies,"depth":h,"endpoint_bound":bound,"literal_base_bytes_scanned":scanned,"peak_cached_rank_pairs":peak}

def measure(path):
    t=time.perf_counter();nodes,order,sha,packed=read_pack(path);parse=(time.perf_counter()-t)*1000
    if not order:return None
    ref=baseline(nodes,order)
    got,stats=prefix(nodes,order);assert got==ref
    times=[[],[]]
    for r in range(7):
        for i in (r%2,1-r%2):
            t=time.perf_counter()
            ans=baseline(nodes,order) if i==0 else prefix(nodes,order)[0]
            times[i].append((time.perf_counter()-t)*1000)
            assert ans==ref
    return {"pack_sha256":sha,"packed_bytes":packed,"blobs":len(order),"expanded_bytes":sum(nodes[k].size for k in order),"parse_ms":parse,"materialize_ms":sorted(times[0])[3],"prefix_ms":sorted(times[1])[3],"all_per_blob_counts_equal":True,**stats}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("packs",nargs="+",type=pathlib.Path)
    for path in p.parse_args().packs:
        result=measure(path)
        if result:print(json.dumps(result),flush=True)
