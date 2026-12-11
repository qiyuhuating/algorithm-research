import subprocess,json,pathlib,base64,hashlib
from collections import Counter
repo="repos/qiyuhuating/algorithm-research"
def api(path,method="GET",body=None):
 args=["gh.exe","api",path,"--method",method]
 if body is not None:args+=["--input","-"]
 return json.loads(subprocess.check_output(args,input=None if body is None else json.dumps(body).encode(),timeout=45))
# GF(2^16), primitive polynomial x^16+x^12+x^3+x+1.
exp=[0]*131070;log=[-1]*65536;v=1
for i in range(65535):
 assert log[v]==-1
 exp[i]=v;log[v]=i
 v<<=1
 if v&65536:v^=0x1100b
assert v==1
exp[65535:]=exp[:65535]
def mul(a,b):
 return exp[log[a]+log[b]] if a and b else 0
def div(a,b):
 assert b
 return exp[log[a]-log[b]+65535] if a else 0
def syndrome(roots,n):
 s=[0]*n
 for r in roots:
  x=r
  for i in range(n):s[i]^=x;x=mul(x,r)
 return s
def bm(s):
 C=[1];B=[1];L=0;m=1;b=1;ops=0;cost=[0];polys={}
 for n,z in enumerate(s):
  d=z
  for i in range(1,L+1):
   d^=mul(C[i],s[n-i]);ops+=1
  if d:
   T=C.copy();coef=div(d,b);ops+=1
   if len(C)<len(B)+m:C.extend([0]*(len(B)+m-len(C)))
   for i,x in enumerate(B):
    C[i+m]^=mul(coef,x);ops+=1
   if 2*L<=n:
    L=n+1-L;B=T;b=d;m=1
   else:m+=1
  else:m+=1
  if len(C)<L+1:C.extend([0]*(L+1-len(C)))
  assert len(C)==L+1
  cost.append(ops)
  if (n+1)%2==0:polys[(n+1)//2]=tuple(C)
 return tuple(C),cost,polys
def roots_ok(poly,roots):
 if len(poly)!=len(roots)+1:return False
 for x in roots:
  y=0
  for z in poly:y=mul(y,x)^z
  if y:return False
 return True
def schedules(d):
 out={}
 for step in (1,4,16):
  final=((d+step-1)//step)*step
  out["step_"+str(step)]=list(range(step,final+1,step))
 c=1;a=[]
 while c<d:a.append(c);c*=2
 out["doubling"]=a+[c]
 return out
def snapshot(r,rev):
 t=api("repos/"+r+"/git/trees/"+rev+"?recursive=1")
 assert not t["truncated"]
 return {(x["path"],x["sha"]) for x in t["tree"] if x["type"]=="blob"},t["sha"]
results=[];skips=[]
for r in ("bitcoin-core/minisketch","RoaringBitmap/CRoaring","vega/vega-datasets"):
 commits=api("repos/"+r+"/commits?per_page=24")
 # Fixed pairs specified by distances in the returned first-page history; no outcome selection.
 chosen=[(0,1),(0,7),(0,23)]
 trees={}
 for i in {j for p in chosen for j in p}:
  if i<len(commits):
   rev=commits[i]["sha"]
   trees[i]=(rev,*snapshot(r,rev))
 for i,j in chosen:
  if i not in trees or j not in trees:continue
  A,sa,ta=trees[i];B,sb,tb=trees[j];diff=sa^sb;d=len(diff)
  meta={"repo":r,"revisions":[A,B],"trees":[ta,tb],"set_sizes":[len(sa),len(sb)],"difference":d}
  if not 0<d<=512 or len(sa|sb)>65535:
   skips.append(meta);print("skip",json.dumps(meta),flush=True);continue
  # Dense injective dictionary is only for a reproducible algebra experiment, not a real distributed protocol.
  ids={x:k+1 for k,x in enumerate(sorted(sa|sb))}
  roots=sorted(ids[x] for x in diff)
  sched=schedules(d);maxc=max(max(x) for x in sched.values());s=syndrome(roots,2*maxc)
  poly,cost,polys=bm(s)
  assert roots_ok(poly,roots)
  measures={}
  for name,caps in sched.items():
   # Deterministically recomputing the same BM recurrence gives the same prefix costs.
   # Verify both the final restart and the first prefix directly.
   for c in {caps[0],caps[-1]}:
    p,work,_=bm(s[:2*c]);assert p==polys[c] and work[-1]==cost[2*c]
   assert roots_ok(polys[caps[-1]],roots)
   restart=sum(cost[2*c] for c in caps);resume=cost[2*caps[-1]]
   measures[name]={"rounds":len(caps),"final_capacity":caps[-1],"restart_field_ops":restart,"resume_field_ops":resume,"ratio":round(restart/resume,5)}
  meta["schedules"]=measures;results.append(meta);print("result",json.dumps(meta),flush=True)
assert results
record={"results":results,"skipped":skips,"definition":"Real public repository file snapshots at pinned commit and tree hashes. Features (path,blob ID); dense nonzero GF(2^16) IDs assigned to exact union, not a distributed identifier protocol. Difference sizes determine final capacities only for offline screening. Field-op proxy counts multiplication and division equally, not wall time. Restart work is computed by summing deterministic prefix work, with first and last prefixes explicitly independently re-executed; no Minisketch root-finding or protocol verification timing. All final locator polynomials have correct degree and vanish on all exact difference roots."}
note="""# Incremental BCH decoding: research gate

Minisketch lists incremental decoding as an outstanding engineering improvement (https://github.com/bitcoin-core/minisketch). It is not sufficient evidence of a new algorithm: rate-adaptive BCH work already continues Berlekamp-Massey on additional syndromes (https://doi.org/10.1186/1687-6180-2013-166). Rateless IBLTs (SIGCOMM 2024, https://doi.org/10.1145/3651890.3672219) are also a necessary protocol-level competitor.

For deterministic Berlekamp-Massey, a prefix state (locator polynomial, previous polynomial, degree, last discrepancy, shift) suffices to continue the recurrence when extending the same syndrome sequence. If W(c) is work to process 2c syndromes, restart work for a schedule c_i is sum_i W(c_i); resume work is W(c_last). For a quadratic-cost model W(c)=a c^2, doubling gives sum_i W(c_i)/W(c_last)<4/3. Fixed increments of s up to c_last=ms give ratio (m+1)(2m+1)/(6m), asymptotic to m/3. Neither is a universal runtime bound for real BM: early rejection, degree-dependent work, allocation, factorization, and round-trip cost change results.

This screen uses actual public Git tree differences, but retry schedules are constructed and final capacity is chosen from the known difference size for evaluation only. The operation-count proxy excludes all sketch building, root finding, transport, and false-acceptance protection. A failed capacity can be indistinguishable from a different smaller set without additional information. This is an arithmetic screen, not a complete decoder, secure protocol, or state-of-the-art comparison. Do not turn it into a new research direction solely because a deliberately fine retry schedule repeats work.

See incremental_bm_results.json for exact pinned data and measurements. The screening implementation is incremental_bm.py, which requires authenticated gh for public tree reads. No data or third-party source copied to the repository.
"""
# The exact source is provided by the calling script separately, if available.
files={"screening/incremental_bm.py":SOURCE,"screening/incremental_bm_results.json":json.dumps(record,indent=2)+"\n","screening/INCREMENTAL_BM.md":note}
head=api(repo+"/git/ref/heads/main")["object"]["sha"];base=api(repo+"/git/commits/"+head)["tree"]["sha"]
tree=api(repo+"/git/trees","POST",{"base_tree":base,"tree":[{"path":k,"mode":"100644","type":"blob","content":v} for k,v in files.items()]})["sha"]
commit=api(repo+"/git/commits","POST",{"message":"Screen incremental BCH decoding on pinned public Git snapshots","tree":tree,"parents":[head]})["sha"]
api(repo+"/git/refs/heads/main","PATCH",{"sha":commit,"force":False})
assert api(repo+"/git/ref/heads/main")["object"]["sha"]==commit
print("verified_commit",commit,flush=True)
