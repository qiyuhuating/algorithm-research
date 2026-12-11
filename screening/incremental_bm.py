import json
import pathlib
import subprocess
import sys

GH = sys.argv[2] if len(sys.argv) > 2 else 'gh'
def api(path):
 return json.loads(subprocess.check_output([GH, 'api', path], timeout=45))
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
expected=json.loads(pathlib.Path(sys.argv[1] if len(sys.argv)>1 else pathlib.Path(__file__).with_name("incremental_bm_results.json")).read_text())
results=[];skips=[]
for entry in expected["results"]+expected["skipped"]:
  r=entry["repo"]
  A,B=entry["revisions"]
  sa,ta=snapshot(r,A);sb,tb=snapshot(r,B)
  diff=sa^sb;d=len(diff)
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
assert results==expected["results"], "Reproduction mismatch"
assert skips==expected["skipped"], "Excluded case mismatch"
print("verified",len(results),"nonempty cases",len(skips),"excluded cases")
