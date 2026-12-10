import collections
import subprocess
import sys

def git(repo,*args):
    return subprocess.check_output(["git","-C",repo,*args])

def extract(repo,rev,limit):
    revs=git(repo,"rev-list","--first-parent",f"--max-count={limit}",rev).decode().splitlines()[::-1]
    if len(revs)<2:
        raise ValueError("at least two revisions required")
    ev=collections.defaultdict(list)
    for i in range(1,len(revs)):
        rows=git(repo,"diff-tree","--no-commit-id","-r","--raw","--no-renames","--no-abbrev","-z",revs[i-1],revs[i]).split(b"\0")
        assert len(rows)%2==1
        for meta,path in zip(rows[:-1:2],rows[1:-1:2]):
            oldmode,newmode,old,new,status=meta[1:].split()
            old_blob=oldmode.startswith((b"100",b"120"))
            new_blob=newmode.startswith((b"100",b"120"))
            if old==new and old_blob==new_blob:
                continue
            if old_blob: ev[path,old].append(i)
            if new_blob: ev[path,new].append(i)
    print(len(revs),len(ev))
    for f in ev.values(): print(len(f),*f)
    print("first="+revs[0]+" last="+revs[-1],file=sys.stderr)

if __name__=="__main__":
    if len(sys.argv)!=4: raise SystemExit("usage: extract_diff.py REPO REV LIMIT")
    extract(sys.argv[1],sys.argv[2],int(sys.argv[3]))
