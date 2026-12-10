import collections
import subprocess
import sys

def git(repo, *args):
    return subprocess.check_output(["git", "-C", repo, *args])

def extract(repo, rev, limit):
    revs = git(repo,"rev-list","--first-parent",f"--max-count={limit}",rev).decode().splitlines()[::-1]
    if len(revs)<2:
        raise ValueError("at least two revisions required")
    events = collections.defaultdict(list)
    prev = None
    for i,r in enumerate(revs):
        cur = set()
        for row in git(repo,"ls-tree","-rz",r).split(b"\0"):
            if not row:
                continue
            meta,path = row.split(b"\t",1)
            mode,kind,oid = meta.split()
            if kind == b"blob":
                cur.add((path,oid))
        if prev is not None:
            for x in cur ^ prev:
                events[x].append(i)
        prev = cur
    print(f"{len(revs)} {len(events)}")
    for f in events.values():
        print(len(f), *f)
    print(f"first={revs[0]} last={revs[-1]}",file=sys.stderr)

if __name__ == "__main__":
    if len(sys.argv)!=4:
        raise SystemExit("usage: extract.py REPO REV LIMIT")
    extract(sys.argv[1],sys.argv[2],int(sys.argv[3]))
