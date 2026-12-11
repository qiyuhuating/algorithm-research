import pathlib
import struct
import sys
from pack_pull import read_pack

def encode(path, stream):
    nodes,order,sha,packed=read_pack(path)
    ids={k:i for i,k in enumerate(order)}
    stream.write(struct.pack("<I",len(order)))
    for k in order:
        n=nodes[k]
        stream.write(struct.pack("<IQQI",ids[n.base] if n.base is not None else 0xffffffff,n.size,len(n.data),len(n.ops)))
        stream.write(n.data)
        for a,b,s,cp in n.ops:
            stream.write(struct.pack("<QQB",b-a,s,cp))
    return sha,packed

if __name__=="__main__":
    encode(pathlib.Path(sys.argv[1]),sys.stdout.buffer)
