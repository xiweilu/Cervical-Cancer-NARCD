import csv
from pathlib import Path
import zstandard as zs
import re
import sys
import struct
from collections import Counter

def blocks(path):
    with path.open("rb") as h:
        header=h.read(20)
        if header[:4]!=b'\x0b\x0e\n\x0c': raise ValueError("Unexpected QS format")
        for j in range(int.from_bytes(header[12:20],"little")):
            yield zs.ZstdDecompressor().decompress(h.read(int.from_bytes(h.read(4),'little')))

def extract(q,output):
    # Strict reader for the unmodified study archive only, not a general QS decoder.
    # Keep metadata in memory, never deserialize executable R objects.
    labels=['Epithelial cells','Fibroblasts','Endothelial cells','Smooth muscle cells','T/NK cells','Neutrophils','Macrophages','Mast cells','B/Plasma cells']
    tag=b'&levels\xa9'+b''.join(bytes([32+len(k)])+k.encode() for k in labels)
    n=48046
    tail=b''
    for piece in blocks(q):
        tail=(tail+piece)[-6*524288:]
        j=tail.find(tag)
        if j<4*n+3 or b')cell_type)row.names' not in tail[j:]: continue
        offset=tail.index(b')cell_type)row.names',j)+len(b')cell_type)row.names')
        if len(tail)<offset+3+n*22:continue
        codes=tail[j-4*n:j]
        assert tail[j-4*n-3:j-4*n]==b'\x0a'+struct.pack('<H',n)
        assert codes[n:]==bytes(3*n)
        assert tail[offset:offset+3]==b'\x12'+struct.pack('<H',n)
        ids=re.findall(rb'5([NT][1-4]_[ACGT]{16}-1)',tail[offset+3:offset+3+n*22])
        assert len(set(ids))==len(ids)==n
        codes=codes[:n]
        assert min(codes)==1 and max(codes)==9
        rows=[(key.decode(),labels[code-1]) for key,code in zip(ids,codes)]
        assert [sum(key.startswith(s+'_') and k=='Fibroblasts' for key,k in rows) for s in ['N1','N2','N3','T1','T2','T3','T4']]==[3582,2752,868,135,1011,175,462]
        with output.open('w',newline='') as h:
            w=csv.writer(h);w.writerow(['cell','cell_type']);w.writerows(rows)
        print(Counter(k for key,k in rows))
        return
    raise ValueError("Metadata not found. Use the R exporter with the matching annotated object.")

if __name__=='__main__':
    extract(Path(sys.argv[1]),Path(sys.argv[2]))
