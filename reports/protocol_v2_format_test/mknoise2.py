# copies file structure (headers, row names, empty cells) and writes random numbers; never prints or stores a value
import csv,gzip,io,re,struct,sys,tarfile,random,collections
src,dst,kind=sys.argv[1:4]; rnd=random.Random(src)
if kind=='tar':
    import numpy as np; rng=np.random.default_rng(1)
    want={r['sample'] for r in csv.DictReader(open(sys.argv[4])) if r['dataset']=='GSE66407'}
    with tarfile.open(src) as a, tarfile.open(dst,'w') as b:
        for m in a:
            n=re.match(r'GSM\d+',m.name)
            if not n or n[0] not in want: continue
            d=bytearray(gzip.decompress(a.extractfile(m).read()))
            g=struct.unpack_from('>I',d,6)[0]; t=struct.unpack_from('>I',d,g+4)[0]; f=struct.unpack_from('>I',d,t)[0]
            d[f:f+744*744*4]=rng.lognormal(5,1,744*744).astype('>f4').tobytes()
            z=gzip.compress(bytes(d),1); i=tarfile.TarInfo(m.name); i.size=len(z); b.addfile(i,io.BytesIO(z))
    sys.exit()
sep=',' if kind=='csv' else '\t'; odd=collections.Counter(); rows=0; table=kind!='geo'; head=None
with gzip.open(src,'rt',encoding='utf-8',errors='replace') as a, gzip.open(dst,'wt',compresslevel=1) as b:
    for line in a:
        if line.startswith(('!','#')) or not line.strip(): b.write(line); continue
        if head is None: head=line.rstrip('\n').split(sep); b.write(line); continue
        c=line.rstrip('\n').split(sep); rows+=1
        new=[c[0]]
        for x in c[1:]:
            if re.fullmatch(r'"?-?[\d.]+([eE][-+]?\d+)?"?',x): new.append(f'{rnd.uniform(3,13):.3f}' if kind=='geo' else str(int(rnd.lognormvariate(5 if kind=="csv" else 9,1.5))))
            else: odd[x if len(x)<12 else 'text']+=1; new.append(x)
        b.write(sep.join(new)+'\n')
        if rows==1: print(src.split('/')[-1],'columns',len(head),'cells',len(c),'head',head[:3],'row',c[0])
print(src.split('/')[-1],'rows',rows,'cells that are not numbers',dict(odd.most_common(4)))
