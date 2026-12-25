"""Extract the archived feature functions and numerical metadata without changing them."""
from pathlib import Path
import os,json,hashlib
import numpy as np
from scipy.sparse import load_npz,save_npz
import textwrap
root=Path(__file__).resolve().parents[1]
front=Path(os.getenv('FRONT',Path.home()/'hapMLST_FrontEval_20261217.QzA04Y'))
db=Path(os.getenv('F3_ARCHIVE','/datapool/bioinfo/lijr/project/20190514_MLST/result2612'))/'02_reference_DB/hapMLST_DB'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
src=front/'expand.py';joint=front/'joint.py';q=root.parent/'eval/quantify.py'
s=src.read_text().split('def shortlist',1)[1].split("if __name__")[0]
j=joint.read_text().split('def build',1)[1].split("if __name__")[0]
e=q.read_text().split('def em(',1)[1].split('def scores(')[0]
code='"""Adapted from the 20261217 expansion and joint caches and pinned B evaluation."""\nimport numpy as np\n'
code+='\ndef expand(N,B,X,Xd,idmap,old,keys,labels):\n'+textwrap.indent('def shortlist'+s,' ')+' return candidate(0)\n'
code+='\ndef joint(N,B,X,index,inputs):\n'+textwrap.indent('def build'+j,' ')+' return build(0)[1]\n\n'
code+='def em('+e
code=code.replace('incl=np.ptp(XX,axis=0)>0','incl=(np.ptp(XX,axis=0)>0)&(N[i]>0)')
compile(code,'b62_math.py','exec')
(root/'b62_math.py').write_text(code)
meta={'sources':{a.name:sha(a) for a in [src,joint,q]},'species':{}}
for sp,code in dict(ecoli='Escherichia_coli_achtman',kpn='Klebsiella_pneumoniae',efae='Enterococcus_faecium',sau='Staphylococcus_aureus').items():
 d=db/code;f=d/'final_matrix.tsv';g=d/'all_ST.pos'
 cols=['_'.join(l.split()[:3]) for l in open(g)]
 labels=json.loads((front/(sp+'.labels')).read_text())
 A=load_npz(front/(sp+'.npz'))
 assert len(set(labels))==len(labels) and len(set(cols))==len(cols)
 with open(f,'rb') as h:
  idx={v:i for i,v in enumerate(h.readline().decode().split()[1:])}
  order=[idx[c] for c in cols];raw=[]
  for i,line in enumerate(h):
   st,v=line.rstrip().split(b'\t',1)
   assert st.decode().replace('_','')==labels[i]
   raw.append((np.frombuffer(v[::2],dtype=np.uint8)-48)[order])
 x=np.vstack(raw);flip=(x.mean(0)>.5)
 x[:,flip]=1-x[:,flip]
 assert np.array_equal(x,A.toarray())
 path=root/'assets'/(sp+'.npz')
 np.savez_compressed(path,labels=np.array(labels),cols=np.array(cols),flip=flip,data=A.data,indices=A.indices,indptr=A.indptr,shape=A.shape)
 meta['species'][sp]=dict(code=code,asset_sha256=sha(path),matrix_sha256=sha(f),pos_sha256=sha(g),n_labels=len(labels),n_positions=len(cols))
 print(sp,x.shape,sha(path))
(root/'assets/index.json').write_text(json.dumps(meta,indent=2)+'\n')


regions={}
for sp,record in meta['species'].items():
 lines=(db/record['code']/'gene_directions.tsv').read_text().splitlines()[1:]
 regions[sp]=[[c,int(a),int(b)] for c,a,b,d in map(str.split,lines)]
 assert len(regions[sp])==7
(root/'assets/regions.json').write_text(json.dumps(regions,indent=2)+'\n')
