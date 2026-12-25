from pathlib import Path
import json,hashlib,sys,shutil
root=Path(__file__).resolve().parent
w=Path(sys.argv[1])
d=root/'models/readlink';d.mkdir(exist_ok=True)
conf=json.loads((w/'lock.json').read_text())
conf['files']={}
for fn in ('sites.json','z.json'):
    shutil.copyfile(w/fn,d/fn)
    conf['files'][fn]=hashlib.sha256((d/fn).read_bytes()).hexdigest()
(d/'lock.json').write_text(json.dumps(conf,indent=2)+'\n')

