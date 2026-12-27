from pathlib import Path
from hashlib import sha256
from runpy import run_path
if not __debug__:raise RuntimeError('Assertions required')
root=Path(__file__).resolve().parent
source=(root.parent/'Paper2_v037.tex').read_text(encoding='utf8')
assert sha256(source.encode('utf8')).hexdigest()=='6cdc65a1a5113512579df4332af1fd67c2e3838f285e7a3f1a8c15965c698670','Unexpected manuscript text'
for name in ['example','bounds','tables','budget']:
    print('---',name)
    run_path(str(root/(name+'.py')))
print('All scripted checks passed')
