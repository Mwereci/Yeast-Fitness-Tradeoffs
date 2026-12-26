"""Run from the official supplement, stopping on the first failed check."""
from pathlib import Path
import hashlib, subprocess, sys
root = Path(__file__).resolve().parent
source = root / 'additional file 3.Rdata'
if not source.exists() or hashlib.sha256(source.read_bytes()).hexdigest() != '24c77814e5131e56a8c73a1dfd5654699d4fd840cb3e49ccb2c63ada3803cd56':
    sys.exit('Missing or different Additional file 3. See README.md.')
for stage in ['extract_all','analyze_all','balanced_lineage','threshold','draw_all','plot','verify']:
    print(stage,flush=True)
    subprocess.run([sys.executable,root/(stage+'.py')],cwd=root,check=True)
