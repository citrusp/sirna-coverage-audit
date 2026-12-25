from pathlib import Path
import sys,subprocess,hashlib
root=Path(__file__).resolve().parents[1]
for script in ['audit','folds','stress','verify']+(['figures'] if (root/'data/external.csv').exists() else []):
 subprocess.run([sys.executable,'-B',str(root/'code'/(script+'.py'))],check=True)
with (root/'outputs.sha256').open('w') as f:
 for folder in ['results','figures']:
  for path in sorted((root/folder).glob('*')):
   if path.is_file():print(hashlib.sha256(path.read_bytes()).hexdigest(),path.relative_to(root),file=f)
print('COMPLETE')
