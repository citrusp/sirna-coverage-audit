"""Rebuild only the two frozen evaluation cohorts. Private local outputs."""
from pathlib import Path
import sys,hashlib,shutil,subprocess,json
ROOT=Path(__file__).resolve().parent
C=ROOT/'study'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def run(script,*args):
 subprocess.run([sys.executable,'-Bu',str(C/script),*map(str,args)],check=True)
def fit(inp,out):
 assert __debug__
 sources=json.loads((C/'input_sha256.json').read_text())
 sources={k:v for k,v in sources.items() if k.endswith('.xlsx')}
 sources.update({'cmsirnadb_full_raw.tsv':'dfddf5c7829a036029a59e822dc4faa73cded9c8ec6aafe1a74361c43831722b','sirnamod_siRNAmod_db_parsed_concs.xlsx':'63af86b268a0727ee73405e54c128c51b7d09544a72be440d304578e52dedd1c'})
 assert len(sources)==13
 for name,h in sources.items():
  if sha(inp/name)!=h:raise ValueError('Wrong snapshot: '+name)
 out.mkdir(parents=True,exist_ok=False)
 books=out/'workbooks';books.mkdir()
 for name in sources:
  if name.startswith(('train_', 'valid_', 'test_')):shutil.copyfile(inp/name,books/name)
 shutil.copyfile(C/'metadata/en_files.csv',books/'en_files.csv')
 db=out/'projection.sqlite'
 run('rebuild.py','--cm',inp/'cmsirnadb_full_raw.tsv','--en',inp/'sirnamod_siRNAmod_db_parsed_concs.xlsx','--out',db)
 digest=sha(db)
 run('evaluate_v9.py','--db',db,'--projection-sha',digest,'--en-dir',books,'--disclosure-links',C/'metadata/matched_clauses.tsv','--out-dir',out/'data')
 run('provenance.py',db,books,out/'data')
 run('source_check.py',db,books,out/'data')
 assert sha(db)==digest
 (out/'sources.json').write_text(json.dumps(dict(inputs=sources,projection=digest,code={p.name:sha(p) for p in [Path(__file__),*[C/f for f in ('rebuild.py','evaluate_v9.py','provenance.py','source_check.py')]]}),indent=2))
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Keep assertions enabled')
 fit(*[Path(x).resolve() for x in sys.argv[1:]])
