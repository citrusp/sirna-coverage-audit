"""Offline, hash-pinned reproduction with optional private results."""
import contextlib,argparse,hashlib,os,sys,subprocess,tempfile,shutil
from pathlib import Path
from portable import compare
if not __debug__:raise RuntimeError("Assertions must be enabled")
root=Path(__file__).resolve().parent
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def manifest(p):
 return {name:h for h,name in (line.split(maxsplit=1) for line in p.read_text().splitlines())}
def check(path,h):
 if not path.is_file() or sha(path)!=h:raise ValueError('Missing or incorrect SHA-256: '+path.name)
def numeric(file,ref,skip_pg=False):
 import pandas as pd
 def read(p):
  df=pd.read_csv(p)
  if skip_pg and 'case' in df:df=df[df.case!='PG']
  # Nonunique optima are checked for feasibility and optimality in verify.py.
  if p.name in ('witness.csv','frontier.csv'):df=df.drop(columns=['weights'])
  return df.reset_index(drop=True)
 pd.testing.assert_frame_equal(read(file),read(ref),check_exact=False,atol=1e-8,rtol=1e-9)
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--pg',type=Path,help='Local folder with two pinned ProteinGym tables')
 ap.add_argument('--en',type=Path,help='Local folder with four authorized workbooks')
 ap.add_argument('--out',type=Path,help='Preserve private outputs in a new directory')
 ap.add_argument('--refit',type=Path,help='Fresh data and results from the study workflow')
 mode=ap.add_mutually_exclusive_group()
 mode.add_argument('--numeric',action='store_true',default=True,help='Portable checks (default)')
 mode.add_argument('--strict',dest='numeric',action='store_false',help='Require byte-identical tables')
 args=ap.parse_args()
 if args.refit and not args.en:ap.error('refit requires --en')
 if args.out:
  args.out=args.out.resolve()
  if args.out==root or root in args.out.parents:ap.error('Keep outputs outside the release')
  args.out.mkdir(parents=True,exist_ok=False)
 for name,h in manifest(root/'SHA256SUMS.txt').items():check(root/name,h)
 hashes={name:h for name,h in (line.split() for line in (root/'v10/raw.sha256').read_text().splitlines())}
 with (contextlib.nullcontext(args.out) if args.out else tempfile.TemporaryDirectory(prefix='coverage-')) as tmp:
  t=Path(tmp);a=t/'v10';b=t/'v10_bounded';data=a/'data'
  def run(script,*args):
   subprocess.run([sys.executable,'-B',str(script),*map(str,args)],check=True,cwd=t,env=dict(os.environ,MPLCONFIGDIR=str(t/'mpl')))
  for folder in [a,b]:
   shutil.copytree(root/folder.name,folder,ignore=shutil.ignore_patterns('results'))
   (folder/'results').mkdir()
  if args.refit:
   for src in ['data/layers.csv','data/components.csv','results/paired_runs.csv','results/sign_repeats.csv']:
    file=args.refit/src
    if file.read_bytes()!= (data/file.name).read_bytes():
     if not args.numeric or file.name=='layers.csv':raise ValueError('Bridge mismatch: '+src)
     numeric(file,data/file.name)
    shutil.copyfile(file,data/file.name)
   print('Using newly fitted layers, components, paired runs and sign repeats')
  if args.pg:
   import pandas as pd
   paths=[]
   for short,long in [('external.csv','DMS_substitutions_Spearman_DMS_level.csv'),('official.csv','Summary_performance_DMS_substitutions_Spearman.csv')]:
    src=args.pg/long
    if not src.is_file():src=args.pg/short
    check(src,hashes[short]);paths.append(src)
   ext=pd.read_csv(paths[0]);official=pd.read_csv(paths[1]).set_index('Model_name')
   assert ext['DMS ID'].is_unique and len(ext)==217
   z=ext.iloc[:,1:-5].dropna(axis=1).copy()
   assert z.shape[1]==96 and z.abs().max().max()<=1
   names=z.columns;z.columns=['M%02d'%i for i in range(96)]
   for key,col in [('block','UniProt ID'),('upper','Selection Type')]:
    z[key]=pd.factorize(ext[col])[0];assert min(z[key])>=0
   z.to_csv(data/'external.csv',index=False)
   pd.DataFrame(dict(model=z.columns[:-2],published=official.loc[names,'Average_Spearman'].values)).to_csv(data/'published.csv',index=False)
  if args.en:
   for name,h in hashes.items():
    if name.endswith('.xlsx'):check(args.en/name,h)
   run(a/'code/en_control.py',args.en.resolve())
  else:
   for name in ['means.csv','reshuffle.csv']:shutil.copyfile(root/'v10/results'/name,a/'results'/name)
   print('Archived control summaries used. No new label permutations.')
  for name,h in manifest(a/'local_inputs.sha256').items():
   is_pg=Path(name).stem in ['published','external']
   if (args.pg if is_pg else args.en):check(a/name,h)
  if args.numeric:
   for rel,h in manifest(a/'inputs.sha256').items():
    if sha(a/rel)!=h:
     if Path(rel).name not in ('components.csv','paired_runs.csv','sign_repeats.csv'):raise ValueError(rel)
     numeric(a/rel,root/'v10'/rel)
   (a/'inputs.sha256').write_text(''.join(sha(a/rel)+'  '+rel+'\n' for rel in manifest(a/'inputs.sha256')))
  run(a/'code/run.py')
  if args.pg:
   run(b/'bounded.py');run(b/'figure.py')
  else:print('ProteinGym skipped. Published study totals are reference values only.')
  count=0;fallback=[]
  for name,h in manifest(root/'expected.sha256').items():
   file=t/name
   if not args.pg and name.startswith('v10_bounded/'):continue
   if not args.en and file.stem in ['means','reshuffle']:continue
   ref=root/name
   if args.pg:
    match=sha(file)==h
   else:
    match=file.read_bytes()==b''.join(line for line in ref.read_bytes().splitlines(True) if not line.startswith(b'PG,'))
   if not match:
    if args.pg:compare(file,name,h,not args.numeric)
    elif args.numeric:numeric(file,ref,skip_pg=True)
    else:raise ValueError('Exact digest mismatch: '+name)
    fallback.append(name)
   count+=1
  if fallback:print('Portable checks:',fallback)
  assert count==15+4*bool(args.pg)+2*bool(args.en)
  print('PASS:',count,'recomputed CSVs matched. ProteinGym:',bool(args.pg),'EN randomizations:',bool(args.en))
if __name__=='__main__':main()
